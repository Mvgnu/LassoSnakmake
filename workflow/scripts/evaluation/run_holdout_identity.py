import json
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from workflow.contracts.json_contracts import (
    validate_holdout_summary,
    validate_run_manifest,
)
from workflow.contracts.tsv import (
    validate_holdout_cases_tsv,
    validate_holdout_top_hits_tsv,
    validate_holdout_topk_tsv,
    validate_orfs_tsv,
    validate_precursor_dataset_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@dataclass(frozen=True, slots=True)
class ScoredORFHit:
    orf_id: str
    peptide_seq: str
    score: float
    is_holdout: bool


def _normalize_accession(value: str) -> str:
    raw = str(value or "").strip()
    if not raw:
        return ""
    if "." in raw:
        base, suffix = raw.rsplit(".", 1)
        if suffix.isdigit():
            raw = base
    return raw


def _extract_pep_accession(name: str) -> str:
    text = str(name or "")
    for part in text.split("|"):
        if part.startswith("pep="):
            return _normalize_accession(part.split("=", 1)[1])
    match = re.search(r"[A-Za-z][A-Za-z0-9]*_[0-9]+", text)
    if match:
        return _normalize_accession(match.group(0))
    return ""


def _pairwise_identity(a: str, b: str) -> float:
    left = str(a or "")
    right = str(b or "")
    m = min(len(left), len(right))
    if m <= 0:
        return 0.0
    matches = sum(1 for x, y in zip(left[:m], right[:m]) if x == y)
    return float(matches / m)


def _topk_flags(rank: int | None) -> dict[str, int]:
    return {
        "top1": int(rank is not None and int(rank) <= 1),
        "top5": int(rank is not None and int(rank) <= 5),
        "top10": int(rank is not None and int(rank) <= 10),
        "top50": int(rank is not None and int(rank) <= 50),
    }


def _cluster_scored_hits(
    scored_rows: list[ScoredORFHit],
) -> list[ScoredORFHit]:
    by_seq: dict[str, ScoredORFHit] = {}
    for row in scored_rows:
        key = row.peptide_seq
        prev = by_seq.get(key)
        if prev is None:
            by_seq[key] = row
            continue
        prev_score = prev.score
        this_score = row.score
        prev_orf = prev.orf_id
        this_orf = row.orf_id
        if (this_score > prev_score) or (
            this_score == prev_score and this_orf < prev_orf
        ):
            by_seq[key] = row
    clustered = list(by_seq.values())
    clustered.sort(
        key=lambda item: (-item.score, item.orf_id),
    )
    return clustered


def run_holdout_identity(
    *,
    cases_tsv: Path,
    orfs_tsv: Path,
    validated_faa: Path | None = None,
    dataset_tsv: Path | None = None,
    run_manifest_json: Path,
    out_topk_tsv: Path,
    out_top_hits_tsv: Path,
    out_summary_json: Path,
    method: str = "identity_loo",
    cluster_hits: bool = False,
    truth_source: str = "validated_faa",
    top_k_candidates: int = 10,
    search_scope: str = "oracle_window",
) -> None:
    cases = pd.read_csv(cases_tsv, sep="\t")
    validate_holdout_cases_tsv(cases)
    if cases.empty:
        raise ValueError("Holdout identity received empty holdout_cases.tsv")
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)

    truth_source_norm = str(truth_source).strip().lower()
    if truth_source_norm not in {"validated_faa", "dataset"}:
        raise ValueError(
            f"Unsupported evaluation_holdout.truth_source: {truth_source}"
        )
    search_scope_norm = str(search_scope).strip().lower()
    if search_scope_norm not in {"oracle_window", "genome_wide"}:
        raise ValueError(
            "Unsupported evaluation_holdout.search_scope: "
            f"{search_scope} (expected oracle_window|genome_wide)"
        )

    accession_to_truth: dict[str, set[str]] = {}
    all_sequences: list[tuple[str, str]] = []
    if truth_source_norm == "dataset":
        if dataset_tsv is None:
            raise ValueError(
                "evaluation_holdout.truth_source=dataset requires dataset_tsv input"
            )
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        for row in dataset.itertuples(index=False):
            accession = str(row.anchor_id)
            peptide = str(row.peptide_seq)
            accession_to_truth.setdefault(accession, set()).add(peptide)
            all_sequences.append((accession, peptide))
    else:
        if validated_faa is None:
            raise ValueError(
                "evaluation_holdout.truth_source=validated_faa requires validated_faa input"
            )
        invalid_headers: list[str] = []
        for record in SeqIO.parse(str(validated_faa), "fasta"):
            accession = _extract_pep_accession(str(record.description))
            if not accession:
                invalid_headers.append(str(record.description))
            else:
                peptide = str(record.seq)
                accession_to_truth.setdefault(accession, set()).add(peptide)
                all_sequences.append((accession, peptide))
        if invalid_headers:
            example = invalid_headers[0]
            raise ValueError(
                "Validated FASTA contains records without parseable peptidase accession "
                f"(expected pep=... in header). Example header: {example}"
            )

    top_k = int(max(1, top_k_candidates))

    rows: list[dict[str, object]] = []
    top_hits_rows: list[dict[str, object]] = []
    for case in cases.itertuples(index=False):
        case_id = str(case.case_id)
        accession = str(case.peptidase_accession)
        contig_id = str(case.contig_id)
        window_start = int(case.window_start)
        window_end = int(case.window_end)

        truth_set = accession_to_truth.get(accession, set())
        if not truth_set:
            raise ValueError(
                "Holdout case accession was not found in truth source: "
                f"{accession} (case_id={case_id})"
            )
        training = [
            seq for acc, seq in all_sequences if seq and acc and str(acc) != accession
        ]

        if search_scope_norm == "genome_wide":
            subset = orfs[(orfs["genome_id"].astype(str) == str(case.genome_id))].copy()
        else:
            subset = orfs[
                (orfs["contig_id"].astype(str) == contig_id)
                & (orfs["nt_start_orf"].astype(int) < window_end)
                & (orfs["nt_end_orf"].astype(int) > window_start)
            ].copy()

        scored_rows: list[ScoredORFHit] = []
        for orf in subset.itertuples(index=False):
            peptide = str(orf.peptide_seq)
            if training:
                score = max(
                    _pairwise_identity(peptide, train_seq) for train_seq in training
                )
            else:
                score = 0.0
            scored_rows.append(
                ScoredORFHit(
                    orf_id=str(orf.orf_id),
                    peptide_seq=peptide,
                    score=float(score),
                    is_holdout=bool(peptide in truth_set),
                )
            )

        scored_rows.sort(key=lambda item: (-item.score, item.orf_id))
        if bool(cluster_hits):
            ranked_rows = _cluster_scored_hits(scored_rows)
        else:
            ranked_rows = scored_rows
        ranked_ids = [item.orf_id for item in ranked_rows]
        candidate_count = len(ranked_ids)
        if candidate_count == 0:
            raise ValueError(
                "Holdout retrieval produced zero candidate ORFs for case "
                f"{case_id} (contig_id={contig_id}, window=[{window_start}, {window_end}), "
                f"search_scope={search_scope_norm})"
            )

        holdout_orf_ids: list[str] = [
            item.orf_id for item in ranked_rows if item.is_holdout
        ]
        holdout_match_count = len(holdout_orf_ids)

        rank: int | None = None
        if holdout_orf_ids:
            index_map = {orf_id: idx + 1 for idx, orf_id in enumerate(ranked_ids)}
            ranks = [
                index_map[orf_id] for orf_id in holdout_orf_ids if orf_id in index_map
            ]
            if ranks:
                rank = int(min(ranks))

        row = {
            "case_id": case_id,
            "method": str(method),
            "peptidase_accession": accession,
            "rank": rank,
            "candidate_count": int(candidate_count),
            "holdout_match_count": int(holdout_match_count),
        }
        row.update(_topk_flags(rank))
        rows.append(row)

        for idx, hit in enumerate(ranked_rows[:top_k], start=1):
            top_hits_rows.append(
                {
                    "case_id": case_id,
                    "method": str(method),
                    "peptidase_accession": accession,
                    "hit_rank": int(idx),
                    "candidate_orf_id": hit.orf_id,
                    "candidate_peptide_seq": hit.peptide_seq,
                    "candidate_score": hit.score,
                    "is_holdout": int(hit.is_holdout),
                }
            )

    topk = pd.DataFrame(rows)
    if topk.empty:
        topk = pd.DataFrame(
            columns=[
                "case_id",
                "method",
                "peptidase_accession",
                "rank",
                "top1",
                "top5",
                "top10",
                "top50",
                "candidate_count",
                "holdout_match_count",
            ]
        )
    else:
        topk = topk.sort_values(["case_id", "method"], kind="mergesort")
    validate_holdout_topk_tsv(topk)

    top_hits = pd.DataFrame(top_hits_rows)
    if top_hits.empty:
        top_hits = pd.DataFrame(
            columns=[
                "case_id",
                "method",
                "peptidase_accession",
                "hit_rank",
                "candidate_orf_id",
                "candidate_peptide_seq",
                "candidate_score",
                "is_holdout",
            ]
        )
    else:
        top_hits = top_hits.sort_values(
            ["case_id", "method", "hit_rank", "candidate_orf_id"], kind="mergesort"
        )
    validate_holdout_top_hits_tsv(top_hits)

    n_cases = int(len(topk))

    def _rate(col: str) -> float:
        if n_cases == 0:
            return 0.0
        return float(topk[col].astype(int).sum() / n_cases)

    manifest = json.loads(run_manifest_json.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)
    summary = {
        "method": str(method),
        "run_id": str(manifest["run_id"]),
        "config_hash": str(manifest["config_sha256"]),
        "cluster_hits": bool(cluster_hits),
        "search_scope": search_scope_norm,
        "top_k_candidates": int(top_k),
        "cases_evaluated": n_cases,
        "ranking_topk": {
            "top1": _rate("top1"),
            "top5": _rate("top5"),
            "top10": _rate("top10"),
            "top50": _rate("top50"),
        },
    }
    validate_holdout_summary(summary)

    out_topk_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_top_hits_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_summary_json.parent.mkdir(parents=True, exist_ok=True)
    topk.to_csv(out_topk_tsv, sep="\t", index=False)
    top_hits.to_csv(out_top_hits_tsv, sep="\t", index=False)
    out_summary_json.write_text(
        json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8"
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    source = str(snakemake.params.truth_source)
    validated_faa_path: Path | None = None
    dataset_tsv_path: Path | None = None
    if source == "validated_faa":
        validated_faa_path = Path(snakemake.input.validated_faa)
    elif source == "dataset":
        dataset_tsv_path = Path(snakemake.input.dataset_tsv)
    run_holdout_identity(
        cases_tsv=Path(snakemake.input.cases_tsv),
        orfs_tsv=Path(snakemake.input.orfs_tsv),
        validated_faa=validated_faa_path,
        dataset_tsv=dataset_tsv_path,
        run_manifest_json=Path(snakemake.input.manifest),
        out_topk_tsv=Path(snakemake.output.topk_tsv),
        out_top_hits_tsv=Path(snakemake.output.top_hits_tsv),
        out_summary_json=Path(snakemake.output.summary_json),
        method=str(snakemake.params.method),
        cluster_hits=bool(snakemake.params.cluster_hits),
        truth_source=source,
        top_k_candidates=int(snakemake.params.top_k_candidates),
        search_scope=str(snakemake.params.search_scope),
    )
