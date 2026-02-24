import json
from pathlib import Path
import re
import sys

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import validate_holdout_summary
from workflow.contracts.tsv import (
    validate_holdout_cases_tsv,
    validate_holdout_topk_tsv,
    validate_orfs_tsv,
)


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
    match = re.search(r"[A-Z]{2,5}_[0-9]+(?:\.[0-9]+)?", text)
    if match:
        return _normalize_accession(match.group(0))
    return ""


def _normalize_il(text: str) -> str:
    return str(text or "").upper().replace("I", "L")


def _pairwise_identity(a: str, b: str) -> float:
    left = _normalize_il(a)
    right = _normalize_il(b)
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


def _cluster_scored_hits(scored_rows: list[dict[str, object]]) -> list[dict[str, object]]:
    by_seq: dict[str, dict[str, object]] = {}
    for row in scored_rows:
        key = _normalize_il(str(row["peptide_seq"]))
        prev = by_seq.get(key)
        if prev is None:
            by_seq[key] = row
            continue
        prev_score = float(prev["score"])
        this_score = float(row["score"])
        prev_orf = str(prev["orf_id"])
        this_orf = str(row["orf_id"])
        if (this_score > prev_score) or (this_score == prev_score and this_orf < prev_orf):
            by_seq[key] = row
    clustered = list(by_seq.values())
    clustered.sort(
        key=lambda item: (-float(item["score"]), str(item["orf_id"])),
    )
    return clustered


def run_holdout_identity(
    cases_tsv: Path,
    orfs_tsv: Path,
    validated_faa: Path,
    run_manifest_json: Path,
    out_topk_tsv: Path,
    out_summary_json: Path,
    method: str = "identity_loo",
    cluster_hits: bool = False,
) -> None:
    cases = pd.read_csv(cases_tsv, sep="\t")
    validate_holdout_cases_tsv(cases)
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)

    accession_to_truth: dict[str, set[str]] = {}
    for record in SeqIO.parse(str(validated_faa), "fasta"):
        accession = _extract_pep_accession(str(record.description))
        if not accession:
            continue
        accession_to_truth.setdefault(accession, set()).add(_normalize_il(str(record.seq)))

    all_sequences = [
        (_extract_pep_accession(str(record.description)), _normalize_il(str(record.seq)))
        for record in SeqIO.parse(str(validated_faa), "fasta")
    ]

    rows: list[dict[str, object]] = []
    for case in cases.itertuples(index=False):
        case_id = str(case.case_id)
        accession = str(case.peptidase_accession)
        contig_id = str(case.contig_id)
        window_start = int(case.window_start)
        window_end = int(case.window_end)

        truth_set = accession_to_truth.get(accession, set())
        training = [
            seq for acc, seq in all_sequences if seq and acc and str(acc) != accession
        ]

        subset = orfs[
            (orfs["contig_id"].astype(str) == contig_id)
            & (orfs["nt_start_orf"].astype(int) < window_end)
            & (orfs["nt_end_orf"].astype(int) > window_start)
        ].copy()

        scored_rows: list[dict[str, object]] = []
        for orf in subset.itertuples(index=False):
            peptide = _normalize_il(str(orf.peptide_seq))
            if training:
                score = max(_pairwise_identity(peptide, train_seq) for train_seq in training)
            else:
                score = 0.0
            scored_rows.append(
                {
                    "orf_id": str(orf.orf_id),
                    "peptide_seq": peptide,
                    "score": float(score),
                    "is_holdout": bool(peptide in truth_set),
                }
            )

        scored_rows.sort(key=lambda item: (-float(item["score"]), str(item["orf_id"])))
        if bool(cluster_hits):
            ranked_rows = _cluster_scored_hits(scored_rows)
        else:
            ranked_rows = scored_rows
        ranked_ids = [str(item["orf_id"]) for item in ranked_rows]
        candidate_count = len(ranked_ids)

        holdout_orf_ids: list[str] = [str(item["orf_id"]) for item in ranked_rows if bool(item["is_holdout"])]
        holdout_match_count = len(holdout_orf_ids)

        rank: int | None = None
        if holdout_orf_ids:
            index_map = {orf_id: idx + 1 for idx, orf_id in enumerate(ranked_ids)}
            ranks = [index_map[orf_id] for orf_id in holdout_orf_ids if orf_id in index_map]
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

    n_cases = int(len(topk))
    def _rate(col: str) -> float:
        if n_cases == 0:
            return 0.0
        return float(topk[col].astype(int).sum() / n_cases)

    manifest = json.loads(run_manifest_json.read_text(encoding="utf-8"))
    summary = {
        "method": str(method),
        "run_id": str(manifest.get("run_id", "")),
        "config_hash": str(manifest.get("config_sha256", "")),
        "cluster_hits": bool(cluster_hits),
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
    out_summary_json.parent.mkdir(parents=True, exist_ok=True)
    topk.to_csv(out_topk_tsv, sep="\t", index=False)
    out_summary_json.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    run_holdout_identity(
        cases_tsv=Path(snakemake.input.cases_tsv),
        orfs_tsv=Path(snakemake.input.orfs_tsv),
        validated_faa=Path(snakemake.input.validated_faa),
        run_manifest_json=Path(snakemake.input.manifest),
        out_topk_tsv=Path(snakemake.output.topk_tsv),
        out_summary_json=Path(snakemake.output.summary_json),
        method=str(snakemake.params.method),
        cluster_hits=bool(snakemake.params.cluster_hits),
    )
