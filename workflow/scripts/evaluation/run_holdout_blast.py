"""
License: MIT
Author: Magnus Ohle
"""

import json
import re
import subprocess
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
    validate_precursor_dataset_tsv,
)
from workflow.scripts.scoring.common import load_orf_shard, write_orf_fasta

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@dataclass(frozen=True, slots=True)
class TruthRecord:
    ref_id: str
    accession: str
    peptide_seq: str
    holdout_group_id: str


@dataclass(frozen=True, slots=True)
class ScoredORFHit:
    orf_id: str
    peptide_seq: str
    strand: str
    frame: int
    nt_start_orf: int
    nt_end_orf: int
    score: float
    top_n_mean_similarity: float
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


def _topk_flags(rank: int | None) -> dict[str, int]:
    return {
        "top1": int(rank is not None and int(rank) <= 1),
        "top5": int(rank is not None and int(rank) <= 5),
        "top10": int(rank is not None and int(rank) <= 10),
        "top50": int(rank is not None and int(rank) <= 50),
    }


def _cluster_scored_hits(
    scored_rows: list[ScoredORFHit],
) -> list[tuple[ScoredORFHit, set[str]]]:
    clustered: list[tuple[ScoredORFHit, set[str]]] = []
    grouped: dict[tuple[str, int, int], list[ScoredORFHit]] = {}
    for hit in scored_rows:
        stop_coord = (
            int(hit.nt_end_orf) if str(hit.strand) == "+" else int(hit.nt_start_orf)
        )
        grouped.setdefault((str(hit.strand), int(hit.frame), stop_coord), []).append(
            hit
        )
    for component in grouped.values():
        representative = min(
            component,
            key=lambda item: (-item.score, -item.top_n_mean_similarity, item.orf_id),
        )
        truth_peptides = {
            item.peptide_seq for item in component if bool(item.is_holdout)
        }
        clustered.append((representative, truth_peptides))
    clustered.sort(
        key=lambda item: (
            -item[0].score,
            -item[0].top_n_mean_similarity,
            item[0].orf_id,
        )
    )
    return clustered


def _load_truth_records(
    truth_source: str,
    validated_faa: Path | None,
    dataset_tsv: Path | None,
) -> list[TruthRecord]:
    records: list[TruthRecord] = []

    if truth_source == "dataset":
        if dataset_tsv is None:
            raise ValueError(
                "evaluation_holdout.truth_source=dataset requires dataset_tsv input"
            )
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        ordered = dataset.sort_values(["candidate_id"], kind="mergesort")
        for row in ordered.itertuples(index=False):
            records.append(
                TruthRecord(
                    ref_id=f"candidate={str(row.candidate_id)}",
                    accession=str(row.anchor_id),
                    peptide_seq=str(row.peptide_seq),
                    holdout_group_id=str(row.anchor_id),
                )
            )
        return records

    if validated_faa is None:
        raise ValueError(
            "evaluation_holdout.truth_source=validated_faa requires validated_faa input"
        )

    invalid_headers: list[str] = []
    accession_counts: dict[str, int] = {}
    for record in SeqIO.parse(str(validated_faa), "fasta"):
        accession = _extract_pep_accession(str(record.description))
        if not accession:
            invalid_headers.append(str(record.description))
            continue
        seq_idx = accession_counts.get(accession, 0) + 1
        accession_counts[accession] = seq_idx
        records.append(
            TruthRecord(
                ref_id=f"validated={accession}|seq={seq_idx}",
                accession=accession,
                peptide_seq=str(record.seq),
                holdout_group_id=accession,
            )
        )

    if invalid_headers:
        raise ValueError(
            "Validated FASTA contains records without parseable peptidase accession "
            f"(expected pep=... in header). Example header: {invalid_headers[0]}"
        )
    return records


def _write_reference_faa(records: list[TruthRecord], out_faa: Path) -> None:
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    with out_faa.open("w", encoding="utf-8") as handle:
        for record in records:
            clean_seq = str(record.peptide_seq).strip().upper().replace("*", "")
            handle.write(f">{record.ref_id}\n{clean_seq}\n")


def _run_blastp(
    query_faa: Path,
    subject_faa: Path,
    out_tsv: Path,
    blastp_bin: str,
) -> None:
    cmd = [
        str(blastp_bin),
        "-query",
        str(query_faa),
        "-subject",
        str(subject_faa),
        "-seg",
        "no",
        "-num_threads",
        "1",
        "-outfmt",
        "6 qseqid sseqid bitscore evalue",
    ]
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8") as handle:
        subprocess.run(cmd, check=True, stdout=handle)


def _parse_blast_hits(
    blast_tsv: Path,
) -> dict[str, dict[str, tuple[float, float]]]:
    by_subject: dict[str, dict[str, tuple[float, float]]] = {}
    for raw in blast_tsv.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != 4:
            raise ValueError(f"Malformed blastp outfmt 6 line: {line}")
        qseqid, sseqid, bitscore_str, evalue_str = fields
        bitscore = float(bitscore_str)
        evalue = float(evalue_str)
        per_query = by_subject.setdefault(str(sseqid), {})
        prev = per_query.get(str(qseqid))
        if (
            prev is None
            or bitscore > prev[0]
            or (bitscore == prev[0] and evalue < prev[1])
        ):
            per_query[str(qseqid)] = (bitscore, evalue)
    return by_subject


def _top_n_mean(values: list[float], top_n: int) -> float:
    if not values:
        return 0.0
    chosen = sorted(values, reverse=True)[:top_n]
    return float(sum(chosen) / len(chosen))


def run_holdout_blast(
    cases_tsv: Path,
    orf_shards_dir: Path,
    run_manifest_json: Path,
    out_topk_tsv: Path,
    out_top_hits_tsv: Path,
    out_summary_json: Path,
    validated_faa: Path | None = None,
    dataset_tsv: Path | None = None,
    method: str = "blastp_loo",
    cluster_hits: bool = False,
    truth_source: str = "dataset",
    top_k_candidates: int = 10,
    reference_top_n: int = 5,
    search_scope: str = "genome_wide",
    blastp_bin: str = "blastp",
) -> None:
    cases = pd.read_csv(cases_tsv, sep="\t")
    validate_holdout_cases_tsv(cases)
    if cases.empty:
        raise ValueError("Holdout BLAST runner received empty holdout_cases.tsv")

    if str(search_scope).strip().lower() != "genome_wide":
        raise ValueError(
            "evaluation_holdout genome-holdout mode requires "
            "evaluation_holdout.search_scope=genome_wide"
        )

    top_k = int(top_k_candidates)
    if top_k < 1:
        raise ValueError("evaluation_holdout.top_k_candidates must be >= 1")
    top_n = int(reference_top_n)
    if top_n < 1:
        raise ValueError("evaluation_holdout.reference_top_n must be >= 1")

    truth_records = _load_truth_records(
        truth_source=str(truth_source).strip().lower(),
        validated_faa=validated_faa,
        dataset_tsv=dataset_tsv,
    )
    if not truth_records:
        raise ValueError("Holdout BLAST runner requires at least one truth sequence")

    truth_by_ref_id = {record.ref_id: record for record in truth_records}
    rows: list[dict[str, object]] = []
    top_hits_rows: list[dict[str, object]] = []
    candidate_counts: list[int] = []

    grouped_cases = cases.groupby(["case_id", "genome_id"], sort=False)
    for (case_id, genome_id), case_subset in grouped_cases:
        truth_ref_ids = case_subset["truth_ref_id"].astype(str).tolist()
        heldout_records = [
            truth_by_ref_id[truth_ref_id] for truth_ref_id in truth_ref_ids
        ]
        heldout_peptides = {record.peptide_seq for record in heldout_records}
        heldout_group_ids = {record.holdout_group_id for record in heldout_records}
        training_records = [
            record
            for record in truth_records
            if record.holdout_group_id not in heldout_group_ids
        ]
        if not training_records:
            raise ValueError(
                "Holdout BLAST runner requires at least one non-held-out reference sequence "
                f"for genome_id={genome_id}"
            )

        shard_tsv = orf_shards_dir / f"{genome_id}.tsv"
        subset = load_orf_shard(
            orfs_tsv=shard_tsv,
            genome_id=str(genome_id),
        ).sort_values(["nt_start_orf", "nt_end_orf", "orf_id"], kind="mergesort")
        if subset.empty:
            raise ValueError(
                f"Holdout retrieval produced zero candidate ORFs for genome_id={genome_id}"
            )

        work_dir = out_topk_tsv.parent / ".holdout_blast" / str(case_id)
        reference_faa = work_dir / "references.faa"
        subject_faa = work_dir / f"{genome_id}.faa"
        blast_out = work_dir / f"{genome_id}.blast.tsv"
        work_dir.mkdir(parents=True, exist_ok=True)

        _write_reference_faa(training_records, reference_faa)
        write_orf_fasta(subset, subject_faa)
        _run_blastp(
            query_faa=reference_faa,
            subject_faa=subject_faa,
            out_tsv=blast_out,
            blastp_bin=blastp_bin,
        )
        hits = _parse_blast_hits(blast_out)

        scored_rows = []
        for row in subset.itertuples(index=False):
            subject_hits = hits.get(str(row.orf_id), {})
            query_scores = [float(bitscore) for bitscore, _ in subject_hits.values()]
            best_score = max(query_scores) if query_scores else 0.0
            top_n_mean = _top_n_mean(query_scores, top_n)
            scored_rows.append(
                ScoredORFHit(
                    orf_id=str(row.orf_id),
                    peptide_seq=str(row.peptide_seq),
                    strand=str(row.strand),
                    frame=int(row.frame),
                    nt_start_orf=int(row.nt_start_orf),
                    nt_end_orf=int(row.nt_end_orf),
                    score=float(best_score),
                    top_n_mean_similarity=float(top_n_mean),
                    is_holdout=bool(str(row.peptide_seq) in heldout_peptides),
                )
            )
        scored_rows.sort(
            key=lambda item: (-item.score, -item.top_n_mean_similarity, item.orf_id)
        )
        ranked_rows_orf_raw = [
            (hit, {hit.peptide_seq} if bool(hit.is_holdout) else set())
            for hit in scored_rows
        ]
        if bool(cluster_hits):
            ranked_rows = _cluster_scored_hits(scored_rows)
        else:
            ranked_rows = ranked_rows_orf_raw

        candidate_count_orf_raw = len(ranked_rows_orf_raw)
        candidate_count = len(ranked_rows)
        candidate_counts.append(candidate_count)

        for heldout_row in case_subset.itertuples(index=False):
            truth_peptide_seq = str(heldout_row.truth_peptide_seq)
            truth_ranks_orf_raw = [
                idx
                for idx, (_, truth_peptides) in enumerate(ranked_rows_orf_raw, start=1)
                if truth_peptide_seq in truth_peptides
            ]
            rank_orf_raw = min(truth_ranks_orf_raw) if truth_ranks_orf_raw else None
            truth_ranks = [
                idx
                for idx, (_, truth_peptides) in enumerate(ranked_rows, start=1)
                if truth_peptide_seq in truth_peptides
            ]
            rank = min(truth_ranks) if truth_ranks else None
            row: dict[str, object] = {
                "case_id": str(case_id),
                "method": str(method),
                "genome_id": str(genome_id),
                "peptidase_accession": str(heldout_row.peptidase_accession),
                "truth_ref_id": str(heldout_row.truth_ref_id),
                "truth_peptide_seq": truth_peptide_seq,
                "rank": rank,
                "rank_orf_raw": rank_orf_raw,
                "candidate_count": int(candidate_count),
                "candidate_count_orf_raw": int(candidate_count_orf_raw),
                "holdout_match_count": int(len(truth_ranks)),
                "holdout_match_count_orf_raw": int(len(truth_ranks_orf_raw)),
            }
            row.update(_topk_flags(rank))
            row.update(
                {
                    f"{key}_orf_raw": value
                    for key, value in _topk_flags(rank_orf_raw).items()
                }
            )
            rows.append(row)

        for hit_rank, (hit, truth_peptides) in enumerate(ranked_rows[:top_k], start=1):
            top_hits_rows.append(
                {
                    "case_id": str(case_id),
                    "method": str(method),
                    "genome_id": str(genome_id),
                    "hit_rank": int(hit_rank),
                    "candidate_orf_id": hit.orf_id,
                    "candidate_peptide_seq": hit.peptide_seq,
                    "candidate_score": float(hit.score),
                    "candidate_top_n_mean_similarity": float(hit.top_n_mean_similarity),
                    "is_holdout": int(bool(truth_peptides)),
                }
            )

    topk = pd.DataFrame(rows).sort_values(
        ["case_id", "method", "truth_ref_id"],
        kind="mergesort",
    )
    validate_holdout_topk_tsv(topk)

    top_hits = pd.DataFrame(top_hits_rows).sort_values(
        ["case_id", "method", "hit_rank", "candidate_orf_id"],
        kind="mergesort",
    )
    validate_holdout_top_hits_tsv(top_hits)

    manifest = json.loads(run_manifest_json.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)
    heldout_truths_evaluated = int(len(topk))
    cases_evaluated = int(cases[["case_id", "genome_id"]].drop_duplicates().shape[0])
    ranking_topk = {
        key: float(topk[key].astype(int).sum() / heldout_truths_evaluated)
        for key in ["top1", "top5", "top10", "top50"]
    }
    ranking_topk_orf_raw = {
        key: float(topk[f"{key}_orf_raw"].astype(int).sum() / heldout_truths_evaluated)
        for key in ["top1", "top5", "top10", "top50"]
    }
    summary: dict[str, object] = {
        "method": str(method),
        "run_id": str(manifest["run_id"]),
        "config_hash": str(manifest["config_sha256"]),
        "cluster_hits": bool(cluster_hits),
        "search_scope": "genome_wide",
        "reference_top_n": int(top_n),
        "model": "blastp",
        "top_k_candidates": int(top_k),
        "cases_evaluated": cases_evaluated,
        "heldout_truths_evaluated": heldout_truths_evaluated,
        "ranking_topk": ranking_topk,
        "ranking_topk_orf_raw": ranking_topk_orf_raw,
        "candidate_count": {
            "mean": float(sum(candidate_counts) / len(candidate_counts)),
            "min": int(min(candidate_counts)),
            "max": int(max(candidate_counts)),
        },
        "candidate_count_orf_raw": {
            "mean": float(topk["candidate_count_orf_raw"].astype(int).mean()),
            "min": int(topk["candidate_count_orf_raw"].astype(int).min()),
            "max": int(topk["candidate_count_orf_raw"].astype(int).max()),
        },
    }
    validate_holdout_summary(summary)

    out_topk_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_top_hits_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_summary_json.parent.mkdir(parents=True, exist_ok=True)
    topk.to_csv(out_topk_tsv, sep="\t", index=False)
    top_hits.to_csv(out_top_hits_tsv, sep="\t", index=False)
    out_summary_json.write_text(
        json.dumps(summary, indent=2, sort_keys=True),
        encoding="utf-8",
    )


_snakemake = globals().get("snakemake")

if _snakemake is not None:
    if _snakemake.log:
        sys.stderr = sys.stdout = open(_snakemake.log[0], "w", encoding="utf-8")
    source = str(_snakemake.params.truth_source)
    validated_faa_path: Path | None = None
    dataset_tsv_path: Path | None = None
    if source == "validated_faa":
        validated_faa_path = Path(_snakemake.input.validated_faa)
    elif source == "dataset":
        dataset_tsv_path = Path(_snakemake.input.dataset_tsv)
    run_holdout_blast(
        cases_tsv=Path(_snakemake.input.cases_tsv),
        orf_shards_dir=Path(str(_snakemake.input.shard_tsvs[0])).parent,
        validated_faa=validated_faa_path,
        dataset_tsv=dataset_tsv_path,
        run_manifest_json=Path(_snakemake.input.manifest),
        out_topk_tsv=Path(_snakemake.output.topk_tsv),
        out_top_hits_tsv=Path(_snakemake.output.top_hits_tsv),
        out_summary_json=Path(_snakemake.output.summary_json),
        method=str(_snakemake.params.method),
        cluster_hits=bool(_snakemake.params.cluster_hits),
        truth_source=source,
        top_k_candidates=int(_snakemake.params.top_k_candidates),
        reference_top_n=int(_snakemake.params.reference_top_n),
        search_scope=str(_snakemake.params.search_scope),
        blastp_bin=str(_snakemake.params.blastp_bin),
    )
