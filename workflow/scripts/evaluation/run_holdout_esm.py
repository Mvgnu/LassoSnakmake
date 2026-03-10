import json
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

import pandas as pd
import torch
import torch.nn.functional as F
from Bio import SeqIO
from workflow.contracts.embeddings import LongEmbeddingConfig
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
from workflow.scripts.embeddings.esm_long_embedder import ESM2LongEmbedder
from workflow.scripts.scoring.score_esm import _grouped_top_n_means

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


class EmbedderLike(Protocol):
    def embed_batch(self, sequences: list[str]) -> torch.Tensor: ...


@dataclass(frozen=True, slots=True)
class TruthRecord:
    ref_id: str
    accession: str
    peptide_seq: str


@dataclass(frozen=True, slots=True)
class ScoredORFHit:
    orf_id: str
    peptide_seq: str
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


def _cluster_scored_hits(scored_rows: list[ScoredORFHit]) -> list[ScoredORFHit]:
    def overlap_fraction(left: ScoredORFHit, right: ScoredORFHit) -> float:
        overlap_start = max(left.nt_start_orf, right.nt_start_orf)
        overlap_end = min(left.nt_end_orf, right.nt_end_orf)
        overlap_nt = max(0, overlap_end - overlap_start)
        shorter_len = min(
            left.nt_end_orf - left.nt_start_orf,
            right.nt_end_orf - right.nt_start_orf,
        )
        return float(overlap_nt / shorter_len)

    ordered_rows = sorted(
        scored_rows,
        key=lambda item: (item.nt_start_orf, item.nt_end_orf, item.orf_id),
    )
    components: list[list[ScoredORFHit]] = []
    seen: set[int] = set()
    for idx, row in enumerate(ordered_rows):
        if idx in seen:
            continue
        stack = [idx]
        seen.add(idx)
        component: list[ScoredORFHit] = []
        while stack:
            current_idx = stack.pop()
            current = ordered_rows[current_idx]
            component.append(current)
            for other_idx, other in enumerate(ordered_rows):
                if other_idx in seen:
                    continue
                if overlap_fraction(current, other) > 0.8:
                    seen.add(other_idx)
                    stack.append(other_idx)
        components.append(component)

    clustered = [
        min(component, key=lambda item: (-item.score, item.orf_id))
        for component in components
    ]
    clustered.sort(key=lambda item: (-item.score, item.orf_id))
    return clustered


def _load_truth_records(
    *,
    truth_source: str,
    validated_faa: Path | None,
    dataset_tsv: Path | None,
) -> tuple[list[TruthRecord], dict[str, set[str]]]:
    accession_to_truth: dict[str, set[str]] = {}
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
            accession = str(row.anchor_id)
            peptide = str(row.peptide_seq)
            candidate_id = str(row.candidate_id)
            accession_to_truth.setdefault(accession, set()).add(peptide)
            records.append(
                TruthRecord(
                    ref_id=f"candidate={candidate_id}|locus={accession}",
                    accession=accession,
                    peptide_seq=peptide,
                )
            )
        return records, accession_to_truth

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
        peptide = str(record.seq)
        accession_to_truth.setdefault(accession, set()).add(peptide)
        seq_idx = accession_counts.get(accession, 0) + 1
        accession_counts[accession] = seq_idx
        records.append(
            TruthRecord(
                ref_id=f"record={str(record.id)}|locus={accession}|seq={seq_idx}",
                accession=accession,
                peptide_seq=peptide,
            )
        )

    if invalid_headers:
        raise ValueError(
            "Validated FASTA contains records without parseable peptidase accession "
            f"(expected pep=... in header). Example header: {invalid_headers[0]}"
        )
    return records, accession_to_truth


def _build_embedder(
    *,
    model: str,
    layer: int,
    device: str,
    max_residues: int,
    chunk_overhang: int,
) -> ESM2LongEmbedder:
    return ESM2LongEmbedder(
        LongEmbeddingConfig(
            model_name=str(model),
            layer=int(layer),
            device=str(device),
            max_residues=int(max_residues),
            chunk_overhang=int(chunk_overhang),
            fixed_batch_size=100,
        )
    )


def _normalize_embeddings(embeddings: torch.Tensor) -> torch.Tensor:
    if embeddings.ndim != 2:
        raise ValueError(
            f"Expected 2D embeddings tensor, got shape={tuple(embeddings.shape)}"
        )
    return F.normalize(embeddings.to(dtype=torch.float32), dim=1)


def _select_orf_subset(
    *,
    orfs: pd.DataFrame,
    case: object,
    search_scope: str,
) -> pd.DataFrame:
    if search_scope == "genome_wide":
        subset = orfs[orfs["genome_id"].astype(str) == str(case.genome_id)]
    else:
        subset = orfs[
            (orfs["contig_id"].astype(str) == str(case.contig_id))
            & (orfs["nt_start_orf"].astype(int) < int(case.window_end))
            & (orfs["nt_end_orf"].astype(int) > int(case.window_start))
        ]
    return subset.sort_values(["nt_start_orf", "nt_end_orf", "orf_id"], kind="mergesort")


def run_holdout_esm(
    *,
    cases_tsv: Path,
    orfs_tsv: Path,
    validated_faa: Path | None = None,
    dataset_tsv: Path | None = None,
    run_manifest_json: Path,
    out_topk_tsv: Path,
    out_top_hits_tsv: Path,
    out_summary_json: Path,
    method: str = "esm_cosine_loo",
    cluster_hits: bool = False,
    truth_source: str = "dataset",
    top_k_candidates: int = 10,
    reference_top_n: int = 5,
    search_scope: str = "oracle_window",
    model: str = "facebook/esm2_t6_8M_UR50D",
    layer: int = -1,
    device: str = "cpu",
    max_residues: int = 1022,
    chunk_overhang: int = 0,
    embedder: EmbedderLike | None = None,
) -> None:
    cases = pd.read_csv(cases_tsv, sep="\t")
    validate_holdout_cases_tsv(cases)
    if cases.empty:
        raise ValueError("Holdout ESM runner received empty holdout_cases.tsv")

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

    top_k = int(top_k_candidates)
    if top_k < 1:
        raise ValueError("evaluation_holdout.top_k_candidates must be >= 1")
    top_n = int(reference_top_n)
    if top_n < 1:
        raise ValueError("evaluation_holdout.reference_top_n must be >= 1")

    truth_records, accession_to_truth = _load_truth_records(
        truth_source=truth_source_norm,
        validated_faa=validated_faa,
        dataset_tsv=dataset_tsv,
    )
    if not truth_records:
        raise ValueError("Holdout ESM runner requires at least one truth sequence")

    active_embedder = embedder or _build_embedder(
        model=model,
        layer=layer,
        device=device,
        max_residues=max_residues,
        chunk_overhang=chunk_overhang,
    )

    truth_ids = [record.ref_id for record in truth_records]
    truth_accessions = [record.accession for record in truth_records]
    truth_sequences = [record.peptide_seq for record in truth_records]
    truth_embeddings = _normalize_embeddings(active_embedder.embed_batch(truth_sequences))

    rows: list[dict[str, object]] = []
    top_hits_rows: list[dict[str, object]] = []
    candidate_counts: list[int] = []

    for case in cases.itertuples(index=False):
        case_id = str(case.case_id)
        accession = str(case.peptidase_accession)
        truth_set = accession_to_truth.get(accession)
        if truth_set is None:
            raise ValueError(
                "Holdout case accession was not found in truth source: "
                f"{accession} (case_id={case_id})"
            )

        training_indices = [
            idx for idx, ref_accession in enumerate(truth_accessions) if ref_accession != accession
        ]
        if not training_indices:
            raise ValueError(
                "Holdout ESM runner requires at least one non-held-out reference "
                f"sequence for accession {accession}"
            )

        subset = _select_orf_subset(orfs=orfs, case=case, search_scope=search_scope_norm)
        if subset.empty:
            raise ValueError(
                "Holdout retrieval produced zero candidate ORFs for case "
                f"{case_id} (contig_id={str(case.contig_id)}, "
                f"window=[{int(case.window_start)}, {int(case.window_end)}), "
                f"search_scope={search_scope_norm})"
            )

        subset_peptides = [str(peptide) for peptide in subset["peptide_seq"].astype(str).tolist()]
        subset_embeddings = _normalize_embeddings(active_embedder.embed_batch(subset_peptides))
        reference_embeddings = truth_embeddings[training_indices]
        similarity = torch.matmul(subset_embeddings, reference_embeddings.T).cpu().numpy()
        reference_ids = [truth_ids[idx] for idx in training_indices]
        best_scores = similarity.max(axis=1)
        top_n_scores = _grouped_top_n_means(similarity, reference_ids, top_n)

        scored_rows = [
            ScoredORFHit(
                orf_id=str(row.orf_id),
                peptide_seq=str(row.peptide_seq),
                nt_start_orf=int(row.nt_start_orf),
                nt_end_orf=int(row.nt_end_orf),
                score=float(best_score),
                top_n_mean_similarity=float(top_score),
                is_holdout=bool(str(row.peptide_seq) in truth_set),
            )
            for row, best_score, top_score in zip(
                subset.itertuples(index=False),
                best_scores.tolist(),
                top_n_scores.tolist(),
                strict=True,
            )
        ]
        scored_rows.sort(key=lambda item: (-item.score, item.orf_id))
        ranked_rows = _cluster_scored_hits(scored_rows) if bool(cluster_hits) else scored_rows

        candidate_count = len(ranked_rows)
        candidate_counts.append(candidate_count)
        holdout_ranks = [
            idx
            for idx, hit in enumerate(ranked_rows, start=1)
            if hit.is_holdout
        ]
        rank = min(holdout_ranks) if holdout_ranks else None
        holdout_match_count = len(holdout_ranks)
        top1_top2_gap = None
        if len(ranked_rows) >= 2:
            top1_top2_gap = float(ranked_rows[0].score - ranked_rows[1].score)

        row: dict[str, object] = {
            "case_id": case_id,
            "method": str(method),
            "peptidase_accession": accession,
            "rank": rank,
            "candidate_count": int(candidate_count),
            "holdout_match_count": int(holdout_match_count),
            "top1_top2_gap": top1_top2_gap,
        }
        row.update(_topk_flags(rank))
        rows.append(row)

        for hit_rank, hit in enumerate(ranked_rows[:top_k], start=1):
            top_hits_rows.append(
                {
                    "case_id": case_id,
                    "method": str(method),
                    "peptidase_accession": accession,
                    "hit_rank": int(hit_rank),
                    "candidate_orf_id": hit.orf_id,
                    "candidate_peptide_seq": hit.peptide_seq,
                    "candidate_score": float(hit.score),
                    "candidate_top_n_mean_similarity": float(hit.top_n_mean_similarity),
                    "is_holdout": int(hit.is_holdout),
                }
            )

    topk = pd.DataFrame(rows).sort_values(["case_id", "method"], kind="mergesort")
    validate_holdout_topk_tsv(topk)

    top_hits = pd.DataFrame(top_hits_rows).sort_values(
        ["case_id", "method", "hit_rank", "candidate_orf_id"],
        kind="mergesort",
    )
    validate_holdout_top_hits_tsv(top_hits)

    manifest = json.loads(run_manifest_json.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)
    n_cases = int(len(topk))
    ranking_topk = {
        key: float(topk[key].astype(int).sum() / n_cases)
        for key in ["top1", "top5", "top10", "top50"]
    }
    summary: dict[str, object] = {
        "method": str(method),
        "run_id": str(manifest["run_id"]),
        "config_hash": str(manifest["config_sha256"]),
        "cluster_hits": bool(cluster_hits),
        "search_scope": search_scope_norm,
        "reference_top_n": int(top_n),
        "model": str(model),
        "layer": int(layer),
        "top_k_candidates": int(top_k),
        "cases_evaluated": n_cases,
        "ranking_topk": ranking_topk,
        "candidate_count": {
            "mean": float(sum(candidate_counts) / len(candidate_counts)),
            "min": int(min(candidate_counts)),
            "max": int(max(candidate_counts)),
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
    run_holdout_esm(
        cases_tsv=Path(_snakemake.input.cases_tsv),
        orfs_tsv=Path(_snakemake.input.orfs_tsv),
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
        model=str(_snakemake.params.model),
        layer=int(_snakemake.params.layer),
        device=str(_snakemake.params.device),
        max_residues=int(_snakemake.params.max_residues),
        chunk_overhang=int(_snakemake.params.chunk_overhang),
    )
