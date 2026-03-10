import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from workflow.contracts.tsv import (
    validate_esm_orf_scores_tsv,
    validate_hmm_orf_scores_tsv,
    validate_retrieved_orf_regions_tsv,
    validate_retrieved_orfs_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CORE_COLUMNS = [
    "orf_id",
    "genome_id",
    "contig_id",
    "strand",
    "frame",
    "nt_start_orf",
    "nt_end_orf",
    "peptide_seq",
]


def _maybe_load(path: Any) -> pd.DataFrame | None:
    if path is None or (isinstance(path, (list, tuple)) and len(path) == 0):
        return None
    target = Path(str(path[0] if isinstance(path, (list, tuple)) else path))
    if not target.exists():
        raise FileNotFoundError(f"Expected ranking input is missing: {target}")
    return pd.read_csv(target, sep="\t")


def _value_series(df: pd.DataFrame, column: str) -> pd.Series:
    if column == "hmm_hit":
        return df[column].fillna(False).astype(bool).astype(float)
    return pd.to_numeric(df[column], errors="coerce").fillna(0.0)


def _overlap_fraction(start_a: int, end_a: int, start_b: int, end_b: int) -> float:
    overlap = max(0, min(end_a, end_b) - max(start_a, start_b))
    shorter = min(end_a - start_a, end_b - start_b)
    return 0.0 if shorter <= 0 else float(overlap) / float(shorter)


def _cluster_components(group: pd.DataFrame, overlap_threshold: float) -> list[list[int]]:
    rows = list(group.itertuples(index=False))
    parents = list(range(len(rows)))

    def find(idx: int) -> int:
        while parents[idx] != idx:
            parents[idx] = parents[parents[idx]]
            idx = parents[idx]
        return idx

    def union(left: int, right: int) -> None:
        root_left = find(left)
        root_right = find(right)
        if root_left != root_right:
            parents[root_right] = root_left

    for left in range(len(rows)):
        for right in range(left + 1, len(rows)):
            if _overlap_fraction(
                int(rows[left].nt_start_orf),
                int(rows[left].nt_end_orf),
                int(rows[right].nt_start_orf),
                int(rows[right].nt_end_orf),
            ) > float(overlap_threshold):
                union(left, right)

    components: dict[int, list[int]] = {}
    for idx in range(len(rows)):
        components.setdefault(find(idx), []).append(idx)
    return list(components.values())


def rank_orf_retrieval(snakemake: Any) -> None:
    hmm_df = _maybe_load(getattr(snakemake.input, "hmm_tsv", None))
    esm_df = _maybe_load(getattr(snakemake.input, "esm_tsv", None))

    if hmm_df is None and esm_df is None:
        raise ValueError("Ranking requires at least one ORF retrieval score table")

    base_parts: list[pd.DataFrame] = []
    if hmm_df is not None:
        validate_hmm_orf_scores_tsv(hmm_df)
        base_parts.append(hmm_df[CORE_COLUMNS])
    if esm_df is not None:
        validate_esm_orf_scores_tsv(esm_df)
        base_parts.append(esm_df[CORE_COLUMNS])

    base = (
        pd.concat(base_parts, ignore_index=True)
        .drop_duplicates(subset=["orf_id"], keep="first")
        .sort_values(["genome_id", "contig_id", "nt_start_orf", "orf_id"], kind="mergesort")
        .reset_index(drop=True)
    )

    ranked = base.copy()
    if hmm_df is not None:
        ranked = ranked.merge(
            hmm_df[["orf_id", "hmm_hit", "hmm_evalue", "hmm_bitscore"]],
            on="orf_id",
            how="left",
        )
    if esm_df is not None:
        ranked = ranked.merge(
            esm_df[["orf_id", "esm_similarity_score", "esm_best_match_id", "esm_top_n_mean_similarity"]],
            on="orf_id",
            how="left",
        )

    primary_score = str(snakemake.params.get("primary_score", "esm_top_n_mean_similarity"))
    weights = dict(snakemake.params.get("weights", {}))

    if primary_score == "composite":
        retrieval = np.zeros((len(ranked),), dtype=np.float64)
        for column, weight in weights.items():
            if column in ranked.columns:
                retrieval += float(weight) * _value_series(ranked, column).to_numpy(dtype=np.float64)
        ranked["retrieval_score"] = retrieval
    else:
        if primary_score not in ranked.columns:
            raise ValueError(f"Ranking primary_score column is missing: {primary_score}")
        ranked["retrieval_score"] = _value_series(ranked, primary_score).to_numpy(dtype=np.float64)

    top_n_per_genome = int(snakemake.params.get("top_n_per_genome", 0) or 0)
    ranked = ranked.sort_values(
        ["genome_id", "retrieval_score", "orf_id"],
        ascending=[True, False, True],
        kind="mergesort",
    )
    if top_n_per_genome > 0:
        ranked = ranked.groupby("genome_id", sort=False, group_keys=False).head(top_n_per_genome)

    ranked["orf_retrieval_rank_within_genome"] = (
        ranked.groupby("genome_id", sort=False).cumcount() + 1
    )
    ranked = ranked.sort_values(
        ["genome_id", "orf_retrieval_rank_within_genome", "orf_id"],
        kind="mergesort",
    )
    front = CORE_COLUMNS + ["orf_retrieval_rank_within_genome", "retrieval_score"]
    remainder = [column for column in ranked.columns if column not in front]
    ranked = ranked[front + remainder]
    validate_retrieved_orfs_tsv(ranked[front])

    overlap_threshold = float(snakemake.params.get("cluster_overlap_threshold", 0.8))
    region_rows: list[dict[str, object]] = []
    cluster_counter = 1
    for (_, _), group in ranked.groupby(["genome_id", "contig_id"], sort=False):
        components = _cluster_components(group, overlap_threshold)
        rows = list(group.itertuples(index=False))
        for component in components:
            members = [rows[idx] for idx in component]
            members.sort(key=lambda item: (-float(item.retrieval_score), str(item.orf_id)))
            representative = members[0]
            region_rows.append(
                {
                    "region_cluster_id": f"{representative.genome_id}|{representative.contig_id}|cluster_{cluster_counter:05d}",
                    "genome_id": str(representative.genome_id),
                    "contig_id": str(representative.contig_id),
                    "nt_start_region": min(int(item.nt_start_orf) for item in members),
                    "nt_end_region": max(int(item.nt_end_orf) for item in members),
                    "representative_orf_id": str(representative.orf_id),
                    "representative_retrieval_score": float(representative.retrieval_score),
                    "cluster_size": len(members),
                }
            )
            cluster_counter += 1

    regions = pd.DataFrame(region_rows).sort_values(
        ["genome_id", "contig_id", "nt_start_region", "region_cluster_id"],
        kind="mergesort",
    )
    validate_retrieved_orf_regions_tsv(regions)

    retrieved_tsv = Path(str(snakemake.output.tsv))
    regions_tsv = Path(str(snakemake.output.regions_tsv))
    retrieved_tsv.parent.mkdir(parents=True, exist_ok=True)
    regions_tsv.parent.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(retrieved_tsv, sep="\t", index=False)
    regions.to_csv(regions_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    rank_orf_retrieval(snakemake)
