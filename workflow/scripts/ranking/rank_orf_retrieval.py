"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from workflow.contracts.tsv import (
    validate_blast_orf_scores_tsv,
    validate_esm_orf_scores_tsv,
    validate_hmm_orf_scores_tsv,
    validate_retrieved_orf_regions_tsv,
    validate_retrieved_orfs_tsv,
    validate_rules_orf_scores_tsv,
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

REGION_COLUMNS = [
    "region_cluster_id",
    "genome_id",
    "contig_id",
    "nt_start_region",
    "nt_end_region",
    "representative_orf_id",
    "representative_retrieval_score",
    "cluster_size",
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


def _stop_coord_series(df: pd.DataFrame, start_col: str, end_col: str) -> pd.Series:
    strand = df["strand"].astype(str)
    starts = pd.to_numeric(df[start_col], errors="raise").astype(int)
    ends = pd.to_numeric(df[end_col], errors="raise").astype(int)
    return pd.Series(
        np.where(strand == "+", ends.to_numpy(), starts.to_numpy()),
        index=df.index,
        dtype="int64",
    )


def _annotate_ranked_with_cds(
    ranked: pd.DataFrame, cds_df: pd.DataFrame
) -> pd.DataFrame:
    cds = cds_df.copy()
    cds["stop_coord"] = _stop_coord_series(cds, "nt_start_cds", "nt_end_cds")
    cds = cds.sort_values(
        ["genome_id", "contig_id", "strand", "frame", "stop_coord", "cds_id"],
        kind="mergesort",
    )
    cds = cds.drop_duplicates(
        subset=["genome_id", "contig_id", "strand", "frame", "stop_coord"],
        keep="first",
    )
    if "product" not in cds.columns:
        cds["product"] = ""
    cds_lookup = cds[
        [
            "genome_id",
            "contig_id",
            "strand",
            "frame",
            "stop_coord",
            "cds_id",
            "protein_id",
            "product",
        ]
    ].rename(
        columns={
            "cds_id": "mapped_cds_id",
            "protein_id": "mapped_protein_id",
            "product": "mapped_cds_product",
        }
    )

    annotated = ranked.copy()
    annotated["stop_coord"] = _stop_coord_series(
        annotated, "nt_start_orf", "nt_end_orf"
    )
    annotated = annotated.merge(
        cds_lookup,
        on=["genome_id", "contig_id", "strand", "frame", "stop_coord"],
        how="left",
    )
    annotated["maps_to_cds"] = annotated["mapped_cds_id"].notna()
    for column in ["mapped_cds_id", "mapped_protein_id", "mapped_cds_product"]:
        annotated[column] = annotated[column].fillna("").astype(str)
    return annotated.drop(columns=["stop_coord"])


def _cluster_components(group: pd.DataFrame) -> list[list[int]]:
    rows = list(group.itertuples(index=False))
    components: dict[tuple[str, int, int], list[int]] = {}
    for idx, row in enumerate(rows):
        stop_coord = (
            int(row.nt_end_orf) if str(row.strand) == "+" else int(row.nt_start_orf)
        )
        components.setdefault((str(row.strand), int(row.frame), stop_coord), []).append(
            idx
        )
    return list(components.values())


def _cluster_input_rows(ranked: pd.DataFrame, snakemake: Any) -> pd.DataFrame:
    mode = str(snakemake.params.get("cluster_input_mode", "top_n_per_genome")).strip()
    if mode == "all_ranked":
        return ranked.copy()
    if mode == "hmm_positive_only":
        if "hmm_hit" not in ranked.columns:
            raise ValueError(
                "ranking.cluster_input_mode=hmm_positive_only requires hmm_orf_scores input"
            )
        return ranked[ranked["hmm_hit"].fillna(False).astype(bool)].copy()
    if mode == "top_n_per_genome":
        limit = int(snakemake.params.get("cluster_top_n_per_genome", 50))
        return (
            ranked.groupby("genome_id", sort=False, group_keys=False).head(limit).copy()
        )
    raise ValueError(
        "Unsupported ranking.cluster_input_mode "
        f"'{mode}' (expected all_ranked|hmm_positive_only|top_n_per_genome)"
    )


def rank_orf_retrieval(snakemake: Any) -> None:
    cds_df = pd.read_csv(str(snakemake.input.cds_tsv), sep="\t")
    blast_df = _maybe_load(getattr(snakemake.input, "blast_tsv", None))
    rules_df = _maybe_load(getattr(snakemake.input, "rules_tsv", None))
    hmm_df = _maybe_load(getattr(snakemake.input, "hmm_tsv", None))
    esm_df = _maybe_load(getattr(snakemake.input, "esm_tsv", None))

    if rules_df is None and hmm_df is None and esm_df is None and blast_df is None:
        raise ValueError("Ranking requires at least one ORF retrieval score table")

    base_parts: list[pd.DataFrame] = []
    if blast_df is not None:
        validate_blast_orf_scores_tsv(blast_df)
        base_parts.append(blast_df[CORE_COLUMNS])
    if rules_df is not None:
        validate_rules_orf_scores_tsv(rules_df)
        base_parts.append(rules_df[CORE_COLUMNS])
    if hmm_df is not None:
        validate_hmm_orf_scores_tsv(hmm_df)
        base_parts.append(hmm_df[CORE_COLUMNS])
    if esm_df is not None:
        validate_esm_orf_scores_tsv(esm_df)
        base_parts.append(esm_df[CORE_COLUMNS])

    base = (
        pd.concat(base_parts, ignore_index=True)
        .drop_duplicates(subset=["orf_id"], keep="first")
        .sort_values(
            ["genome_id", "contig_id", "nt_start_orf", "orf_id"], kind="mergesort"
        )
        .reset_index(drop=True)
    )

    ranked = base.copy()
    if blast_df is not None:
        ranked = ranked.merge(
            blast_df[
                [
                    "orf_id",
                    "blast_bitscore",
                    "blast_evalue",
                    "blast_best_match_id",
                    "blast_top_n_mean_similarity",
                ]
            ],
            on="orf_id",
            how="left",
        )
    if rules_df is not None:
        ranked = ranked.merge(
            rules_df[
                [
                    "orf_id",
                    "rule_score",
                    "predicted_core_seq",
                    "predicted_leader_seq",
                    "predicted_core_len",
                    "predicted_leader_len",
                    "predicted_cleavage_position",
                    "predicted_orientation",
                    "rule_confidence",
                    "rule_reasons",
                ]
            ],
            on="orf_id",
            how="left",
        )
    if hmm_df is not None:
        ranked = ranked.merge(
            hmm_df[["orf_id", "hmm_hit", "hmm_evalue", "hmm_bitscore"]],
            on="orf_id",
            how="left",
        )
    if esm_df is not None:
        ranked = ranked.merge(
            esm_df[
                [
                    "orf_id",
                    "esm_similarity_score",
                    "esm_best_match_id",
                    "esm_top_n_mean_similarity",
                ]
            ],
            on="orf_id",
            how="left",
        )

    primary_score = str(
        snakemake.params.get("primary_score", "esm_top_n_mean_similarity")
    )
    weights = dict(snakemake.params.get("weights", {}))

    if primary_score == "composite":
        retrieval = np.zeros((len(ranked),), dtype=np.float32)
        for column, weight in weights.items():
            if column in ranked.columns:
                retrieval += float(weight) * _value_series(ranked, column).to_numpy(
                    dtype=np.float32
                )
        ranked["retrieval_score"] = retrieval
    else:
        if primary_score not in ranked.columns:
            raise ValueError(
                f"Ranking primary_score column is missing: {primary_score}"
            )
        ranked["retrieval_score"] = _value_series(ranked, primary_score).to_numpy(
            dtype=np.float32
        )

    min_rule_score_raw = snakemake.params.get("min_rule_score")
    if min_rule_score_raw is not None:
        if "rule_score" not in ranked.columns:
            raise ValueError("ranking.min_rule_score requires rules_orf_scores input")
        min_rule_score = float(min_rule_score_raw)
        ranked = ranked[
            pd.to_numeric(ranked["rule_score"], errors="coerce") >= min_rule_score
        ].copy()

    top_n_per_genome = int(snakemake.params.get("top_n_per_genome", 0) or 0)
    ranked = ranked.sort_values(
        ["genome_id", "retrieval_score", "orf_id"],
        ascending=[True, False, True],
        kind="mergesort",
    )
    if top_n_per_genome > 0:
        ranked = ranked.groupby("genome_id", sort=False, group_keys=False).head(
            top_n_per_genome
        )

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
    ranked = _annotate_ranked_with_cds(ranked, cds_df)
    validate_retrieved_orfs_tsv(ranked[front])

    cluster_input = _cluster_input_rows(ranked, snakemake)

    region_rows: list[dict[str, object]] = []
    cluster_counter = 1
    for (_, _), group in cluster_input.groupby(["genome_id", "contig_id"], sort=False):
        components = _cluster_components(group)
        rows = list(group.itertuples(index=False))
        for component in components:
            members = [rows[idx] for idx in component]
            members.sort(
                key=lambda item: (-float(item.retrieval_score), str(item.orf_id))
            )
            representative = members[0]
            region_rows.append(
                {
                    "region_cluster_id": f"{representative.genome_id}|{representative.contig_id}|cluster_{cluster_counter:05d}",
                    "genome_id": str(representative.genome_id),
                    "contig_id": str(representative.contig_id),
                    "nt_start_region": min(int(item.nt_start_orf) for item in members),
                    "nt_end_region": max(int(item.nt_end_orf) for item in members),
                    "representative_orf_id": str(representative.orf_id),
                    "representative_retrieval_score": float(
                        representative.retrieval_score
                    ),
                    "cluster_size": len(members),
                }
            )
            cluster_counter += 1

    regions = pd.DataFrame(region_rows, columns=REGION_COLUMNS).sort_values(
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
