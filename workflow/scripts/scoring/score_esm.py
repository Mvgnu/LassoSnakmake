"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from workflow.contracts.embeddings import (
    LongEmbeddingConfig,
    validate_embeddings_alignment,
)
from workflow.contracts.tsv import (
    validate_columns,
    validate_esm_orf_scores_tsv,
    validate_precursor_dataset_tsv,
)
from workflow.scripts.embeddings.embed_candidates import ESM2LongEmbedder
from workflow.scripts.scoring.common import load_orf_shard

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _parse_locus_id(raw_id: str) -> str:
    for token in str(raw_id).split("|"):
        if token.startswith("locus="):
            value = token.split("=", 1)[1].strip()
            if value:
                return value
    raise ValueError(f"Reference id is missing required locus= token: {raw_id}")


def _load_reference_embeddings(
    reference_pt: Path,
    reference_ids: Path,
) -> tuple[list[str], torch.Tensor]:
    reference = torch.load(reference_pt)
    if reference.ndim == 1:
        reference = reference.unsqueeze(0)
    if reference.ndim != 2:
        raise ValueError(
            f"Expected 2D reference embeddings tensor, got shape={tuple(reference.shape)}"
        )

    ids = [
        line.strip()
        for line in reference_ids.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    validate_embeddings_alignment(ids, int(reference.shape[0]))
    return ids, F.normalize(reference, dim=1)


def _reference_groups(
    reference_ids: list[str],
    reference_source: str,
    dataset_tsv: Path | None,
) -> list[str]:
    source_norm = str(reference_source).strip().lower()
    if source_norm == "dataset":
        if dataset_tsv is None:
            raise ValueError("dataset reference source requires dataset_tsv")
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        locus_by_candidate = {
            str(row.candidate_id): str(row.source_locus_id)
            for row in dataset[["candidate_id", "source_locus_id"]].itertuples(
                index=False
            )
        }
        return [locus_by_candidate[str(reference_id)] for reference_id in reference_ids]
    if source_norm == "validated_faa":
        return [_parse_locus_id(reference_id) for reference_id in reference_ids]
    raise ValueError(
        f"Unsupported scoring.reference_source value for ESM retrieval: {reference_source}"
    )


def _grouped_top_n_means(
    similarity: np.ndarray,
    reference_groups: list[str],
    top_n: int,
) -> np.ndarray:
    group_to_indices: dict[str, list[int]] = {}
    for idx, group_id in enumerate(reference_groups):
        group_to_indices.setdefault(group_id, []).append(idx)

    grouped = np.empty((similarity.shape[0], len(group_to_indices)), dtype=np.float32)
    for group_idx, col_indices in enumerate(group_to_indices.values()):
        grouped[:, group_idx] = similarity[:, col_indices].max(axis=1)

    k = max(1, min(int(top_n), grouped.shape[1]))
    part = np.partition(grouped, -k, axis=1)
    return part[:, -k:].mean(axis=1)


def score_esm_orfs(
    reference_pt: Path,
    reference_ids: Path,
    reference_source: str,
    orfs_tsv: Path,
    genome_id: str,
    out_tsv: Path,
    top_n: int,
    dataset_tsv: Path | None = None,
    model: str = "facebook/esm2_t6_8M_UR50D",
    layer: int = -1,
    max_residues: int = 1022,
    chunk_overhang: int = 0,
    device: str = "cpu",
    score_batch_size: int = 2048,
) -> None:
    if int(score_batch_size) < 1:
        raise ValueError("score_batch_size must be >= 1")

    header = pd.read_csv(orfs_tsv, sep="\t", nrows=0)
    validate_columns(header, "orfs")
    orfs = load_orf_shard(orfs_tsv=orfs_tsv, genome_id=genome_id)
    reference_ids_list, reference_norm = _load_reference_embeddings(
        reference_pt, reference_ids
    )
    reference_groups = _reference_groups(
        reference_ids=reference_ids_list,
        reference_source=reference_source,
        dataset_tsv=dataset_tsv,
    )

    embedder = ESM2LongEmbedder(
        LongEmbeddingConfig(
            model_name=str(model),
            layer=int(layer),
            device=str(device),
            max_residues=int(max_residues),
            chunk_overhang=int(chunk_overhang),
            fixed_batch_size=100,
        )
    )

    best_scores: list[float] = []
    best_match_ids: list[str] = []
    top_means: list[float] = []
    sequences = [str(seq) for seq in orfs["peptide_seq"].astype(str).tolist()]
    for start in range(0, len(sequences), int(score_batch_size)):
        end = min(start + int(score_batch_size), len(sequences))
        batch_embeddings = embedder.embed_batch(sequences[start:end])
        if batch_embeddings.ndim != 2:
            raise ValueError(
                f"ORF embedder returned non-2D tensor shape={tuple(batch_embeddings.shape)}"
            )
        if int(batch_embeddings.shape[1]) != int(reference_norm.shape[1]):
            raise ValueError(
                "ESM ORF retrieval embedding dimension mismatch: "
                f"reference_dim={int(reference_norm.shape[1])} orf_dim={int(batch_embeddings.shape[1])}"
            )
        orf_norm = F.normalize(batch_embeddings, dim=1)
        similarity = torch.matmul(orf_norm, reference_norm.T).cpu().numpy()
        best_idx = similarity.argmax(axis=1)
        best_scores.extend(
            similarity[np.arange(similarity.shape[0]), best_idx].tolist()
        )
        best_match_ids.extend(reference_ids_list[idx] for idx in best_idx.tolist())
        top_means.extend(
            _grouped_top_n_means(similarity, reference_groups, int(top_n)).tolist()
        )

    out_df = orfs.copy()
    out_df["esm_similarity_score"] = np.asarray(best_scores, dtype=np.float32)
    out_df["esm_best_match_id"] = best_match_ids
    out_df["esm_top_n_mean_similarity"] = np.asarray(top_means, dtype=np.float32)
    out_df = out_df.sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    validate_esm_orf_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


_snakemake_obj = globals().get("snakemake")
if _snakemake_obj is not None:
    log_entries = getattr(_snakemake_obj, "log", [])
    if log_entries:
        sys.stderr = sys.stdout = open(str(log_entries[0]), "w", encoding="utf-8")
    dataset_path_raw = getattr(getattr(_snakemake_obj, "input"), "dataset_tsv", None)
    if dataset_path_raw is None or (
        isinstance(dataset_path_raw, (list, tuple)) and len(dataset_path_raw) == 0
    ):
        dataset_path = None
    else:
        dataset_path = Path(str(dataset_path_raw))
    score_esm_orfs(
        reference_pt=Path(
            str(getattr(getattr(_snakemake_obj, "input"), "reference_pt"))
        ),
        reference_ids=Path(
            str(getattr(getattr(_snakemake_obj, "input"), "reference_ids"))
        ),
        reference_source=str(
            getattr(getattr(_snakemake_obj, "params"), "reference_source")
        ),
        dataset_tsv=dataset_path,
        orfs_tsv=Path(str(getattr(getattr(_snakemake_obj, "input"), "orfs_tsv"))),
        genome_id=str(getattr(getattr(_snakemake_obj, "wildcards"), "genome_id")),
        out_tsv=Path(str(getattr(getattr(_snakemake_obj, "output"), "tsv"))),
        top_n=int(getattr(getattr(_snakemake_obj, "params"), "top_n")),
        model=str(getattr(getattr(_snakemake_obj, "params"), "model")),
        layer=int(getattr(getattr(_snakemake_obj, "params"), "layer")),
        max_residues=int(getattr(getattr(_snakemake_obj, "params"), "max_residues")),
        chunk_overhang=int(
            getattr(getattr(_snakemake_obj, "params"), "chunk_overhang")
        ),
        device=str(getattr(getattr(_snakemake_obj, "params"), "device")),
        score_batch_size=int(
            getattr(getattr(_snakemake_obj, "params"), "score_batch_size")
        ),
    )
