
import json
from pathlib import Path
import random
import sys

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.embeddings import validate_embeddings_alignment, validate_embeddings_meta
from workflow.contracts.tsv import validate_precursor_dataset_tsv
from workflow.scripts.esm_long_embedder import (
    ESM2LongEmbedder,
    LongEmbeddingConfig,
    pool_residue_embeddings,
    resolve_device,
)

# Contract: this defines the basis for aa_composition embeddings.
# Changing AA_ORDER changes vector semantics and breaks comparability with existing .pt artifacts.
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INDEX = {aa: idx for idx, aa in enumerate(AA_ORDER)}


def _aa_composition_embedding(seq: str) -> np.ndarray:
    vec = np.zeros((len(AA_ORDER),), dtype=np.float32)
    clean = (seq or "").upper()
    for aa in clean:
        idx = AA_TO_INDEX.get(aa)
        if idx is not None:
            vec[idx] += 1.0
    total = vec.sum()
    if total > 0:
        vec /= total
    return vec


def _pool_residue_embeddings(
    hidden: torch.Tensor,
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor,
    special_token_ids: set[int],
) -> torch.Tensor:
    return pool_residue_embeddings(hidden, input_ids, attention_mask, special_token_ids)


def _esm2_batch_embeddings(
    sequences: list[str],
    model_name: str,
    layer: int,
    device: str,
    batch_size: int,
    max_residues: int = 1022,
    chunk_stride: int = 0,
    max_batch_residues: int = 12000,
) -> tuple[torch.Tensor, str]:
    embedder = ESM2LongEmbedder(
        LongEmbeddingConfig(
            model_name=model_name,
            layer=int(layer),
            device=str(device),
            max_residues=int(max_residues),
            chunk_stride=int(chunk_stride),
            max_batch_residues=int(max_batch_residues),
        )
    )
    tensor = embedder.embed_batch(sequences=sequences, batch_size=max(1, int(batch_size)))
    return tensor, "mean_masked_residue"


def build_embeddings(
    dataset_tsv: Path,
    output_pt: Path,
    output_ids: Path,
    output_meta: Path,
    seed: int,
    backend: str,
    model: str,
    layer: int,
    device: str,
    batch_size: int,
    max_residues: int = 1022,
    chunk_stride: int = 0,
    max_batch_residues: int = 12000,
) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)

    df = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(df)
    if not df.empty:
        df = df.sort_values(["candidate_id"], kind="mergesort")

    candidate_ids = df["candidate_id"].astype(str).tolist() if "candidate_id" in df.columns else []
    sequences = df["peptide_seq"].astype(str).tolist() if "peptide_seq" in df.columns else []

    backend_name = str(backend).lower()
    if backend_name in {"esm2", "esm"}:
        tensor, pooling_name = _esm2_batch_embeddings(
            sequences=sequences,
            model_name=model,
            layer=int(layer),
            device=str(device),
            batch_size=int(batch_size),
            max_residues=int(max_residues),
            chunk_stride=int(chunk_stride),
            max_batch_residues=int(max_batch_residues),
        )
    else:
        if sequences:
            matrix = np.vstack([_aa_composition_embedding(seq) for seq in sequences])
        else:
            matrix = np.zeros((0, len(AA_ORDER)), dtype=np.float32)
        tensor = torch.from_numpy(matrix)
        pooling_name = "aa_composition"

    validate_embeddings_alignment(candidate_ids, int(tensor.shape[0]))

    output_pt.parent.mkdir(parents=True, exist_ok=True)
    output_ids.parent.mkdir(parents=True, exist_ok=True)
    output_meta.parent.mkdir(parents=True, exist_ok=True)

    torch.save(tensor, output_pt)
    output_ids.write_text("\n".join(candidate_ids) + ("\n" if candidate_ids else ""), encoding="utf-8")

    meta = {
        "backend": backend,
        "model": model,
        "layer": int(layer),
        "device": resolve_device(str(device)),
        "dtype": "float32",
        "pooling": pooling_name,
        "seed": int(seed),
        "num_candidates": len(candidate_ids),
        "embedding_dim": int(tensor.shape[1]) if tensor.ndim == 2 else 0,
    }
    validate_embeddings_meta(meta)
    output_meta.write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_embeddings(
        Path(snakemake.input.tsv),
        Path(snakemake.output.embeddings_pt),
        Path(snakemake.output.embeddings_ids),
        Path(snakemake.output.meta_json),
        int(snakemake.params.seed),
        str(snakemake.params.backend),
        str(snakemake.params.model),
        int(snakemake.params.layer),
        str(snakemake.params.device),
        int(snakemake.params.batch_size),
        int(getattr(snakemake.params, "max_residues", 1022)),
        int(getattr(snakemake.params, "chunk_stride", 0)),
        int(getattr(snakemake.params, "max_batch_residues", 12000)),
    )
