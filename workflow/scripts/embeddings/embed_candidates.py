import json
import random
import sys
from pathlib import Path

import pandas as pd
import torch
from workflow.contracts.embeddings import (
    LongEmbeddingConfig,
    validate_embeddings_alignment,
    validate_embeddings_meta,
)
from workflow.contracts.tsv import validate_precursor_dataset_tsv
from workflow.scripts.embeddings.esm_long_embedder import (
    ESM2LongEmbedder,
    pool_residue_embeddings,
    resolve_device,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
    max_residues: int = 1022,
    chunk_overhang: int = 0,
    fixed_batch_size: int = 100,
) -> tuple[torch.Tensor, str]:
    embedder = ESM2LongEmbedder(
        LongEmbeddingConfig(
            model_name=model_name,
            layer=int(layer),
            device=str(device),
            max_residues=int(max_residues),
            chunk_overhang=int(chunk_overhang),
            fixed_batch_size=int(fixed_batch_size),
        )
    )
    tensor = embedder.embed_batch(sequences=sequences)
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
    max_residues: int = 1022,
    chunk_overhang: int = 0,
) -> None:
    random.seed(seed)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)

    df = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(df)
    if not df.empty:
        df = df.sort_values(["candidate_id"], kind="mergesort")

    candidate_ids = df["candidate_id"].astype(str).tolist()
    sequences = df["peptide_seq"].astype(str).tolist()

    backend_name = str(backend).lower()
    if backend_name != "esm2":
        raise ValueError(
            f"Unsupported embeddings.backend='{backend}'. Only 'esm2' is supported."
        )
    tensor, pooling_name = _esm2_batch_embeddings(
        sequences=sequences,
        model_name=model,
        layer=int(layer),
        device=str(device),
        max_residues=int(max_residues),
        chunk_overhang=int(chunk_overhang),
    )

    validate_embeddings_alignment(candidate_ids, int(tensor.shape[0]))

    output_pt.parent.mkdir(parents=True, exist_ok=True)
    output_ids.parent.mkdir(parents=True, exist_ok=True)
    output_meta.parent.mkdir(parents=True, exist_ok=True)

    torch.save(tensor, output_pt)
    output_ids.write_text(
        "\n".join(candidate_ids) + ("\n" if candidate_ids else ""), encoding="utf-8"
    )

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

    def _required_param(name: str) -> object:
        params = snakemake.params
        if isinstance(params, dict):
            if name not in params:
                raise KeyError(f"Missing required Snakemake param: {name}")
            return params[name]
        if hasattr(params, name):
            return getattr(params, name)
        raise KeyError(f"Missing required Snakemake param: {name}")

    build_embeddings(
        Path(snakemake.input.tsv),
        Path(snakemake.output.embeddings_pt),
        Path(snakemake.output.embeddings_ids),
        Path(snakemake.output.meta_json),
        int(_required_param("seed")),
        str(_required_param("backend")),
        str(_required_param("model")),
        int(_required_param("layer")),
        str(_required_param("device")),
        int(_required_param("max_residues")),
        int(_required_param("chunk_overhang")),
    )
