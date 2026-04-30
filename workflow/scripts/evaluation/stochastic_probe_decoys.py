"""
License: MIT
Author: Magnus Ohle
"""

import json
import random
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from Bio import SeqIO
from workflow.contracts.embeddings import LongEmbeddingConfig
from workflow.contracts.tsv import (
    validate_precursor_dataset_tsv,
    validate_probe_scores_tsv,
)
from workflow.scripts.embeddings.embed_candidates import ESM2LongEmbedder

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


# Contract: this defines the basis for aa_composition embeddings.
# Changing AA_ORDER changes vector semantics and probe score comparability across runs.
# Actually this is just for a dumbass fallback so yuh
# uhm
# ...
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_INDEX = {aa: idx for idx, aa in enumerate(AA_ORDER)}


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    for record in SeqIO.parse(str(path), "fasta"):
        seq = str(record.seq).upper().strip()
        if not seq:
            continue
        records.append((str(record.id), seq))
    return records


def _aa_composition_matrix(sequences: list[str]) -> np.ndarray:
    matrix = np.zeros((len(sequences), len(AA_ORDER)), dtype=np.float32)
    for row_idx, seq in enumerate(sequences):
        for aa in str(seq or "").upper():
            col = AA_TO_INDEX.get(aa)
            if col is not None:
                matrix[row_idx, col] += 1.0
        total = float(matrix[row_idx].sum())
        if total > 0.0:
            matrix[row_idx] /= total
    return matrix


def _embed_sequences(
    sequences: list[str],
    backend: str,
    model: str,
    layer: int,
    device: str,
    max_residues: int,
    chunk_overhang: int,
) -> torch.Tensor:
    backend_name = str(backend).lower()
    if backend_name == "aa_composition":
        matrix = _aa_composition_matrix(sequences)
        return torch.from_numpy(matrix)
    if backend_name == "esm2":
        embedder = ESM2LongEmbedder(
            LongEmbeddingConfig(
                model_name=model,
                layer=int(layer),
                device=str(device),
                max_residues=int(max_residues),
                chunk_overhang=int(chunk_overhang),
            )
        )
        return embedder.embed_batch(sequences=sequences)
    raise ValueError(f"Unsupported probe_validation.backend='{backend}'")


def _topn_mean(values: np.ndarray, n: int) -> np.ndarray:
    if values.shape[1] == 0:
        return np.zeros((values.shape[0],), dtype=np.float32)
    k = max(1, min(int(n), values.shape[1]))
    part = np.partition(values, -k, axis=1)
    return part[:, -k:].mean(axis=1)


def _reservoir_sample_decoys(
    orf_tsv: Path,
    n_decoys: int,
    min_aa: int,
    max_aa: int,
    excluded_peptides: set[str],
    seed: int,
) -> list[tuple[str, str]]:
    # Validate schema/header once before chunk streaming.
    header_df = pd.read_csv(orf_tsv, sep="\t", nrows=0)
    required = {"orf_id", "peptide_seq", "aa_len"}
    missing = sorted(required - set(header_df.columns))
    if missing:
        raise ValueError(
            f"orf_tsv missing required columns for probe sampling: {missing}"
        )

    rng = random.Random(int(seed))
    samples: list[tuple[str, str]] = []
    seen = 0

    reader = pd.read_csv(
        orf_tsv,
        sep="\t",
        usecols=["orf_id", "peptide_seq", "aa_len"],
        chunksize=50000,
    )
    for chunk in reader:
        for row in chunk.itertuples(index=False):
            seq = str(row.peptide_seq).upper().strip()
            if not seq:
                continue
            aa_len = int(row.aa_len)
            if aa_len < int(min_aa) or aa_len > int(max_aa):
                continue
            if seq in excluded_peptides:
                continue
            seen += 1
            item = (str(row.orf_id), seq)
            if len(samples) < int(n_decoys):
                samples.append(item)
            else:
                j = rng.randint(0, seen - 1)
                if j < int(n_decoys):
                    samples[j] = item
    return samples


def run_probe(
    orf_tsv: Path,
    dataset_tsv: Path,
    positive_faa: Path | None,
    positive_source: str,
    out_scores_tsv: Path,
    out_summary_json: Path,
    seed: int,
    n_decoys: int,
    min_aa: int,
    max_aa: int,
    top_n: int,
    backend: str,
    model: str,
    layer: int,
    device: str,
    batch_size: int,
    max_residues: int,
    chunk_stride: int,
    max_batch_residues: int,
) -> None:
    positive_source_norm = str(positive_source).lower()
    if positive_source_norm == "dataset":
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        dataset = dataset.sort_values(["candidate_id"], kind="mergesort")
        positives = [
            (str(row.candidate_id), str(row.peptide_seq).upper().strip())
            for row in dataset.itertuples(index=False)
            if str(row.peptide_seq).strip()
        ]
    elif positive_source_norm == "fasta":
        if positive_faa is None or not positive_faa.exists():
            raise ValueError(
                "probe_validation positive_source=fasta requires an existing positive_faa"
            )
        positives = _read_fasta_records(positive_faa)
    else:
        raise ValueError(
            f"Unsupported probe_validation.positive_source='{positive_source}'"
        )

    if not positives:
        raise ValueError("No positive sequences available for stochastic probe")

    positive_ids = [item[0] for item in positives]
    positive_seqs = [item[1] for item in positives]
    positive_set = set(positive_seqs)

    decoys = _reservoir_sample_decoys(
        orf_tsv=orf_tsv,
        n_decoys=int(n_decoys),
        min_aa=int(min_aa),
        max_aa=int(max_aa),
        excluded_peptides=positive_set,
        seed=int(seed),
    )
    if not decoys:
        raise ValueError("No decoy ORFs sampled after filtering")

    decoy_ids = [item[0] for item in decoys]
    decoy_seqs = [item[1] for item in decoys]

    positive_emb = _embed_sequences(
        sequences=positive_seqs,
        backend=backend,
        model=model,
        layer=int(layer),
        device=device,
        max_residues=int(max_residues),
        chunk_overhang=int(chunk_stride),
    )
    decoy_emb = _embed_sequences(
        sequences=decoy_seqs,
        backend=backend,
        model=model,
        layer=int(layer),
        device=device,
        max_residues=int(max_residues),
        chunk_overhang=int(chunk_stride),
    )

    positive_norm = (
        F.normalize(positive_emb, dim=1) if positive_emb.numel() else positive_emb
    )
    decoy_norm = F.normalize(decoy_emb, dim=1) if decoy_emb.numel() else decoy_emb

    decoy_sim = (
        torch.mm(decoy_norm, positive_norm.T).cpu().numpy()
        if decoy_norm.numel()
        else np.zeros((0, 0))
    )
    decoy_best = (
        decoy_sim.max(axis=1)
        if decoy_sim.size
        else np.zeros((len(decoy_ids),), dtype=np.float32)
    )
    decoy_top_mean = (
        _topn_mean(decoy_sim, int(top_n))
        if decoy_sim.size
        else np.zeros((len(decoy_ids),), dtype=np.float32)
    )

    if positive_norm.shape[0] <= 1:
        positive_best = np.zeros((positive_norm.shape[0],), dtype=np.float32)
        positive_top_mean = np.zeros((positive_norm.shape[0],), dtype=np.float32)
    else:
        positive_sim = torch.mm(positive_norm, positive_norm.T).cpu().numpy()
        np.fill_diagonal(positive_sim, -np.inf)
        positive_best = positive_sim.max(axis=1)
        k = max(1, min(int(top_n), positive_sim.shape[1] - 1))
        part = np.partition(positive_sim, -k, axis=1)
        positive_top_mean = part[:, -k:].mean(axis=1)

    rows: list[dict[str, Any]] = []
    for seq_id, best, top_mean in zip(
        positive_ids, positive_best.tolist(), positive_top_mean.tolist()
    ):
        rows.append(
            {
                "type": "positive",
                "seq_id": seq_id,
                "best_similarity": float(best),
                "top_n_mean_similarity": float(top_mean),
            }
        )
    for seq_id, best, top_mean in zip(
        decoy_ids, decoy_best.tolist(), decoy_top_mean.tolist()
    ):
        rows.append(
            {
                "type": "decoy",
                "seq_id": seq_id,
                "best_similarity": float(best),
                "top_n_mean_similarity": float(top_mean),
            }
        )

    out_df = pd.DataFrame(rows)
    out_df = out_df.sort_values(["type", "seq_id"], kind="mergesort")
    validate_probe_scores_tsv(out_df)

    summary = {
        "backend": str(backend),
        "positive_source": positive_source_norm,
        "positive_count": int(len(positive_ids)),
        "decoy_count": int(len(decoy_ids)),
        "best_similarity": {
            "positive_mean": float(np.mean(positive_best))
            if len(positive_best)
            else 0.0,
            "positive_median": float(np.median(positive_best))
            if len(positive_best)
            else 0.0,
            "decoy_mean": float(np.mean(decoy_best)) if len(decoy_best) else 0.0,
            "decoy_median": float(np.median(decoy_best)) if len(decoy_best) else 0.0,
        },
        "top_n_mean_similarity": {
            "positive_mean": float(np.mean(positive_top_mean))
            if len(positive_top_mean)
            else 0.0,
            "positive_median": float(np.median(positive_top_mean))
            if len(positive_top_mean)
            else 0.0,
            "decoy_mean": float(np.mean(decoy_top_mean))
            if len(decoy_top_mean)
            else 0.0,
            "decoy_median": float(np.median(decoy_top_mean))
            if len(decoy_top_mean)
            else 0.0,
        },
    }

    out_scores_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_summary_json.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_scores_tsv, sep="\t", index=False)
    out_summary_json.write_text(
        json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8"
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    positive_source = str(snakemake.params.positive_source)
    positive_faa_input = getattr(snakemake.input, "positive_faa", None)
    positive_faa_path: Path | None
    if isinstance(positive_faa_input, (list, tuple)):
        positive_faa_path = (
            Path(str(positive_faa_input[0])) if positive_faa_input else None
        )
    elif positive_faa_input:
        positive_faa_path = Path(str(positive_faa_input))
    else:
        positive_faa_path = None

    run_probe(
        orf_tsv=Path(snakemake.input.orf_tsv),
        dataset_tsv=Path(snakemake.input.dataset_tsv),
        positive_faa=positive_faa_path,
        positive_source=positive_source,
        out_scores_tsv=Path(snakemake.output.scores_tsv),
        out_summary_json=Path(snakemake.output.summary_json),
        seed=int(snakemake.params.seed),
        n_decoys=int(snakemake.params.n_decoys),
        min_aa=int(snakemake.params.min_aa),
        max_aa=int(snakemake.params.max_aa),
        top_n=int(snakemake.params.top_n),
        backend=str(snakemake.params.backend),
        model=str(snakemake.params.model),
        layer=int(snakemake.params.layer),
        device=str(snakemake.params.device),
        batch_size=int(snakemake.params.batch_size),
        max_residues=int(snakemake.params.max_residues),
        chunk_stride=int(snakemake.params.chunk_stride),
        max_batch_residues=int(snakemake.params.max_batch_residues),
    )
