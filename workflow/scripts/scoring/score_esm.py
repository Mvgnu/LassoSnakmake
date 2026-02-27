import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from workflow.contracts.embeddings import validate_embeddings_alignment
from workflow.contracts.tsv import validate_esm_scores_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _parse_locus_id(raw_id: str) -> str | None:
    for token in str(raw_id).split("|"):
        if token.startswith("locus="):
            value = token.split("=", 1)[1].strip()
            if value:
                return value
    return None


def _grouped_top_n_means(
    similarity: np.ndarray, ref_ids: list[str], top_n: int
) -> np.ndarray:
    loci = [_parse_locus_id(ref_id) for ref_id in ref_ids]
    if any(value is None for value in loci):
        # Fallback when reference IDs do not carry locus metadata.
        k = max(1, min(int(top_n), similarity.shape[1]))
        part = np.partition(similarity, -k, axis=1)
        return part[:, -k:].mean(axis=1)

    group_to_indices: dict[str, list[int]] = {}
    for idx, locus in enumerate(loci):
        assert locus is not None
        group_to_indices.setdefault(locus, []).append(idx)

    grouped = np.empty((similarity.shape[0], len(group_to_indices)), dtype=np.float32)
    for group_idx, col_indices in enumerate(group_to_indices.values()):
        grouped[:, group_idx] = similarity[:, col_indices].max(axis=1)

    k = max(1, min(int(top_n), grouped.shape[1]))
    part = np.partition(grouped, -k, axis=1)
    return part[:, -k:].mean(axis=1)


def score_esm(
    query_pt: Path,
    query_ids: Path,
    reference_pt: Path,
    reference_ids: Path,
    out_tsv: Path,
    top_n: int,
    score_batch_size: int = 2048,
) -> None:
    query = torch.load(query_pt)
    ids = [
        line.strip()
        for line in query_ids.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    validate_embeddings_alignment(ids, int(query.shape[0]))

    if reference_pt.exists() and reference_ids.exists():
        ref = torch.load(reference_pt)
        if ref.ndim == 1:
            ref = ref.unsqueeze(0)
        ref_ids = [
            line.strip()
            for line in reference_ids.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        validate_embeddings_alignment(ref_ids, int(ref.shape[0]))
        query_norm = F.normalize(query, dim=1) if query.numel() else query
        ref_norm = F.normalize(ref, dim=1) if ref.numel() else ref

        best_scores: list[float] = []
        best_match_ids: list[str] = []
        grouped_scores: list[float] = []

        if query.numel() and ref.numel():
            bs = max(1, int(score_batch_size))
            for start in range(0, int(query_norm.shape[0]), bs):
                q_batch = query_norm[start : start + bs]
                sim = torch.mm(q_batch, ref_norm.T)
                best_idx = sim.argmax(dim=1)
                best_batch_scores = (
                    sim.gather(1, best_idx.unsqueeze(1)).squeeze(1).tolist()
                )
                best_scores.extend(float(value) for value in best_batch_scores)

                best_match_ids.extend(ref_ids[int(idx)] for idx in best_idx.tolist())

                grouped = _grouped_top_n_means(sim.cpu().numpy(), ref_ids, top_n=top_n)
                grouped_scores.extend(float(value) for value in grouped.tolist())
        else:
            best_scores = [0.0] * len(ids)
            best_match_ids = [""] * len(ids)
            grouped_scores = [0.0] * len(ids)
    else:
        best_scores = [0.0] * len(ids)
        best_match_ids = [""] * len(ids)
        grouped_scores = [0.0] * len(ids)

    out_df = pd.DataFrame(
        {
            "candidate_id": ids,
            "esm_similarity_score": best_scores,
            "esm_best_match_id": best_match_ids,
            "esm_top_n_mean_similarity": grouped_scores,
        }
    ).sort_values(["candidate_id"], kind="mergesort")
    validate_esm_scores_tsv(out_df)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    score_esm(
        Path(snakemake.input.query_pt),
        Path(snakemake.input.query_ids),
        Path(snakemake.params.reference_pt),
        Path(snakemake.params.reference_ids),
        Path(snakemake.output.tsv),
        int(snakemake.params.top_n),
    )
