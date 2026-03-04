import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from workflow.contracts.embeddings import LongEmbeddingConfig, validate_embeddings_alignment
from workflow.contracts.tsv import (
    validate_columns,
    validate_esm_retrieval_hits_tsv,
    validate_esm_scores_tsv,
    validate_precursor_dataset_tsv,
)
from workflow.scripts.embeddings.esm_long_embedder import ESM2LongEmbedder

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


def _load_query_embeddings(
    query_pt: Path,
    query_ids: Path,
) -> tuple[list[str], torch.Tensor]:
    query = torch.load(query_pt)
    if query.ndim == 1:
        query = query.unsqueeze(0)
    if query.ndim != 2:
        raise ValueError(
            f"Expected 2D query embeddings tensor, got shape={tuple(query.shape)}"
        )

    ids = [
        line.strip()
        for line in query_ids.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    validate_embeddings_alignment(ids, int(query.shape[0]))
    if len(ids) > 0 and int(query.shape[1]) <= 0:
        raise ValueError("Query embeddings must have embedding_dim > 0")

    query_norm = F.normalize(query, dim=1) if query.numel() else query
    return ids, query_norm


def _empty_retrieval_hits() -> pd.DataFrame:
    return pd.DataFrame(
        columns=[
            "candidate_id",
            "candidate_genome_id",
            "hit_rank",
            "hit_orf_id",
            "hit_genome_id",
            "hit_similarity_score",
            "hit_peptide_seq",
        ]
    )


def _trim_hits(
    hits: list[tuple[float, str, str, str]],
    top_k: int,
) -> None:
    hits.sort(key=lambda item: (-float(item[0]), str(item[1])))
    if len(hits) > int(top_k):
        del hits[int(top_k) :]


def _run_orf_retrieval(
    *,
    query_norm: torch.Tensor,
    query_ids: list[str],
    dataset_tsv: Path,
    orfs_tsv: Path,
    top_n: int,
    retrieval_top_k: int,
    retrieval_scope: str,
    model: str,
    layer: int,
    max_residues: int,
    chunk_overhang: int,
    device: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if int(retrieval_top_k) < 1:
        raise ValueError("retrieval_top_k must be >= 1")

    dataset = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(dataset)
    dataset_ids = set(dataset["candidate_id"].astype(str).tolist())
    unknown_ids = [cid for cid in query_ids if cid not in dataset_ids]
    if unknown_ids:
        raise ValueError(
            "ESM ORF retrieval: query candidate_id missing from dataset: "
            + ", ".join(sorted(set(unknown_ids))[:5])
        )

    dataset_indexed = (
        dataset[["candidate_id", "genome_id"]]
        .astype(str)
        .drop_duplicates()
        .sort_values(["candidate_id"], kind="mergesort")
    )
    candidate_genome_by_id = {
        str(row.candidate_id): str(row.genome_id)
        for row in dataset_indexed.itertuples(index=False)
    }

    if not orfs_tsv.exists():
        raise FileNotFoundError(f"ORF retrieval requires existing orfs TSV: {orfs_tsv}")

    header_df = pd.read_csv(orfs_tsv, sep="\t", nrows=0)
    validate_columns(header_df, "orfs")

    scope = str(retrieval_scope).strip().lower()
    if scope not in {"same_genome", "all_orfs"}:
        raise ValueError(
            "Unsupported scoring.esm_retrieval_scope: "
            f"{retrieval_scope} (expected same_genome|all_orfs)"
        )

    query_index = {cid: idx for idx, cid in enumerate(query_ids)}
    candidate_ids_by_genome: dict[str, list[str]] = {}
    for cid in query_ids:
        genome_id = candidate_genome_by_id[cid]
        candidate_ids_by_genome.setdefault(genome_id, []).append(cid)

    raw_hits: dict[str, list[tuple[float, str, str, str]]] = {
        cid: [] for cid in query_ids
    }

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

    chunk_iter = pd.read_csv(
        orfs_tsv,
        sep="\t",
        usecols=["orf_id", "genome_id", "peptide_seq"],
        chunksize=1024,
    )

    for chunk in chunk_iter:
        if scope == "same_genome":
            allowed_genomes = set(candidate_ids_by_genome.keys())
            chunk = chunk[chunk["genome_id"].astype(str).isin(allowed_genomes)].copy()
        if not chunk.empty:
            sequences = [str(seq) for seq in chunk["peptide_seq"].astype(str).tolist()]
            row_orf_ids = [str(x) for x in chunk["orf_id"].astype(str).tolist()]
            row_genomes = [str(x) for x in chunk["genome_id"].astype(str).tolist()]

            orf_embeddings = embedder.embed_batch(sequences)
            if orf_embeddings.ndim != 2:
                raise ValueError(
                    f"ORF embedder returned non-2D tensor shape={tuple(orf_embeddings.shape)}"
                )
            if int(orf_embeddings.shape[1]) != int(query_norm.shape[1]):
                raise ValueError(
                    "ESM ORF retrieval embedding dimension mismatch: "
                    f"query_dim={int(query_norm.shape[1])} orf_dim={int(orf_embeddings.shape[1])}"
                )
            orf_norm = F.normalize(orf_embeddings, dim=1)

            for row_idx, (orf_id, orf_genome, peptide_seq) in enumerate(
                zip(row_orf_ids, row_genomes, sequences)
            ):
                if scope == "same_genome":
                    target_candidates = candidate_ids_by_genome[orf_genome]
                else:
                    target_candidates = query_ids

                row_vec = orf_norm[row_idx]
                for cid in target_candidates:
                    qidx = query_index[cid]
                    score = float(torch.dot(query_norm[qidx], row_vec).item())
                    raw_hits[cid].append((score, orf_id, orf_genome, peptide_seq))
                    if len(raw_hits[cid]) > int(retrieval_top_k) * 4:
                        _trim_hits(raw_hits[cid], int(retrieval_top_k))

    score_rows: list[dict[str, object]] = []
    hits_rows: list[dict[str, object]] = []
    for cid in sorted(query_ids):
        hits = raw_hits[cid]
        if not hits:
            raise ValueError(
                f"ESM ORF retrieval produced no hits for candidate_id={cid}"
            )
        _trim_hits(hits, int(retrieval_top_k))

        best_score, best_orf_id, _best_genome, _best_seq = hits[0]
        k = max(1, min(int(top_n), len(hits)))
        top_mean = float(np.mean([float(item[0]) for item in hits[:k]]))
        score_rows.append(
            {
                "candidate_id": cid,
                "esm_similarity_score": float(best_score),
                "esm_best_match_id": str(best_orf_id),
                "esm_top_n_mean_similarity": top_mean,
            }
        )

        candidate_genome = candidate_genome_by_id[cid]
        for hit_rank, (score, hit_orf_id, hit_genome_id, hit_peptide_seq) in enumerate(
            hits, start=1
        ):
            hits_rows.append(
                {
                    "candidate_id": cid,
                    "candidate_genome_id": candidate_genome,
                    "hit_rank": int(hit_rank),
                    "hit_orf_id": str(hit_orf_id),
                    "hit_genome_id": str(hit_genome_id),
                    "hit_similarity_score": float(score),
                    "hit_peptide_seq": str(hit_peptide_seq),
                }
            )

    out_scores = pd.DataFrame(score_rows).sort_values(["candidate_id"], kind="mergesort")
    out_hits = pd.DataFrame(hits_rows).sort_values(
        ["candidate_id", "hit_rank", "hit_orf_id"], kind="mergesort"
    )
    return out_scores, out_hits


def score_esm(
    query_pt: Path,
    query_ids: Path,
    out_tsv: Path,
    out_hits_tsv: Path,
    top_n: int,
    similarity_mode: str = "candidate_reference",
    reference_mode: str = "dataset_reference",
    dataset_tsv: Path | None = None,
    reference_pt: Path | None = None,
    reference_ids: Path | None = None,
    orfs_tsv: Path | None = None,
    retrieval_scope: str = "same_genome",
    retrieval_top_k: int = 50,
    model: str = "facebook/esm2_t6_8M_UR50D",
    layer: int = -1,
    max_residues: int = 1022,
    chunk_overhang: int = 0,
    device: str = "cpu",
    score_batch_size: int = 2048,
) -> None:
    ids, query_norm = _load_query_embeddings(query_pt, query_ids)

    similarity_mode_norm = str(similarity_mode).strip().lower()

    if similarity_mode_norm == "orf_retrieval":
        if dataset_tsv is None:
            raise ValueError("orf_retrieval mode requires dataset_tsv")
        if orfs_tsv is None:
            raise ValueError("orf_retrieval mode requires orfs_tsv")

        out_df, hits_df = _run_orf_retrieval(
            query_norm=query_norm,
            query_ids=ids,
            dataset_tsv=dataset_tsv,
            orfs_tsv=orfs_tsv,
            top_n=int(top_n),
            retrieval_top_k=int(retrieval_top_k),
            retrieval_scope=str(retrieval_scope),
            model=str(model),
            layer=int(layer),
            max_residues=int(max_residues),
            chunk_overhang=int(chunk_overhang),
            device=str(device),
        )
    elif similarity_mode_norm == "candidate_reference":
        mode = str(reference_mode).strip().lower()
        best_scores: list[float] = []
        best_match_ids: list[str] = []
        grouped_scores: list[float] = []

        if mode == "external":
            if reference_pt is None or reference_ids is None:
                raise ValueError(
                    "reference_mode=external requires reference_pt and reference_ids"
                )
            missing_paths: list[str] = []
            if not reference_pt.exists():
                missing_paths.append(str(reference_pt))
            if not reference_ids.exists():
                missing_paths.append(str(reference_ids))
            if missing_paths:
                raise FileNotFoundError(
                    "ESM scoring reference artifacts are missing: "
                    + ", ".join(missing_paths)
                )

            ref = torch.load(reference_pt)
            if ref.ndim == 1:
                ref = ref.unsqueeze(0)
            if ref.ndim != 2:
                raise ValueError(
                    f"Expected 2D reference embeddings tensor, got shape={tuple(ref.shape)}"
                )
            ref_ids_text = [
                line.strip()
                for line in reference_ids.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            validate_embeddings_alignment(ref_ids_text, int(ref.shape[0]))
            if int(ref.shape[0]) <= 0:
                raise ValueError("ESM reference embeddings must contain at least one row")
            if int(query_norm.shape[1]) != int(ref.shape[1]):
                raise ValueError(
                    "Query/reference embedding dimensions differ: "
                    f"{int(query_norm.shape[1])} vs {int(ref.shape[1])}"
                )
            ref_norm = F.normalize(ref, dim=1) if ref.numel() else ref

            if query_norm.numel():
                bs = max(1, int(score_batch_size))
                for start in range(0, int(query_norm.shape[0]), bs):
                    q_batch = query_norm[start : start + bs]
                    sim = torch.mm(q_batch, ref_norm.T)
                    best_idx = sim.argmax(dim=1)
                    best_batch_scores = (
                        sim.gather(1, best_idx.unsqueeze(1)).squeeze(1).tolist()
                    )
                    best_scores.extend(float(value) for value in best_batch_scores)
                    best_match_ids.extend(ref_ids_text[int(idx)] for idx in best_idx.tolist())
                    grouped = _grouped_top_n_means(
                        sim.cpu().numpy(), ref_ids_text, top_n=top_n
                    )
                    grouped_scores.extend(float(value) for value in grouped.tolist())
        elif mode == "dataset_reference":
            if dataset_tsv is None:
                raise ValueError(
                    "reference_mode=dataset_reference requires dataset_tsv input"
                )
            dataset = pd.read_csv(dataset_tsv, sep="\t")
            validate_precursor_dataset_tsv(dataset)
            dataset_ids = set(dataset["candidate_id"].astype(str).tolist())
            unknown_ids = [cid for cid in ids if cid not in dataset_ids]
            if unknown_ids:
                raise ValueError(
                    "ESM scoring dataset_reference: query candidate_id missing from dataset: "
                    + ", ".join(sorted(set(unknown_ids))[:5])
                )
            if len(ids) < 2:
                raise ValueError(
                    "ESM scoring dataset_reference requires at least 2 candidates to exclude self matches"
                )

            if query_norm.numel():
                bs = max(1, int(score_batch_size))
                for start in range(0, int(query_norm.shape[0]), bs):
                    q_batch = query_norm[start : start + bs]
                    sim = torch.mm(q_batch, query_norm.T).cpu().numpy()
                    for local_idx in range(sim.shape[0]):
                        global_idx = start + local_idx
                        mask = np.ones((sim.shape[1],), dtype=bool)
                        mask[global_idx] = False
                        row_scores = sim[local_idx, mask]
                        row_ids = [ids[idx] for idx in np.where(mask)[0]]
                        if row_scores.size == 0:
                            raise ValueError(
                                f"No non-self references available for candidate_id={ids[global_idx]}"
                            )
                        best_local = int(np.argmax(row_scores))
                        best_scores.append(float(row_scores[best_local]))
                        best_match_ids.append(str(row_ids[best_local]))
                        grouped = _grouped_top_n_means(
                            row_scores.reshape(1, -1), row_ids, top_n=top_n
                        )
                        grouped_scores.append(float(grouped[0]))
        else:
            raise ValueError(
                "Unsupported ESM reference_mode: "
                f"{reference_mode} (expected external|dataset_reference)"
            )

        out_df = (
            pd.DataFrame(
                {
                    "candidate_id": ids,
                    "esm_similarity_score": best_scores,
                    "esm_best_match_id": best_match_ids,
                    "esm_top_n_mean_similarity": grouped_scores,
                }
            )
            .sort_values(["candidate_id"], kind="mergesort")
            .reset_index(drop=True)
        )
        hits_df = _empty_retrieval_hits()
    else:
        raise ValueError(
            "Unsupported scoring.esm_similarity_mode: "
            f"{similarity_mode} (expected candidate_reference|orf_retrieval)"
        )

    validate_esm_scores_tsv(out_df)
    validate_esm_retrieval_hits_tsv(hits_df)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_hits_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)
    hits_df.to_csv(out_hits_tsv, sep="\t", index=False)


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

    def _optional_input_path(raw: object) -> Path | None:
        if isinstance(raw, (list, tuple)):
            if not raw:
                return None
            raw = raw[0]
        if raw is None:
            return None
        text = str(raw).strip()
        if not text:
            return None
        return Path(text)

    reference_pt_raw = str(_required_param("reference_pt")).strip()
    reference_ids_raw = str(_required_param("reference_ids")).strip()

    score_esm(
        query_pt=Path(snakemake.input.query_pt),
        query_ids=Path(snakemake.input.query_ids),
        out_tsv=Path(snakemake.output.tsv),
        out_hits_tsv=Path(snakemake.output.hits_tsv),
        top_n=int(_required_param("top_n")),
        similarity_mode=str(_required_param("similarity_mode")),
        reference_mode=str(_required_param("reference_mode")),
        dataset_tsv=Path(snakemake.input.dataset_tsv),
        reference_pt=Path(reference_pt_raw) if reference_pt_raw else None,
        reference_ids=Path(reference_ids_raw) if reference_ids_raw else None,
        orfs_tsv=_optional_input_path(getattr(snakemake.input, "orfs_tsv", None)),
        retrieval_scope=str(_required_param("retrieval_scope")),
        retrieval_top_k=int(_required_param("retrieval_top_k")),
        model=str(_required_param("model")),
        layer=int(_required_param("layer")),
        max_residues=int(_required_param("max_residues")),
        chunk_overhang=int(_required_param("chunk_overhang")),
        device=str(_required_param("device")),
        score_batch_size=int(_required_param("score_batch_size")),
    )
