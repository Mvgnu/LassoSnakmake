"""
License: MIT
Author: Magnus Ohle
"""

from __future__ import annotations

import argparse
import json
import re
import unicodedata
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import umap
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.manifold import MDS, TSNE, trustworthiness
from sklearn.metrics import pairwise_distances
from sklearn.preprocessing import normalize

DEFAULT_EMBEDDINGS = Path(
    "/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/scoped_output/embeddings/candidate_embeddings.pt"
)
DEFAULT_IDS = Path(
    "/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/scoped_output/embeddings/candidate_ids.txt"
)
DEFAULT_CANDIDATES = Path(
    "/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/scoped_output/candidates/precursor_dataset.tsv"
)
DEFAULT_LAB_CSV = Path(
    "/Users/magnusohle/cursorprojects/Bioinfo-labrotation/lab_lasso_peptides.csv"
)
DEFAULT_OUTDIR = Path(
    "/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/experimental/candidate_embedding_projections"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Project candidate embedding bank with family-colored plots."
    )
    parser.add_argument("--embeddings-pt", type=Path, default=DEFAULT_EMBEDDINGS)
    parser.add_argument("--ids-txt", type=Path, default=DEFAULT_IDS)
    parser.add_argument("--candidates-tsv", type=Path, default=DEFAULT_CANDIDATES)
    parser.add_argument("--lab-csv", type=Path, default=DEFAULT_LAB_CSV)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument(
        "--family-column",
        default="Lasso peptide",
        help="Lab CSV column used for coloring/legend.",
    )
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument("--umap-neighbors", type=int, default=30)
    parser.add_argument("--umap-min-dist", type=float, default=0.1)
    parser.add_argument("--tsne-perplexity", type=float, default=30.0)
    parser.add_argument("--point-size", type=float, default=26.0)
    parser.add_argument("--point-alpha", type=float, default=0.85)
    return parser.parse_args()


def load_embedding_bank(
    embeddings_pt: Path, ids_txt: Path
) -> tuple[np.ndarray, list[str]]:
    embeddings = torch.load(embeddings_pt, map_location="cpu")
    ids = [line.strip() for line in ids_txt.read_text().splitlines() if line.strip()]
    return embeddings.detach().float().cpu().numpy(), ids


def load_candidate_metadata(
    candidates_tsv: Path,
    lab_csv: Path,
    candidate_ids: list[str],
    family_column: str,
) -> pd.DataFrame:
    candidates = pd.read_csv(candidates_tsv, sep="\t")

    lab = pd.read_csv(lab_csv, sep=";", encoding="utf-8-sig")

    # unsure if this is needed at all tbh
    def normalize_anchor(text: str) -> str:
        normalized = (
            unicodedata.normalize("NFKD", str(text))
            .encode("ascii", "ignore")
            .decode("ascii")
        )
        normalized = normalized.lower().strip()
        normalized = re.sub(r"\([^)]*\)", "", normalized)
        normalized = re.sub(r"[^a-z0-9]+", "_", normalized)
        normalized = re.sub(r"_+", "_", normalized).strip("_")
        return normalized

    lab_lookup = (
        lab.assign(_anchor_key=lab["Lasso peptide"].map(normalize_anchor))
        .drop_duplicates(subset=["_anchor_key"], keep="first")
        .set_index("_anchor_key")
    )
    missing_anchor_ids = sorted(
        set(candidates["anchor_id"].astype(str)) - set(lab_lookup.index.astype(str))
    )
    if missing_anchor_ids:
        raise ValueError(
            f"Could not map {len(missing_anchor_ids)} anchor_id values to {lab_csv.name}, "
            f"examples: {missing_anchor_ids[:10]}"
        )

    metadata = candidates[["candidate_id", "anchor_id"]].copy()
    metadata[family_column] = [
        str(lab_lookup.loc[str(anchor_id), family_column])
        for anchor_id in metadata["anchor_id"].astype(str)
    ]
    metadata = metadata.drop_duplicates(subset=["candidate_id"], keep="first")
    metadata = metadata.set_index("candidate_id").reindex(candidate_ids)
    missing = metadata[family_column].isna()
    if missing.any():
        missing_ids = metadata.index[missing].tolist()[:10]
        raise ValueError(
            f"Missing metadata for {missing.sum()} candidate ids, examples: {missing_ids}"
        )
    metadata = metadata.reset_index().rename(columns={"index": "candidate_id"})
    return metadata


def distance_spearman(reference_distances: np.ndarray, projection: np.ndarray) -> float:
    projected_distances = pairwise_distances(projection, metric="euclidean")
    upper = np.triu_indices_from(reference_distances, k=1)
    return float(
        spearmanr(reference_distances[upper], projected_distances[upper]).statistic
    )


def build_palette(labels: list[str]) -> dict[str, tuple[float, float, float, float]]:
    unique_labels = sorted(set(labels))
    cmap = plt.get_cmap("gist_ncar", len(unique_labels))
    return {label: cmap(i) for i, label in enumerate(unique_labels)}


def plot_projection(
    coords: np.ndarray,
    labels: list[str],
    title: str,
    out_path: Path,
    point_size: float,
    point_alpha: float,
) -> None:
    palette = build_palette(labels)
    unique_labels = sorted(palette)

    fig, ax = plt.subplots(figsize=(13, 9))
    for label in unique_labels:
        mask = np.array([value == label for value in labels], dtype=bool)
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=point_size,
            alpha=point_alpha,
            color=palette[label],
            linewidths=0,
            label=label,
        )

    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")

    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="",
            markersize=7,
            markerfacecolor=palette[label],
            markeredgewidth=0,
            label=label,
        )
        for label in unique_labels
    ]
    ax.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        frameon=False,
        title="Family",
        fontsize=8,
        title_fontsize=9,
        ncol=1,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    embeddings, candidate_ids = load_embedding_bank(args.embeddings_pt, args.ids_txt)
    metadata = load_candidate_metadata(
        args.candidates_tsv,
        args.lab_csv,
        candidate_ids,
        family_column=args.family_column,
    )

    labels = metadata[args.family_column].astype(str).tolist()
    xn = normalize(embeddings, norm="l2")
    cosine_distances = pairwise_distances(xn, metric="cosine")

    pca = PCA(n_components=2, random_state=args.random_state)
    y_pca = pca.fit_transform(xn)

    mds = MDS(
        n_components=2,
        dissimilarity="precomputed",
        metric=True,
        normalized_stress="auto",
        random_state=args.random_state,
        n_init=8,
        max_iter=1000,
    )
    y_mds = mds.fit_transform(cosine_distances)

    reducer = umap.UMAP(
        n_components=2,
        metric="cosine",
        n_neighbors=args.umap_neighbors,
        min_dist=args.umap_min_dist,
        random_state=args.random_state,
    )
    y_umap = reducer.fit_transform(xn)

    tsne = TSNE(
        n_components=2,
        metric="cosine",
        init="pca",
        learning_rate="auto",
        perplexity=args.tsne_perplexity,
        random_state=args.random_state,
    )
    y_tsne = tsne.fit_transform(xn)

    projections = {
        "pca": y_pca,
        "mds": y_mds,
        "umap": y_umap,
        "tsne": y_tsne,
    }

    diagnostics: dict[str, dict[str, float]] = {}
    for name, coords in projections.items():
        diagnostics[name] = {
            "trustworthiness_at_15": float(
                trustworthiness(xn, coords, n_neighbors=15, metric="cosine")
            ),
            "pairwise_distance_spearman": distance_spearman(cosine_distances, coords),
        }
    diagnostics["pca"]["explained_variance_sum"] = float(
        pca.explained_variance_ratio_.sum()
    )
    diagnostics["mds"]["stress"] = float(mds.stress_)

    titles = {
        "pca": "PCA candidate embeddings",
        "mds": "MDS candidate embeddings",
        "umap": "UMAP candidate embeddings",
        "tsne": "t-SNE candidate embeddings",
    }
    for name, coords in projections.items():
        plot_projection(
            coords=coords,
            labels=labels,
            title=titles[name],
            out_path=args.outdir / f"{name}_candidate_embeddings.png",
            point_size=args.point_size,
            point_alpha=args.point_alpha,
        )

    metadata_out = metadata.copy()
    for name, coords in projections.items():
        metadata_out[f"{name}_x"] = coords[:, 0]
        metadata_out[f"{name}_y"] = coords[:, 1]
    metadata_out.to_csv(
        args.outdir / "candidate_embedding_projection_coordinates.tsv",
        sep="\t",
        index=False,
    )
    (args.outdir / "candidate_embedding_projection_diagnostics.json").write_text(
        json.dumps(diagnostics, indent=2)
    )


if __name__ == "__main__":
    main()
