from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.ranking.rank_orf_retrieval import rank_orf_retrieval


def _run_rank(
    out_tsv: Path,
    out_regions_tsv: Path,
    primary_score: str = "esm_top_n_mean_similarity",
    top_n_per_genome: int = 0,
    hmm_tsv: Path | None = None,
    esm_tsv: Path | None = None,
) -> None:
    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            hmm_tsv=[] if hmm_tsv is None else str(hmm_tsv),
            esm_tsv=[] if esm_tsv is None else str(esm_tsv),
        ),
        output=SimpleNamespace(tsv=str(out_tsv), regions_tsv=str(out_regions_tsv)),
        params={
            "primary_score": primary_score,
            "top_n_per_genome": top_n_per_genome,
            "cluster_overlap_threshold": 0.8,
            "weights": {
                "hmm_bitscore": 0.0,
                "hmm_hit": 0.0,
                "esm_similarity_score": 0.0,
                "esm_top_n_mean_similarity": 1.0,
            },
        },
        log=[],
    )
    rank_orf_retrieval(snakemake)


def _write_esm(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "orf_id": "o2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 24,
                "peptide_seq": "BBB",
                "esm_similarity_score": 0.7,
                "esm_best_match_id": "c2",
                "esm_top_n_mean_similarity": 0.7,
            },
            {
                "orf_id": "o1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "peptide_seq": "AAA",
                "esm_similarity_score": 0.9,
                "esm_best_match_id": "c1",
                "esm_top_n_mean_similarity": 0.9,
            },
            {
                "orf_id": "o3",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "peptide_seq": "CCC",
                "esm_similarity_score": 0.8,
                "esm_best_match_id": "c3",
                "esm_top_n_mean_similarity": 0.8,
            },
        ]
    ).sort_values(["genome_id", "contig_id", "nt_start_orf", "orf_id"], kind="mergesort").to_csv(path, sep="\t", index=False)


def _write_overlap_esm(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 100,
                "peptide_seq": "AAA",
                "esm_similarity_score": 0.9,
                "esm_best_match_id": "c1",
                "esm_top_n_mean_similarity": 0.9,
            },
            {
                "orf_id": "o2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 10,
                "nt_end_orf": 90,
                "peptide_seq": "BBB",
                "esm_similarity_score": 0.8,
                "esm_best_match_id": "c2",
                "esm_top_n_mean_similarity": 0.8,
            },
            {
                "orf_id": "o3",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 120,
                "nt_end_orf": 180,
                "peptide_seq": "CCC",
                "esm_similarity_score": 0.7,
                "esm_best_match_id": "c3",
                "esm_top_n_mean_similarity": 0.7,
            },
        ]
    ).sort_values(["genome_id", "contig_id", "nt_start_orf", "orf_id"], kind="mergesort").to_csv(path, sep="\t", index=False)


def test_ranking_is_per_genome_and_score_ordered(tmp_path: Path) -> None:
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_esm(esm_tsv)

    _run_rank(out_tsv, out_regions_tsv, esm_tsv=esm_tsv)

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["orf_id"].tolist() == ["o1", "o2", "o3"]
    assert ranked["orf_retrieval_rank_within_genome"].tolist() == [1, 2, 1]


def test_ranking_top_n_applies_within_genome(tmp_path: Path) -> None:
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_esm(esm_tsv)

    _run_rank(out_tsv, out_regions_tsv, esm_tsv=esm_tsv, top_n_per_genome=1)

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["orf_id"].tolist() == ["o1", "o3"]
    assert ranked["orf_retrieval_rank_within_genome"].tolist() == [1, 1]


def test_region_clustering_collapses_high_overlap_hits(tmp_path: Path) -> None:
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_overlap_esm(esm_tsv)

    _run_rank(out_tsv, out_regions_tsv, esm_tsv=esm_tsv)

    regions = pd.read_csv(out_regions_tsv, sep="\t")
    assert regions["representative_orf_id"].tolist() == ["o1", "o3"]
    assert regions["cluster_size"].tolist() == [2, 1]
