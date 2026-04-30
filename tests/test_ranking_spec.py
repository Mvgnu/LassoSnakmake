from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.ranking.rank_orf_retrieval import rank_orf_retrieval


def _run_rank(
    out_tsv: Path,
    out_regions_tsv: Path,
    primary_score: str = "esm_top_n_mean_similarity",
    min_rule_score: float | None = None,
    top_n_per_genome: int = 0,
    cluster_input_mode: str = "top_n_per_genome",
    cluster_top_n_per_genome: int = 50,
    blast_tsv: Path | None = None,
    rules_tsv: Path | None = None,
    hmm_tsv: Path | None = None,
    esm_tsv: Path | None = None,
) -> None:
    cds_tsv = out_tsv.parent / "cds.tsv"
    pd.DataFrame(
        columns=[
            "cds_id",
            "genome_id",
            "contig_id",
            "record_id",
            "strand",
            "frame",
            "nt_start_cds",
            "nt_end_cds",
            "start_codon_triplet",
            "stop_codon_triplet",
            "protein_id",
            "locus_tag",
            "gene",
            "source_path",
        ]
    ).to_csv(cds_tsv, sep="\t", index=False)
    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            cds_tsv=str(cds_tsv),
            blast_tsv=[] if blast_tsv is None else str(blast_tsv),
            rules_tsv=[] if rules_tsv is None else str(rules_tsv),
            hmm_tsv=[] if hmm_tsv is None else str(hmm_tsv),
            esm_tsv=[] if esm_tsv is None else str(esm_tsv),
        ),
        output=SimpleNamespace(tsv=str(out_tsv), regions_tsv=str(out_regions_tsv)),
        params={
            "primary_score": primary_score,
            "min_rule_score": min_rule_score,
            "top_n_per_genome": top_n_per_genome,
            "cluster_input_mode": cluster_input_mode,
            "cluster_top_n_per_genome": cluster_top_n_per_genome,
            "weights": {
                "hmm_bitscore": 0.0,
                "hmm_hit": 0.0,
                "blast_bitscore": 0.0,
                "blast_top_n_mean_similarity": 0.0,
                "rule_score": 0.0,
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
                "nt_end_orf": 100,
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


def _write_rules(path: Path) -> None:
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
                "rule_score": 9.5,
                "predicted_core_seq": "BB",
                "predicted_leader_seq": "B",
                "predicted_core_len": 2,
                "predicted_leader_len": 1,
                "predicted_cleavage_position": 1,
                "predicted_orientation": "leader_core",
                "rule_confidence": "high",
                "rule_reasons": "ring_closure:+4.50",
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
                "rule_score": 3.0,
                "predicted_core_seq": "AA",
                "predicted_leader_seq": "A",
                "predicted_core_len": 2,
                "predicted_leader_len": 1,
                "predicted_cleavage_position": 1,
                "predicted_orientation": "leader_core",
                "rule_confidence": "low",
                "rule_reasons": "core_start:+1.00",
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
                "rule_score": 5.0,
                "predicted_core_seq": "CC",
                "predicted_leader_seq": "C",
                "predicted_core_len": 2,
                "predicted_leader_len": 1,
                "predicted_cleavage_position": 1,
                "predicted_orientation": "leader_core",
                "rule_confidence": "medium",
                "rule_reasons": "core_length:+1.00",
            },
        ]
    ).sort_values(["genome_id", "contig_id", "nt_start_orf", "orf_id"], kind="mergesort").to_csv(path, sep="\t", index=False)


def _write_blast(path: Path) -> None:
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
                "blast_bitscore": 55.0,
                "blast_evalue": 1e-9,
                "blast_best_match_id": "c2",
                "blast_top_n_mean_similarity": 55.0,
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
                "blast_bitscore": 80.0,
                "blast_evalue": 1e-12,
                "blast_best_match_id": "c1",
                "blast_top_n_mean_similarity": 70.0,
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
                "blast_bitscore": 20.0,
                "blast_evalue": 1e-2,
                "blast_best_match_id": "c3",
                "blast_top_n_mean_similarity": 20.0,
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


def test_region_clustering_collapses_same_stop_hits(tmp_path: Path) -> None:
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_overlap_esm(esm_tsv)

    _run_rank(out_tsv, out_regions_tsv, esm_tsv=esm_tsv, cluster_input_mode="all_ranked")

    regions = pd.read_csv(out_regions_tsv, sep="\t")
    assert regions["representative_orf_id"].tolist() == ["o1", "o3"]
    assert regions["cluster_size"].tolist() == [2, 1]


def test_region_clustering_can_limit_to_top_n_per_genome(tmp_path: Path) -> None:
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_overlap_esm(esm_tsv)

    _run_rank(
        out_tsv,
        out_regions_tsv,
        esm_tsv=esm_tsv,
        cluster_input_mode="top_n_per_genome",
        cluster_top_n_per_genome=1,
    )

    regions = pd.read_csv(out_regions_tsv, sep="\t")
    assert regions["representative_orf_id"].tolist() == ["o1"]
    assert regions["cluster_size"].tolist() == [1]


def test_ranking_can_use_rule_score_and_apply_rule_cutoff(tmp_path: Path) -> None:
    rules_tsv = tmp_path / "rules.tsv"
    esm_tsv = tmp_path / "esm.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_rules(rules_tsv)
    _write_esm(esm_tsv)

    _run_rank(
        out_tsv,
        out_regions_tsv,
        primary_score="rule_score",
        min_rule_score=4.0,
        rules_tsv=rules_tsv,
        esm_tsv=esm_tsv,
    )

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["orf_id"].tolist() == ["o2", "o3"]
    assert ranked["rule_score"].tolist() == [9.5, 5.0]
    assert ranked["predicted_core_seq"].tolist() == ["BB", "CC"]


def test_ranking_can_use_blast_top_n_mean_similarity(tmp_path: Path) -> None:
    blast_tsv = tmp_path / "blast.tsv"
    out_tsv = tmp_path / "retrieved.tsv"
    out_regions_tsv = tmp_path / "regions.tsv"
    _write_blast(blast_tsv)

    _run_rank(
        out_tsv,
        out_regions_tsv,
        primary_score="blast_top_n_mean_similarity",
        blast_tsv=blast_tsv,
    )

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["orf_id"].tolist() == ["o1", "o2", "o3"]
    assert ranked["blast_best_match_id"].tolist() == ["c1", "c2", "c3"]
