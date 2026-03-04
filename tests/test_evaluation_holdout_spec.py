import json
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from workflow.scripts.genomes.ingest_genomes import ingest_genomes
from workflow.scripts.evaluation.make_holdout_cases import (
    _extract_pep_accession as extract_pep_accession_cases,
)
from workflow.scripts.evaluation.make_holdout_cases import build_holdout_cases
from workflow.scripts.evaluation.run_holdout_identity import (
    _extract_pep_accession as extract_pep_accession_identity,
)
from workflow.scripts.evaluation.run_holdout_identity import run_holdout_identity
from workflow.scripts.evaluation.compare_holdout import compare_holdout_summaries


def _write_gbk(path: Path) -> None:
    record = SeqRecord(Seq("ATG" * 30), id="REC1", name="REC1", description="test")
    record.annotations["molecule_type"] = "DNA"
    feature = SeqFeature(
        location=FeatureLocation(9, 30, strand=1),
        type="CDS",
        qualifiers={
            "protein_id": ["WP_000001.1"],
            "translation": ["MKTMKTM"],
        },
    )
    record.features.append(feature)
    with path.open("w", encoding="utf-8") as handle:
        SeqIO.write([record], handle, "genbank")


def _write_manifest(path: Path) -> None:
    path.write_text(
        json.dumps(
            {
                "run_id": "run_test",
                "timestamp_utc": "2026-03-01T00:00:00+00:00",
                "git_commit": None,
                "config_sha256": "a" * 64,
                "config_normalized_path": "output/provenance/config.normalized.yaml",
                "config_normalized": {"evaluation_holdout": {"enabled": True}},
                "enabled_domains": {"evaluation_holdout": True},
                "input_checksums": {"input/validated_precursors.faa": "b" * 64},
                "software_versions": {"python": "3.14.2", "snakemake": "9.13.4"},
            }
        ),
        encoding="utf-8",
    )


def test_evaluation_holdout_cases_and_identity_method(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"
    cases_tsv_1 = tmp_path / "cases1.tsv"
    cases_tsv_2 = tmp_path / "cases2.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    top_hits_tsv = tmp_path / "top_hits.tsv"
    summary_json = tmp_path / "summary.json"
    compare_json = tmp_path / "compare.json"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")

    build_holdout_cases(
        validated_faa=validated_faa,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv_1,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
    )
    build_holdout_cases(
        validated_faa=validated_faa,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv_2,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
    )
    cases_1 = pd.read_csv(cases_tsv_1, sep="\t")
    cases_2 = pd.read_csv(cases_tsv_2, sep="\t")
    assert cases_1.equals(cases_2)
    assert len(cases_1) == 1
    assert str(cases_1.iloc[0]["peptidase_accession"]) == "WP_000001"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKT",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 15,
                "nt_end_orf": 27,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    _write_manifest(manifest_json)

    run_holdout_identity(
        cases_tsv=cases_tsv_1,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_top_hits_tsv=top_hits_tsv,
        out_summary_json=summary_json,
        method="identity_loo",
        cluster_hits=False,
        top_k_candidates=10,
    )
    topk = pd.read_csv(topk_tsv, sep="\t")
    top_hits = pd.read_csv(top_hits_tsv, sep="\t")
    assert len(topk) == 1
    assert int(topk.iloc[0]["top1"]) == 1
    assert int(topk.iloc[0]["holdout_match_count"]) == 1
    assert len(top_hits) == 2
    assert top_hits["hit_rank"].astype(int).tolist() == [1, 2]
    assert top_hits["candidate_orf_id"].astype(str).tolist()[0] == "o1"
    assert int(top_hits.iloc[0]["is_holdout"]) == 1

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["run_id"] == "run_test"
    assert summary["cluster_hits"] is False
    assert summary["ranking_topk"]["top1"] == 1.0

    compare_holdout_summaries([summary_json], compare_json)
    compare = json.loads(compare_json.read_text(encoding="utf-8"))
    assert int(compare["method_count"]) == 1
    assert compare["best_method_by_top1"] == "identity_loo"


def test_holdout_accession_fallback_parser_is_not_prefix_length_restricted() -> None:
    header = "record|something ABCDEFG123_987654.3 desc"
    assert extract_pep_accession_cases(header) == "ABCDEFG123_987654"
    assert extract_pep_accession_identity(header) == "ABCDEFG123_987654"


def test_evaluation_holdout_dataset_truth_source(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    top_hits_tsv = tmp_path / "top_hits.tsv"
    summary_json = tmp_path / "summary.json"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 0,
                "nt_end_window": 33,
                "source_locus_id": "orf_1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="oracle_window",
    )
    cases = pd.read_csv(cases_tsv, sep="\t")
    assert len(cases) == 1
    assert str(cases.iloc[0]["peptidase_accession"]) == "a1"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKT",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    _write_manifest(manifest_json)

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_top_hits_tsv=top_hits_tsv,
        out_summary_json=summary_json,
        method="identity_loo",
        cluster_hits=False,
        truth_source="dataset",
        top_k_candidates=10,
    )
    topk = pd.read_csv(topk_tsv, sep="\t")
    top_hits = pd.read_csv(top_hits_tsv, sep="\t")
    assert len(topk) == 1
    assert int(topk.iloc[0]["top1"]) == 1
    assert int(topk.iloc[0]["holdout_match_count"]) == 1
    assert len(top_hits) == 1
    assert int(top_hits.iloc[0]["hit_rank"]) == 1


def test_evaluation_holdout_dataset_cases_use_oracle_window_around_peptide_locus(
    tmp_path: Path,
) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    cases_oracle = tmp_path / "cases_oracle.tsv"
    cases_genome = tmp_path / "cases_genome.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 0,
                "nt_end_window": 33,
                "source_locus_id": "orf_1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_oracle,
        window_nt=5,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="oracle_window",
    )
    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_genome,
        window_nt=5,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="genome_wide",
    )

    oracle = pd.read_csv(cases_oracle, sep="\t")
    genome = pd.read_csv(cases_genome, sep="\t")

    assert int(oracle.iloc[0]["locus_start"]) == 12
    assert int(oracle.iloc[0]["locus_end"]) == 21
    assert int(oracle.iloc[0]["window_start"]) == 7
    assert int(oracle.iloc[0]["window_end"]) == 26
    assert int(genome.iloc[0]["window_start"]) == 0
    assert int(genome.iloc[0]["window_end"]) == 90


def test_holdout_identity_fails_when_case_has_zero_candidates(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    top_hits_tsv = tmp_path / "top_hits.tsv"
    summary_json = tmp_path / "summary.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 30,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 45,
                "nt_end_orf": 54,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAA",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")
    _write_manifest(manifest_json)

    with pytest.raises(ValueError, match="zero candidate ORFs"):
        run_holdout_identity(
            cases_tsv=cases_tsv,
            orfs_tsv=orfs_tsv,
            validated_faa=validated_faa,
            run_manifest_json=manifest_json,
            out_topk_tsv=topk_tsv,
            out_top_hits_tsv=top_hits_tsv,
            out_summary_json=summary_json,
            method="identity_loo",
            cluster_hits=False,
            top_k_candidates=10,
            search_scope="oracle_window",
        )


def test_evaluation_holdout_identity_search_scope_genome_wide(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    topk_window = tmp_path / "topk_window.tsv"
    top_hits_window = tmp_path / "top_hits_window.tsv"
    summary_window = tmp_path / "summary_window.json"
    topk_genome = tmp_path / "topk_genome.tsv"
    top_hits_genome = tmp_path / "top_hits_genome.tsv"
    summary_genome = tmp_path / "summary_genome.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 30,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC2",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKT",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")
    _write_manifest(manifest_json)

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_window,
        out_top_hits_tsv=top_hits_window,
        out_summary_json=summary_window,
        method="identity_loo",
        cluster_hits=False,
        top_k_candidates=10,
        search_scope="oracle_window",
    )
    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_genome,
        out_top_hits_tsv=top_hits_genome,
        out_summary_json=summary_genome,
        method="identity_loo",
        cluster_hits=False,
        top_k_candidates=10,
        search_scope="genome_wide",
    )

    window = pd.read_csv(topk_window, sep="\t")
    genome = pd.read_csv(topk_genome, sep="\t")
    assert int(window.iloc[0]["candidate_count"]) == 1
    assert int(genome.iloc[0]["candidate_count"]) == 2
    assert (
        json.loads(summary_genome.read_text(encoding="utf-8"))["search_scope"]
        == "genome_wide"
    )


def test_evaluation_holdout_oracle_window_for_validated_truth(
    tmp_path: Path,
) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"
    cases_tsv = tmp_path / "cases.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")

    build_holdout_cases(
        validated_faa=validated_faa,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        search_scope="oracle_window",
    )
    cases = pd.read_csv(cases_tsv, sep="\t")
    assert int(cases.iloc[0]["window_start"]) == 0
    assert int(cases.iloc[0]["window_end"]) == 42


def test_evaluation_holdout_oracle_window_for_dataset_truth(
    tmp_path: Path,
) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    cases_tsv = tmp_path / "cases.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 0,
                "window_down_nt": 0,
                "nt_start_window": 12,
                "nt_end_window": 21,
                "source_locus_id": "orf_1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="oracle_window",
    )
    cases = pd.read_csv(cases_tsv, sep="\t")
    assert int(cases.iloc[0]["window_start"]) == 0
    assert int(cases.iloc[0]["window_end"]) == 33


def test_evaluation_holdout_cluster_hits_collapses_duplicate_sequences(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    out_no_cluster = tmp_path / "topk_no_cluster.tsv"
    out_no_cluster_hits = tmp_path / "top_hits_no_cluster.tsv"
    summary_no_cluster = tmp_path / "summary_no_cluster.json"
    out_cluster = tmp_path / "topk_cluster.tsv"
    out_cluster_hits = tmp_path / "top_hits_cluster.tsv"
    summary_cluster = tmp_path / "summary_cluster.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 60,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 3,
                "nt_end_orf": 15,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    validated_faa.write_text(">v1|pep=WP_000001\nAAAA\n", encoding="utf-8")
    _write_manifest(manifest_json)

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_no_cluster,
        out_top_hits_tsv=out_no_cluster_hits,
        out_summary_json=summary_no_cluster,
        method="identity_loo",
        cluster_hits=False,
        top_k_candidates=10,
    )
    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_cluster,
        out_top_hits_tsv=out_cluster_hits,
        out_summary_json=summary_cluster,
        method="identity_loo",
        cluster_hits=True,
        top_k_candidates=10,
    )

    no_cluster = pd.read_csv(out_no_cluster, sep="\t")
    cluster = pd.read_csv(out_cluster, sep="\t")
    cluster_hits = pd.read_csv(out_cluster_hits, sep="\t")
    assert int(no_cluster.iloc[0]["candidate_count"]) == 2
    assert int(cluster.iloc[0]["candidate_count"]) == 1
    assert int(cluster.iloc[0]["holdout_match_count"]) == 1
    assert len(cluster_hits) == 1
    assert json.loads(summary_cluster.read_text(encoding="utf-8"))["cluster_hits"] is True


def test_evaluation_holdout_cluster_hits_keeps_i_and_l_distinct(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    out_cluster = tmp_path / "topk_cluster.tsv"
    out_cluster_hits = tmp_path / "top_hits_cluster.tsv"
    summary_cluster = tmp_path / "summary_cluster.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 60,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MIIK",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 3,
                "nt_end_orf": 15,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MLLK",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    validated_faa.write_text(">v1|pep=WP_000001\nMIIK\n", encoding="utf-8")
    _write_manifest(manifest_json)

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_cluster,
        out_top_hits_tsv=out_cluster_hits,
        out_summary_json=summary_cluster,
        method="identity_loo",
        cluster_hits=True,
        top_k_candidates=10,
    )

    cluster = pd.read_csv(out_cluster, sep="\t")
    cluster_hits = pd.read_csv(out_cluster_hits, sep="\t")
    assert int(cluster.iloc[0]["candidate_count"]) == 2
    assert len(cluster_hits) == 2


def test_build_holdout_cases_rejects_unparseable_validated_header(
    tmp_path: Path,
) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"
    cases_tsv = tmp_path / "cases.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    validated_faa.write_text(">bad_header_without_pep\nMKT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="without parseable peptidase accession"):
        build_holdout_cases(
            validated_faa=validated_faa,
            contigs_tsv=contigs_tsv,
            cds_tsv=cds_tsv,
            out_tsv=cases_tsv,
            window_nt=12,
            limit_gbks=0,
            limit_loci=0,
            truth_source="validated_faa",
            search_scope="oracle_window",
        )


def test_build_holdout_cases_fails_when_truth_has_no_matching_cds(
    tmp_path: Path,
) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"
    cases_tsv = tmp_path / "cases.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    validated_faa.write_text(">v1|pep=WP_999999\nMKT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="produced zero rows"):
        build_holdout_cases(
            validated_faa=validated_faa,
            contigs_tsv=contigs_tsv,
            cds_tsv=cds_tsv,
            out_tsv=cases_tsv,
            window_nt=12,
            limit_gbks=0,
            limit_loci=0,
            truth_source="validated_faa",
            search_scope="oracle_window",
        )
