
import pandas as pd
import pytest

from workflow.contracts.coords import validate_interval, validate_strand_frame
from workflow.contracts.embeddings import validate_embeddings_alignment, validate_embeddings_meta
from workflow.contracts.ids import candidate_id, orf_id, peptide_hash
from workflow.contracts.json_contracts import (
    validate_codon_usage_payload,
    validate_genotyping_report,
    validate_holdout_summary,
    validate_qc_report,
    validate_run_manifest,
)
from workflow.contracts.tsv import (
    validate_conservation_frameaware_tsv,
    validate_conservation_metrics_tsv,
    validate_esm_scores_tsv,
    validate_genotyping_coverage_summary_tsv,
    validate_genotyping_mapping_qc_tsv,
    validate_genotyping_outliers_tsv,
    validate_genotyping_samples_tsv,
    validate_genotyping_variant_effects_tsv,
    validate_genotyping_variants_tsv,
    validate_hmm_scores_tsv,
    validate_holdout_cases_tsv,
    validate_holdout_topk_tsv,
    validate_occurrences_tsv,
    validate_orfs_tsv,
    validate_probe_scores_tsv,
    validate_precursor_dataset_tsv,
    validate_ranked_candidates_tsv,
    validate_rules_scores_tsv,
)


def test_peptide_hash_stable() -> None:
    assert peptide_hash("MKT") == peptide_hash("mkt")


def test_orf_and_candidate_id_stable() -> None:
    oid1 = orf_id("g1", "g1::c1", "+", 0, 3, 30, peptide_hash("MKL"))
    oid2 = orf_id("g1", "g1::c1", "+", 0, 3, 30, peptide_hash("MKL"))
    assert oid1 == oid2

    cid1 = candidate_id("g1", "g1::c1", "+", 0, 6, 15, "MKL", "anchor1")
    cid2 = candidate_id("g1", "g1::c1", "+", 0, 6, 15, "MKL", "anchor1")
    assert cid1 == cid2


def test_coordinate_rules_reject_invalid() -> None:
    with pytest.raises(ValueError):
        validate_interval(10, 5)
    with pytest.raises(ValueError):
        validate_strand_frame("?", 0)
    with pytest.raises(ValueError):
        validate_strand_frame("+", 3)


def test_validate_orf_dataset_occurrence_contracts() -> None:
    orfs = pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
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
            }
        ]
    )
    validate_orfs_tsv(orfs)

    dataset = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 15,
                "source_locus_id": "o1",
            }
        ]
    )
    validate_precursor_dataset_tsv(dataset)

    occurrences = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o1",
            }
        ]
    )
    validate_occurrences_tsv(occurrences)


def test_occurrences_reject_invalid_orf_type() -> None:
    bad = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "bad",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o1",
            }
        ]
    )
    with pytest.raises(ValueError):
        validate_occurrences_tsv(bad)


def test_validate_score_contracts() -> None:
    hmm = pd.DataFrame(
        [{"candidate_id": "c1", "hmm_hit": True, "hmm_evalue": 1e-5, "hmm_bitscore": 7.0}]
    )
    validate_hmm_scores_tsv(hmm)

    rules = pd.DataFrame(
        [{"candidate_id": "c1", "rule_score": 1.2, "rule_failed_constraints": "", "rule_pass": True}]
    )
    validate_rules_scores_tsv(rules)

    esm = pd.DataFrame([{"candidate_id": "c1", "esm_similarity_score": 0.5}])
    validate_esm_scores_tsv(esm)


def test_validate_qc_report_contract() -> None:
    payload = {
        "ok": True,
        "failures": [],
        "summary": {
            "dataset_n": 1,
            "ranked_n": 1,
            "occurrences_n": 1,
            "conservation_n": 1,
        },
        "config_hash": "abc",
        "run_id": "run_1",
    }
    validate_qc_report(payload)

    payload_bad = dict(payload)
    payload_bad["summary"] = {"dataset_n": 1}
    with pytest.raises(ValueError):
        validate_qc_report(payload_bad)

    payload_bad_hash = dict(payload)
    payload_bad_hash["config_hash"] = ""
    with pytest.raises(ValueError):
        validate_qc_report(payload_bad_hash)


def test_validate_run_manifest_contract() -> None:
    payload = {
        "run_id": "run_20260223T000000Z_abc123",
        "timestamp_utc": "2026-02-23T00:00:00+00:00",
        "git_commit": "abc123",
        "config_sha256": "a" * 64,
        "config_normalized_path": "output/provenance/config.normalized.yaml",
        "config_normalized": {"dataset": {"enabled": True}},
        "enabled_domains": {"dataset": True, "ranking": True},
        "input_checksums": {"input/a.gbk": "b" * 64},
        "software_versions": {"python": "3.14.2", "snakemake": "9.13.4"},
    }
    validate_run_manifest(payload)

    payload_bad = dict(payload)
    payload_bad["software_versions"] = {"python": "3.14.2"}
    with pytest.raises(ValueError):
        validate_run_manifest(payload_bad)


def test_validate_embeddings_contracts() -> None:
    validate_embeddings_alignment(["c1", "c2"], 2)
    with pytest.raises(ValueError):
        validate_embeddings_alignment(["c1"], 2)

    meta = {
        "backend": "aa_composition",
        "model": "m",
        "layer": -1,
        "device": "cpu",
        "dtype": "float32",
        "pooling": "aa_composition",
        "seed": 42,
        "num_candidates": 2,
        "embedding_dim": 20,
    }
    validate_embeddings_meta(meta)


def test_ranked_candidates_require_contiguous_ranks() -> None:
    ranked_ok = pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 0.4},
            {"candidate_id": "c2", "candidate_rank": 2, "composite_score": 0.3},
        ]
    )
    validate_ranked_candidates_tsv(ranked_ok)

    ranked_bad = pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 0.4},
            {"candidate_id": "c2", "candidate_rank": 3, "composite_score": 0.3},
        ]
    )
    with pytest.raises(ValueError):
        validate_ranked_candidates_tsv(ranked_bad)


def test_conservation_metrics_p_value_and_null_n_bounds() -> None:
    valid = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "observed_recurrence": 1,
                "observed_identity": 0.5,
                "null_N": 10,
                "null_mean": 0.2,
                "null_std": 0.1,
                "p_value": 0.4,
                "z_score": 1.0,
            }
        ]
    )
    validate_conservation_metrics_tsv(valid)

    invalid = valid.copy()
    invalid.loc[0, "p_value"] = 1.2
    with pytest.raises(ValueError):
        validate_conservation_metrics_tsv(invalid)

    invalid2 = valid.copy()
    invalid2.loc[0, "null_N"] = 0
    with pytest.raises(ValueError):
        validate_conservation_metrics_tsv(invalid2)


def test_conservation_frameaware_metrics_bounds() -> None:
    valid = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "observed_recurrence": 1,
                "observed_survival": 1.0,
                "observed_identity": 0.5,
                "null_N": 10,
                "null_survival_mean": 0.7,
                "null_survival_std": 0.1,
                "null_identity_mean": 0.3,
                "null_identity_std": 0.1,
                "p_survival": 0.2,
                "p_identity": 0.4,
                "z_identity": 1.0,
            }
        ]
    )
    validate_conservation_frameaware_tsv(valid)

    invalid = valid.copy()
    invalid.loc[0, "p_identity"] = 1.5
    with pytest.raises(ValueError):
        validate_conservation_frameaware_tsv(invalid)


def test_probe_scores_contract() -> None:
    valid = pd.DataFrame(
        [
            {"type": "decoy", "seq_id": "d1", "best_similarity": 0.2, "top_n_mean_similarity": 0.1},
            {"type": "positive", "seq_id": "p1", "best_similarity": 0.8, "top_n_mean_similarity": 0.7},
        ]
    ).sort_values(["type", "seq_id"], kind="mergesort")
    validate_probe_scores_tsv(valid)

    invalid = valid.copy()
    invalid.loc[0, "type"] = "bad"
    with pytest.raises(ValueError):
        validate_probe_scores_tsv(invalid)


def test_holdout_cases_and_topk_contracts() -> None:
    cases = pd.DataFrame(
        [
            {
                "case_id": "case_1",
                "peptidase_accession": "WP_1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "record_id": "c1",
                "locus_start": 10,
                "locus_end": 40,
                "window_start": 0,
                "window_end": 100,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    )
    validate_holdout_cases_tsv(cases)

    topk = pd.DataFrame(
        [
            {
                "case_id": "case_1",
                "method": "identity_loo",
                "peptidase_accession": "WP_1",
                "rank": 3,
                "top1": 0,
                "top5": 1,
                "top10": 1,
                "top50": 1,
                "candidate_count": 12,
                "holdout_match_count": 1,
            }
        ]
    )
    validate_holdout_topk_tsv(topk)

    topk_bad = topk.copy()
    topk_bad.loc[0, "top1"] = 2
    with pytest.raises(ValueError):
        validate_holdout_topk_tsv(topk_bad)


def test_holdout_summary_contract() -> None:
    payload = {
        "method": "identity_loo",
        "run_id": "run_1",
        "config_hash": "a" * 64,
        "cluster_hits": False,
        "cases_evaluated": 4,
        "ranking_topk": {
            "top1": 0.25,
            "top5": 0.5,
            "top10": 0.75,
            "top50": 1.0,
        },
    }
    validate_holdout_summary(payload)

    payload_bad = dict(payload)
    payload_bad["ranking_topk"] = {"top1": 2.0}
    with pytest.raises(ValueError):
        validate_holdout_summary(payload_bad)


def test_codon_usage_payload_contract() -> None:
    payload = {
        "schema_version": 1,
        "genetic_table": 11,
        "basis": "cds",
        "scope": "global",
        "pseudocount": 1.0,
        "profiles": {
            "__global__": {
                "total_codons": 100,
                "aa": {
                    "M": {"ATG": 1.0},
                    "W": {"TGG": 1.0},
                    "K": {"AAA": 0.4, "AAG": 0.6},
                },
            }
        },
    }
    validate_codon_usage_payload(payload)

    payload_bad = {
        "schema_version": 1,
        "genetic_table": 11,
        "basis": "cds",
        "scope": "global",
        "pseudocount": 1.0,
        "profiles": {
            "__global__": {
                "total_codons": 100,
                "aa": {
                    "K": {"AAA": 0.3, "AAG": 0.3},
                },
            }
        },
    }
    with pytest.raises(ValueError):
        validate_codon_usage_payload(payload_bad)


def test_genotyping_contracts() -> None:
    samples = pd.DataFrame(
        [
            {"sample_id": "s1", "fastq_r1": "s1_R1.fastq.gz", "fastq_r2": "s1_R2.fastq.gz"},
        ]
    )
    validate_genotyping_samples_tsv(samples)

    mapping_qc = pd.DataFrame(
        [
            {
                "sample_id": "s1",
                "total_reads": 100,
                "mapped_reads": 90,
                "mapping_rate": 0.9,
                "properly_paired_rate": 0.85,
                "duplicate_rate": 0.0,
                "mean_depth": 12.0,
                "median_depth": 11.0,
                "breadth_1x": 1.0,
                "breadth_10x": 0.8,
                "toolchain": "bwa+samtools",
                "reference_id": "refhash",
            }
        ]
    )
    validate_genotyping_mapping_qc_tsv(mapping_qc)

    coverage = pd.DataFrame(
        [
            {
                "sample_id": "s1",
                "contig_id": "ctg1",
                "contig_len_nt": 1000,
                "mean_depth": 12.0,
                "median_depth": 11.0,
                "breadth_1x": 1.0,
                "breadth_10x": 0.8,
            }
        ]
    )
    validate_genotyping_coverage_summary_tsv(coverage)

    variants = pd.DataFrame(
        [
            {
                "variant_id": "v1",
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 10,
                "ref": "A",
                "alt": "G",
                "var_type": "snp",
                "qual": 60.0,
                "dp": 30,
                "ad_ref": 2,
                "ad_alt": 28,
                "af": 0.9333,
                "call_state": "fixed_alt",
                "filter_status": "pass",
                "in_repeat_region": False,
                "in_low_coverage_region": False,
                "notes": "",
            }
        ]
    )
    validate_genotyping_variants_tsv(variants)

    outliers = pd.DataFrame(
        [
            {
                "sample_id": "s1",
                "outlier_type": "mixed_population_signal",
                "severity": "warn",
                "metric_name": "mixed_variant_fraction",
                "metric_value": 0.2,
                "threshold": 0.1,
                "evidence_ref": "output/genotyping/variants/variants.tsv",
                "followup_hint": "review mixed calls",
            }
        ]
    )
    validate_genotyping_outliers_tsv(outliers)

    effects = pd.DataFrame(
        [
            {
                "variant_id": "v1",
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 10,
                "ref": "A",
                "alt": "G",
                "af": 0.9333,
                "call_state": "fixed_alt",
                "effect_scope": "cds",
                "effect_kind": "missense",
                "frame": 1,
                "strand": "+",
                "aa_pos": 4,
                "aa_ref": "K",
                "aa_alt": "E",
                "orf_id": None,
                "gene_id": "g1",
                "notes": "",
            }
        ]
    )
    validate_genotyping_variant_effects_tsv(effects)

    report = {
        "run_id": "run_1",
        "config_hash": "a" * 64,
        "reference_id": "refhash",
        "samples_n": 1,
        "per_sample_summary": {
            "s1": {
                "mapping_rate": 0.9,
                "variant_count": 1,
                "variant_fixed": 1,
                "variant_mixed": 0,
                "variant_ambiguous": 0,
                "outlier_count": 1,
            }
        },
        "totals": {
            "variant_count_fixed": 1,
            "variant_count_mixed": 0,
            "variant_count_ambiguous": 0,
        },
        "warnings": ["mixed_population_signal"],
    }
    validate_genotyping_report(report)


def test_genotyping_variants_reject_non_boolean_flags() -> None:
    variants = pd.DataFrame(
        [
            {
                "variant_id": "v1",
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 10,
                "ref": "A",
                "alt": "G",
                "var_type": "snp",
                "qual": 60.0,
                "dp": 30,
                "ad_ref": 2,
                "ad_alt": 28,
                "af": 0.9333,
                "call_state": "fixed_alt",
                "filter_status": "pass",
                "in_repeat_region": "maybe",
                "in_low_coverage_region": False,
                "notes": "",
            }
        ]
    )
    with pytest.raises(ValueError):
        validate_genotyping_variants_tsv(variants)
