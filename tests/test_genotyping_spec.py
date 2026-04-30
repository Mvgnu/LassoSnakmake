import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from workflow.scripts.genotyping.coverage_anomalies import build_anomaly_masks
from workflow.scripts.genotyping.build_consensus_map import build_consensus_map
from workflow.scripts.genotyping.emit_consensus_contigs import (
    _iupac_code_for_bases,
    build_consensus_contigs,
    build_consensus_contigs_from_map,
)
from workflow.scripts.genotyping.filter_variants import filter_and_summarize_variants
from workflow.scripts.genotyping.normalize_samples import normalize_samples
from workflow.scripts.genotyping.variant_to_proteome import build_variant_effects
from workflow.scripts.genotyping_bench.compare_variants import compare_variants
from workflow.scripts.qc.qc_validate import qc_validate


def _write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def _write_manifest(path: Path) -> None:
    path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "timestamp_utc": "2026-03-01T00:00:00+00:00",
                "git_commit": None,
                "config_sha256": "a" * 64,
                "config_normalized_path": "output/provenance/config.normalized.yaml",
                "config_normalized": {"genotyping": {"enabled": True}},
                "enabled_domains": {"genotyping": True},
                "input_checksums": {"input/genotyping/reference.fna": "b" * 64},
                "software_versions": {"python": "3.14.2", "snakemake": "9.13.4"},
            }
        ),
        encoding="utf-8",
    )


def _write_minimal_dataset_and_ranking(dataset_path: Path, ranked_path: Path) -> None:
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "candidate_id": "c1",
                    "peptide_seq": "MKT",
                    "genome_id": "g1",
                    "contig_id": "g1::ctg1",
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
                    "nt_end_window": 12,
                    "source_locus_id": "loc1",
                }
            ]
        ),
        dataset_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "orf_id": "o1",
                    "genome_id": "g1",
                    "contig_id": "g1::ctg1",
                    "strand": "+",
                    "frame": 0,
                    "nt_start_orf": 0,
                    "nt_end_orf": 9,
                    "peptide_seq": "MKT",
                    "orf_retrieval_rank_within_genome": 1,
                    "retrieval_score": 1.0,
                }
            ]
        ),
        ranked_path,
    )


def test_filter_variants_classifies_call_states_and_report_counts(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 2,
                    "ad_alt": 38,
                    "af": 0.95,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 5,
                    "ref": "C",
                    "alt": "T",
                    "var_type": "snp",
                    "qual": 55.0,
                    "dp": 30,
                    "ad_ref": 18,
                    "ad_alt": 12,
                    "af": 0.4,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 8,
                    "ref": "G",
                    "alt": "A",
                    "var_type": "snp",
                    "qual": 50.0,
                    "dp": 25,
                    "ad_ref": 25,
                    "ad_alt": 0,
                    "af": 0.0,
                    "filter_raw": "PASS",
                },
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 20,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("s1\tctg1\t0\t3\n", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t20\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.9,
        mixed_af_min=0.2,
        mixed_af_max=0.8,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
    )

    variants = pd.read_csv(variants_out_path, sep="\t")
    observed = dict(zip(variants["pos0"].astype(int).tolist(), variants["call_state"].astype(str).tolist()))
    assert observed[1] == "fixed_alt"
    assert observed[5] == "mixed"
    assert observed[8] == "ambiguous"
    assert bool(variants.loc[variants["pos0"] == 1, "in_repeat_region"].iloc[0]) is True

    outliers = pd.read_csv(outliers_out_path, sep="\t")
    assert "mixed_population_signal" in set(outliers["outlier_type"].astype(str).tolist())

    report = json.loads(report_out_path.read_text(encoding="utf-8"))
    assert report["totals"]["variant_count_fixed"] == 1
    assert report["totals"]["variant_count_mixed"] == 1
    assert report["totals"]["variant_count_ambiguous"] == 1


def test_filter_variants_uses_pileup_evidence_when_available(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    pileup_path = tmp_path / "pileup_by_pos.tsv.gz"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 2,
                    "ad_alt": 38,
                    "af": 0.95,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 5,
                    "ref": "A",
                    "alt": "AT",
                    "var_type": "ins",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 4,
                    "ad_alt": 36,
                    "af": 0.9,
                    "filter_raw": "PASS",
                },
            ]
        ),
        raw_variants_path,
    )
    with gzip.open(pileup_path, "wt", encoding="utf-8") as handle:
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref_base": "A",
                    "dp": 40,
                    "a": 20,
                    "c": 0,
                    "g": 20,
                    "t": 0,
                    "n": 0,
                    "del": 0,
                    "ins": 0,
                    "ins_top_seq": None,
                    "ins_top_count": None,
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 5,
                    "ref_base": "A",
                    "dp": 40,
                    "a": 40,
                    "c": 0,
                    "g": 0,
                    "t": 0,
                    "n": 0,
                    "del": 0,
                    "ins": 30,
                    "ins_top_seq": "C",
                    "ins_top_count": 30,
                },
            ]
        ).to_csv(handle, sep="\t", index=False)
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 20,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t20\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.85,
        mixed_af_min=0.15,
        mixed_af_max=0.85,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
        pileup_by_pos_tsv_gz=pileup_path,
    )

    variants = pd.read_csv(variants_out_path, sep="\t").sort_values("pos0", kind="mergesort")
    snp = variants[variants["pos0"].astype(int) == 1].iloc[0]
    insertion = variants[variants["pos0"].astype(int) == 5].iloc[0]
    assert snp["call_state"] == "mixed"
    assert snp["ad_ref"] == 20
    assert snp["ad_alt"] == 20
    assert float(snp["af"]) == 0.5
    assert "pileup_evidence" in str(snp["notes"])
    assert insertion["call_state"] == "ambiguous"
    assert insertion["ad_alt"] == 0
    assert "pileup_insertion_not_top" in str(insertion["notes"])


def test_filter_variants_marks_non_pass_raw_filter_as_filtered(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 1,
                    "ad_alt": 39,
                    "af": 0.975,
                    "filter_raw": "LowQual",
                }
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 20,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t20\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.9,
        mixed_af_min=0.2,
        mixed_af_max=0.8,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
    )
    variants = pd.read_csv(variants_out_path, sep="\t")
    assert variants.loc[0, "filter_status"] == "filtered"
    assert "raw_filter=LowQual" in str(variants.loc[0, "notes"])


def test_filter_variants_boundary_semantics_for_fixed_and_split(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 12,
                    "ad_alt": 18,
                    "af": 0.6,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 11,
                    "ad_alt": 19,
                    "af": 0.61,
                    "filter_raw": "PASS",
                },
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 20,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t20\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.6,
        mixed_af_min=0.4,
        mixed_af_max=0.6,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
    )
    variants = pd.read_csv(variants_out_path, sep="\t").sort_values("pos0", kind="mergesort")
    states = variants["call_state"].astype(str).tolist()
    assert states == ["mixed", "fixed_alt"]


def test_filter_variants_marks_overlapping_pass_variants_as_conflict_filtered(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 4,
                    "ref": "AA",
                    "alt": "TT",
                    "var_type": "mnp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 1,
                    "ad_alt": 39,
                    "af": 0.95,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 5,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 1,
                    "ad_alt": 39,
                    "af": 0.95,
                    "filter_raw": "PASS",
                },
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 30,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t30\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.6,
        mixed_af_min=0.4,
        mixed_af_max=0.6,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
    )
    variants = pd.read_csv(variants_out_path, sep="\t")
    assert set(variants["filter_status"].astype(str).tolist()) == {"filtered"}
    assert all("overlap_conflict" in str(note) for note in variants["notes"].tolist())


def test_filter_variants_keeps_multi_alt_snp_site_as_mixed_with_tag(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "C",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 9,
                    "ad_alt": 11,
                    "af": 0.55,
                    "filter_raw": "PASS",
                },
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 10,
                    "ad_alt": 10,
                    "af": 0.5,
                    "filter_raw": "PASS",
                },
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 30,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t30\n", encoding="utf-8")

    filter_and_summarize_variants(
        manifest_json=manifest_path,
        raw_variants_tsv=raw_variants_path,
        mapping_qc_tsv=mapping_qc_path,
        coverage_summary_tsv=coverage_summary_path,
        repeat_regions_bed=repeat_bed_path,
        callable_regions_bed=callable_bed_path,
        out_variants_tsv=variants_out_path,
        out_outliers_tsv=outliers_out_path,
        out_report_json=report_out_path,
        min_variant_qual=20.0,
        min_variant_depth=10,
        fixed_af_min=0.6,
        mixed_af_min=0.4,
        mixed_af_max=0.6,
        low_mapping_rate_threshold=0.8,
        high_unmapped_rate_threshold=0.2,
        large_gap_threshold=0.1,
        mixed_variant_fraction_warn=0.1,
    )

    variants = pd.read_csv(variants_out_path, sep="\t").sort_values(["variant_id"], kind="mergesort")
    assert set(variants["filter_status"].astype(str).tolist()) == {"pass"}
    assert set(variants["call_state"].astype(str).tolist()) == {"mixed"}
    assert all("multi_alt_site" in str(note) for note in variants["notes"].astype(str).tolist())
    assert not any("overlap_conflict" in str(note) for note in variants["notes"].astype(str).tolist())


def test_filter_variants_rejects_malformed_sample_bed_line(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)

    raw_variants_path = tmp_path / "raw_variants.tsv"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    coverage_summary_path = tmp_path / "coverage_summary.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"
    variants_out_path = tmp_path / "variants.tsv"
    outliers_out_path = tmp_path / "outliers.tsv"
    report_out_path = tmp_path / "genotyping_report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 40,
                    "ad_ref": 1,
                    "ad_alt": 39,
                    "af": 0.95,
                    "filter_raw": "PASS",
                }
            ]
        ),
        raw_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 20,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        coverage_summary_path,
    )
    repeat_bed_path.write_text("s1\tctg1\t0\n", encoding="utf-8")
    callable_bed_path.write_text("s1\tctg1\t0\t20\n", encoding="utf-8")

    with pytest.raises(ValueError, match="expected at least 4 tab-separated fields"):
        filter_and_summarize_variants(
            manifest_json=manifest_path,
            raw_variants_tsv=raw_variants_path,
            mapping_qc_tsv=mapping_qc_path,
            coverage_summary_tsv=coverage_summary_path,
            repeat_regions_bed=repeat_bed_path,
            callable_regions_bed=callable_bed_path,
            out_variants_tsv=variants_out_path,
            out_outliers_tsv=outliers_out_path,
            out_report_json=report_out_path,
            min_variant_qual=20.0,
            min_variant_depth=10,
            fixed_af_min=0.6,
            mixed_af_min=0.4,
            mixed_af_max=0.6,
            low_mapping_rate_threshold=0.8,
            high_unmapped_rate_threshold=0.2,
            large_gap_threshold=0.1,
            mixed_variant_fraction_warn=0.1,
        )


def test_normalize_samples_rejects_empty_required_values(tmp_path: Path) -> None:
    samples_tsv = tmp_path / "samples.tsv"
    out_tsv = tmp_path / "samples.normalized.tsv"
    _write_tsv(
        pd.DataFrame(
            [
                {"sample_id": "s1", "fastq_r1": "", "fastq_r2": "r2.fastq.gz"},
            ]
        ),
        samples_tsv,
    )
    with pytest.raises(ValueError, match="must be non-empty"):
        normalize_samples(samples_tsv=samples_tsv, out_tsv=out_tsv)


def test_variant_to_proteome_rejects_cds_contig_missing_from_fasta(tmp_path: Path) -> None:
    variants_tsv = tmp_path / "variants.tsv"
    cds_catalog_tsv = tmp_path / "cds.catalog.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_effects_tsv = tmp_path / "effects.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 8,
                    "ad_alt": 12,
                    "af": 0.6,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        variants_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "missing_contig",
                    "cds_id": "cds1",
                    "start0": 0,
                    "end0": 3,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 3,
                    "cds_sha256": "a" * 64,
                    "aa_len": 1,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "M",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "parent_cds_id": "",
                    "gene_id": "l1",
                    "gene_symbol": "g1",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                }
            ]
        ),
        cds_catalog_tsv,
    )
    contigs_fna.write_text(">ctg1\nATGAAATTT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="missing from contigs FASTA"):
        build_variant_effects(
            variants_tsv=variants_tsv,
            cds_catalog_tsv=cds_catalog_tsv,
            contigs_fna=contigs_fna,
            out_effects_tsv=out_effects_tsv,
            effect_scope="cds",
        )


def test_variant_effects_emits_all_overlapping_cds_hits(tmp_path: Path) -> None:
    variants_tsv = tmp_path / "variants.tsv"
    cds_catalog_tsv = tmp_path / "cds.catalog.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_effects_tsv = tmp_path / "effects.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 3,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 2,
                    "ad_alt": 18,
                    "af": 0.9,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        variants_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "ctg1",
                    "cds_id": "cds_plus",
                    "start0": 0,
                    "end0": 9,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 9,
                    "cds_sha256": "a" * 64,
                    "aa_len": 3,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKI",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "parent_cds_id": "",
                    "gene_id": "gene_plus",
                    "gene_symbol": "gp",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "ctg1",
                    "cds_id": "cds_minus",
                    "start0": 1,
                    "end0": 7,
                    "strand": "-",
                    "frame": 0,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 6,
                    "cds_sha256": "c" * 64,
                    "aa_len": 2,
                    "aa_sha256": "d" * 64,
                    "aa_sequence": "MK",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "parent_cds_id": "",
                    "gene_id": "gene_minus",
                    "gene_symbol": "gm",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                },
            ]
        ),
        cds_catalog_tsv,
    )
    contigs_fna.write_text(">ctg1\nATGAAATTT\n", encoding="utf-8")

    build_variant_effects(
        variants_tsv=variants_tsv,
        cds_catalog_tsv=cds_catalog_tsv,
        contigs_fna=contigs_fna,
        out_effects_tsv=out_effects_tsv,
        effect_scope="cds",
    )

    effects = pd.read_csv(out_effects_tsv, sep="\t")
    assert effects["variant_id"].tolist() == ["v1", "v1"]
    assert effects["gene_id"].tolist() == ["gene_minus", "gene_plus"]
    assert effects["orf_id"].tolist() == ["cds_minus", "cds_plus"]
    assert sorted(effects["notes"].tolist()) == ["overlap_hit=1/2", "overlap_hit=2/2"]


def test_coverage_anomalies_builds_repeat_and_callable_intervals(tmp_path: Path) -> None:
    depth_path = tmp_path / "depth.tsv.gz"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 25.0,
                    "median_depth": 10.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )

    rows = ["sample_id\tcontig_id\tpos0\tdepth"]
    for pos0 in range(20):
        depth = 10 if pos0 < 10 else 40
        rows.append(f"s1\tctg1\t{pos0}\t{depth}")
    with gzip.open(depth_path, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(rows) + "\n")

    build_anomaly_masks(
        depth_by_pos_tsv_gz=depth_path,
        mapping_qc_tsv=mapping_qc_path,
        out_repeat_regions_bed=repeat_bed_path,
        out_callable_regions_bed=callable_bed_path,
        repeat_window_nt=5,
        repeat_depth_ratio=3.0,
        min_callable_depth=8,
    )

    repeat = pd.read_csv(repeat_bed_path, sep="\t", header=None)
    assert repeat[[2, 3]].values.tolist() == [[10, 15], [15, 20]]

    callable_regions = pd.read_csv(callable_bed_path, sep="\t", header=None)
    assert callable_regions[[2, 3]].values.tolist() == [[0, 10]]


def test_qc_validation_rejects_out_of_bounds_genotyping_variant(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "timestamp_utc": "2026-02-24T00:00:00+00:00",
                "git_commit": None,
                "config_sha256": "a" * 64,
                "config_normalized_path": "output/provenance/config.normalized.yaml",
                "config_normalized": {},
                "enabled_domains": {"genotyping": True},
                "input_checksums": {},
                "software_versions": {"python": "3.12.0", "snakemake": "9.13.4"},
            }
        ),
        encoding="utf-8",
    )

    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    report_path = tmp_path / "qc_report.json"
    genotyping_samples_path = tmp_path / "samples.tsv"
    genotyping_mapping_qc_path = tmp_path / "mapping_qc.tsv"
    genotyping_coverage_summary_path = tmp_path / "coverage_summary.tsv"
    genotyping_variants_path = tmp_path / "variants.tsv"
    genotyping_outliers_path = tmp_path / "outliers.tsv"
    genotyping_report_path = tmp_path / "genotyping_report.json"
    repeat_bed_path = tmp_path / "repeat.bed"
    callable_bed_path = tmp_path / "callable.bed"

    _write_minimal_dataset_and_ranking(dataset_path, ranked_path)
    _write_tsv(
        pd.DataFrame([{"sample_id": "s1", "fastq_r1": "s1_R1.fastq.gz", "fastq_r2": "s1_R2.fastq.gz"}]),
        genotyping_samples_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        genotyping_mapping_qc_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "contig_len_nt": 100,
                    "mean_depth": 20.0,
                    "median_depth": 20.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                }
            ]
        ),
        genotyping_coverage_summary_path,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 100,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 1,
                    "ad_alt": 19,
                    "af": 0.95,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        genotyping_variants_path,
    )
    _write_tsv(
        pd.DataFrame(
            columns=[
                "sample_id",
                "outlier_type",
                "severity",
                "metric_name",
                "metric_value",
                "threshold",
                "evidence_ref",
                "followup_hint",
            ]
        ),
        genotyping_outliers_path,
    )
    genotyping_report_path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "config_hash": "a" * 64,
                "reference_id": "refhash",
                "samples_n": 1,
                "per_sample_summary": {"s1": {"mapping_rate": 0.95}},
                "totals": {
                    "variant_count_fixed": 1,
                    "variant_count_mixed": 0,
                    "variant_count_ambiguous": 0,
                },
                "warnings": [],
            }
        ),
        encoding="utf-8",
    )
    repeat_bed_path.write_text("", encoding="utf-8")
    callable_bed_path.write_text("", encoding="utf-8")

    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            manifest=str(manifest_path),
            dataset_tsv=str(dataset_path),
            ranked_tsv=str(ranked_path),
            genotyping_samples_tsv=str(genotyping_samples_path),
            genotyping_mapping_qc_tsv=str(genotyping_mapping_qc_path),
            genotyping_coverage_summary_tsv=str(genotyping_coverage_summary_path),
            genotyping_repeat_regions_bed=str(repeat_bed_path),
            genotyping_callable_regions_bed=str(callable_bed_path),
            genotyping_variants_tsv=str(genotyping_variants_path),
            genotyping_outliers_tsv=str(genotyping_outliers_path),
            genotyping_report_json=str(genotyping_report_path),
        ),
        output=SimpleNamespace(report=str(report_path)),
        params={"top_n": 25, "conservation_selection_source": "ranking"},
        log=[],
    )
    qc_validate(snakemake)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["ok"] is False
    assert any("genotyping variant out of contig bounds" in msg for msg in report["failures"])


def test_qc_validation_rejects_invalid_baseline_report_contract(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    baseline_report_path = tmp_path / "genotyping_baseline_report.json"
    report_path = tmp_path / "qc_report.json"

    _write_minimal_dataset_and_ranking(dataset_path, ranked_path)
    baseline_report_path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "config_hash": "a" * 64,
                "reference_id": "refhash",
                "samples_n": 1,
                "per_sample_summary": {
                    "s1": {
                        "mapping_rate": 0.95,
                        "variant_count": 1,
                        "variant_fixed": 1,
                        "variant_mixed": 0,
                        "variant_ambiguous": 0,
                        "outlier_count": 0,
                    }
                },
                "totals": {
                    "variant_count_fixed": 1,
                    "variant_count_mixed": 0,
                    "variant_count_ambiguous": 0,
                },
                # Invalid by JSON contract: warning entries must be strings.
                "warnings": [123],
            }
        ),
        encoding="utf-8",
    )

    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            manifest=str(manifest_path),
            dataset_tsv=str(dataset_path),
            ranked_tsv=str(ranked_path),
            genotyping_baseline_report_json=str(baseline_report_path),
        ),
        output=SimpleNamespace(report=str(report_path)),
        params={"top_n": 25, "conservation_selection_source": "ranking"},
        log=[],
    )
    qc_validate(snakemake)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["ok"] is False
    assert any(
        "genotyping_baseline_report contract validation failed" in msg
        for msg in report["failures"]
    )


def test_qc_validation_rejects_invalid_bench_report_contract(tmp_path: Path) -> None:
    manifest_path = tmp_path / "manifest.json"
    _write_manifest(manifest_path)
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    bench_report_path = tmp_path / "genotyping_bench_report.json"
    report_path = tmp_path / "qc_report.json"

    _write_minimal_dataset_and_ranking(dataset_path, ranked_path)
    bench_report_path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "reference_id": "refhash",
                "config_hash_authoritative": "a" * 64,
                "config_hash_baseline": "b" * 64,
                "variant_metrics": {"jaccard_pass": 0.5},
                "consensus_metrics": None,
                "proteome_metrics": None,
                "top_diffs": [
                    {
                        "sample_id": "s1",
                        "contig_id": "ctg1",
                        "pos0": 10,
                        "ref": "A",
                        "alt": "G",
                        # Invalid by JSON contract: required key is missing.
                        "authoritative_call_state": "fixed_alt",
                        "baseline_call_state": "mixed",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            manifest=str(manifest_path),
            dataset_tsv=str(dataset_path),
            ranked_tsv=str(ranked_path),
            genotyping_bench_report_json=str(bench_report_path),
        ),
        output=SimpleNamespace(report=str(report_path)),
        params={"top_n": 25, "conservation_selection_source": "ranking"},
        log=[],
    )
    qc_validate(snakemake)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["ok"] is False
    assert any(
        "genotyping_bench_report contract validation failed" in msg
        for msg in report["failures"]
    )


def test_iupac_code_mapping_supports_multi_base_sets() -> None:
    assert _iupac_code_for_bases({"A", "G"}) == "R"
    assert _iupac_code_for_bases({"C", "G", "T"}) == "B"
    assert _iupac_code_for_bases({"A", "G", "T"}) == "D"
    assert _iupac_code_for_bases({"A", "C", "T"}) == "H"
    assert _iupac_code_for_bases({"A", "C", "G"}) == "V"
    assert _iupac_code_for_bases({"A", "C", "G", "T"}) == "N"


def test_iupac_policy_emits_single_consensus_and_masks_ambiguous(tmp_path: Path) -> None:
    variants_path = tmp_path / "variants.tsv"
    reference_path = tmp_path / "reference.fna"
    samples_path = tmp_path / "samples.tsv"
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
            ]
        ),
        samples_path,
    )
    reference_path.write_text(">ctg1\nAAAAA\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 1,
                    "ad_alt": 19,
                    "af": 0.95,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v2",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "C",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 6,
                    "ad_alt": 14,
                    "af": 0.7,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v3",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 3,
                    "ref": "A",
                    "alt": "T",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 14,
                    "ad_alt": 6,
                    "af": 0.3,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v4",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 4,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 10,
                    "ad_alt": 10,
                    "af": 0.5,
                    "call_state": "ambiguous",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
            ]
        ).sort_values(["sample_id", "contig_id", "pos0", "variant_id"], kind="mergesort"),
        variants_path,
    )

    build_consensus_contigs(
        variants_tsv=variants_path,
        reference_fna=reference_path,
        samples_tsv=samples_path,
        out_contigs_fna=out_fna,
        out_contigs_tsv=out_tsv,
        policy="iupac",
        mask_ambiguous_with_n=True,
        majority_alt_min_af=0.6,
    )

    contigs = pd.read_csv(out_tsv, sep="\t")
    assert sorted(contigs["genome_id"].astype(str).tolist()) == ["s1"]

    fasta_text = out_fna.read_text(encoding="utf-8")
    assert ">s1::ctg1" in fasta_text
    assert "AGMWN" in fasta_text


def test_iupac_policy_encodes_exact_mixed_ties(tmp_path: Path) -> None:
    variants_path = tmp_path / "variants.tsv"
    reference_path = tmp_path / "reference.fna"
    samples_path = tmp_path / "samples.tsv"
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame([{"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"}]),
        samples_path,
    )
    reference_path.write_text(">ctg1\nAAA\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 10,
                    "ad_alt": 10,
                    "af": 0.5,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        variants_path,
    )

    build_consensus_contigs(
        variants_tsv=variants_path,
        reference_fna=reference_path,
        samples_tsv=samples_path,
        out_contigs_fna=out_fna,
        out_contigs_tsv=out_tsv,
        policy="iupac",
        mask_ambiguous_with_n=False,
        majority_alt_min_af=0.6,
    )

    fasta_text = out_fna.read_text(encoding="utf-8")
    assert "ARA" in fasta_text


def test_iupac_consensus_supports_multi_allelic_snp_site(tmp_path: Path) -> None:
    variants_path = tmp_path / "variants.tsv"
    reference_path = tmp_path / "reference.fna"
    samples_path = tmp_path / "samples.tsv"
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame([{"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"}]),
        samples_path,
    )
    reference_path.write_text(">ctg1\nAAA\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "C",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 6,
                    "ad_alt": 7,
                    "af": 0.35,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "multi_alt_site",
                },
                {
                    "variant_id": "v2",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 6,
                    "ad_alt": 7,
                    "af": 0.35,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "multi_alt_site",
                },
            ]
        ).sort_values(["sample_id", "contig_id", "pos0", "variant_id"], kind="mergesort"),
        variants_path,
    )

    build_consensus_contigs(
        variants_tsv=variants_path,
        reference_fna=reference_path,
        samples_tsv=samples_path,
        out_contigs_fna=out_fna,
        out_contigs_tsv=out_tsv,
        policy="iupac",
        mask_ambiguous_with_n=False,
        majority_alt_min_af=0.6,
    )

    fasta_text = out_fna.read_text(encoding="utf-8")
    assert "AVA" in fasta_text


def test_consensus_rejects_overlapping_pass_variants(tmp_path: Path) -> None:
    variants_path = tmp_path / "variants.tsv"
    reference_path = tmp_path / "reference.fna"
    samples_path = tmp_path / "samples.tsv"
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame([{"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"}]),
        samples_path,
    )
    reference_path.write_text(">ctg1\nAAAAAA\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "AA",
                    "alt": "TT",
                    "var_type": "mnp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 1,
                    "ad_alt": 19,
                    "af": 0.95,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v2",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 3,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 1,
                    "ad_alt": 19,
                    "af": 0.95,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
            ]
        ).sort_values(["sample_id", "contig_id", "pos0", "variant_id"], kind="mergesort"),
        variants_path,
    )

    with pytest.raises(ValueError, match="Overlapping pass variants"):
        build_consensus_contigs(
            variants_tsv=variants_path,
            reference_fna=reference_path,
            samples_tsv=samples_path,
            out_contigs_fna=out_fna,
            out_contigs_tsv=out_tsv,
            policy="strict",
            mask_ambiguous_with_n=True,
            majority_alt_min_af=0.6,
        )


def test_majority_consensus_uses_fixed_af_threshold(tmp_path: Path) -> None:
    variants_path = tmp_path / "variants.tsv"
    reference_path = tmp_path / "reference.fna"
    samples_path = tmp_path / "samples.tsv"
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame([{"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"}]),
        samples_path,
    )
    reference_path.write_text(">ctg1\nAAAAA\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 8,
                    "ad_alt": 12,
                    "af": 0.6,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v2",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "A",
                    "alt": "C",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 7,
                    "ad_alt": 13,
                    "af": 0.61,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
                {
                    "variant_id": "v3",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 3,
                    "ref": "A",
                    "alt": "T",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 20,
                    "ad_ref": 1,
                    "ad_alt": 19,
                    "af": 0.95,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                },
            ]
        ).sort_values(["sample_id", "contig_id", "pos0", "variant_id"], kind="mergesort"),
        variants_path,
    )

    build_consensus_contigs(
        variants_tsv=variants_path,
        reference_fna=reference_path,
        samples_tsv=samples_path,
        out_contigs_fna=out_fna,
        out_contigs_tsv=out_tsv,
        policy="majority",
        mask_ambiguous_with_n=True,
        majority_alt_min_af=0.6,
    )

    fasta_text = out_fna.read_text(encoding="utf-8")
    assert "AACTA" in fasta_text


def test_coverage_anomalies_requires_mapping_qc_baseline_row(tmp_path: Path) -> None:
    depth_path = tmp_path / "depth.tsv.gz"
    mapping_qc_path = tmp_path / "mapping_qc.tsv"
    repeat_bed_path = tmp_path / "repeat_regions.bed"
    callable_bed_path = tmp_path / "callable_regions.bed"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "sample_id": "other_sample",
                    "total_reads": 100,
                    "mapped_reads": 95,
                    "mapping_rate": 0.95,
                    "properly_paired_rate": 0.9,
                    "duplicate_rate": 0.0,
                    "mean_depth": 20.0,
                    "median_depth": 10.0,
                    "breadth_1x": 1.0,
                    "breadth_10x": 1.0,
                    "toolchain": "bwa+samtools",
                    "reference_id": "refhash",
                }
            ]
        ),
        mapping_qc_path,
    )
    with gzip.open(depth_path, "wt", encoding="utf-8") as handle:
        handle.write("sample_id\tcontig_id\tpos0\tdepth\n")
        handle.write("s1\tctg1\t0\t10\n")

    with pytest.raises(ValueError, match="Missing baseline median depth"):
        build_anomaly_masks(
            depth_by_pos_tsv_gz=depth_path,
            mapping_qc_tsv=mapping_qc_path,
            out_repeat_regions_bed=repeat_bed_path,
            out_callable_regions_bed=callable_bed_path,
            repeat_window_nt=5,
            repeat_depth_ratio=3.0,
            min_callable_depth=8,
        )


def test_build_consensus_map_emits_iupac_for_mixed_sites(tmp_path: Path) -> None:
    variants_tsv = tmp_path / "variants.tsv"
    pileup_tsv_gz = tmp_path / "pileup.tsv.gz"
    reference_fna = tmp_path / "reference.fna"
    samples_tsv = tmp_path / "samples.tsv"
    repeat_bed = tmp_path / "repeat.bed"
    callable_bed = tmp_path / "callable.bed"
    out_consensus_map = tmp_path / "consensus_map.tsv.gz"
    out_iupac_map = tmp_path / "iupac_map.tsv.gz"
    out_chain = tmp_path / "consensus.chain"

    _write_tsv(
        pd.DataFrame(
            [
                {"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
            ]
        ),
        samples_tsv,
    )
    reference_fna.write_text(">ctg1\nAACCA\n", encoding="utf-8")
    repeat_bed.write_text("", encoding="utf-8")
    callable_bed.write_text("s1\tctg1\t0\t5\n", encoding="utf-8")

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "v1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 2,
                    "ref": "C",
                    "alt": "T",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 15,
                    "ad_alt": 15,
                    "af": 0.5,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        variants_tsv,
    )

    pileup_df = pd.DataFrame(
        [
            {
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": idx,
                "ref_base": base,
                "dp": 30,
                "a": 8,
                "c": 8,
                "g": 7,
                "t": 7,
                "n": 0,
                "del": 0,
                "ins": 0,
                "ins_top_seq": None,
                "ins_top_count": None,
            }
            for idx, base in enumerate("AACCA")
        ]
    )
    with gzip.open(pileup_tsv_gz, "wt", encoding="utf-8") as handle:
        pileup_df.to_csv(handle, sep="\t", index=False)

    build_consensus_map(
        variants_tsv=variants_tsv,
        pileup_by_pos_tsv_gz=pileup_tsv_gz,
        reference_fna=reference_fna,
        samples_tsv=samples_tsv,
        repeat_regions_bed=repeat_bed,
        callable_regions_bed=callable_bed,
        out_consensus_map_tsv_gz=out_consensus_map,
        out_iupac_map_tsv_gz=out_iupac_map,
        out_consensus_chain=out_chain,
        base_policy="iupac",
        indel_policy="strict",
        fixed_af_min=0.6,
        mask_ambiguous_with_n=True,
        indel_mask_window_bp=10,
    )

    with gzip.open(out_iupac_map, "rt", encoding="utf-8") as handle:
        iupac = pd.read_csv(handle, sep="\t")
    row = iupac[(iupac["sample_id"] == "s1") & (iupac["contig_id"] == "ctg1") & (iupac["pos0"] == 2)]
    assert row.iloc[0]["call_base"] == "Y"
    assert "identity_with_indels" in out_chain.read_text(encoding="utf-8")


def test_build_consensus_map_streams_pileup_groups_across_chunk_boundaries(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from workflow.scripts.genotyping import build_consensus_map as map_module

    variants_tsv = tmp_path / "variants.tsv"
    pileup_tsv_gz = tmp_path / "pileup.tsv.gz"
    reference_fna = tmp_path / "reference.fna"
    samples_tsv = tmp_path / "samples.tsv"
    repeat_bed = tmp_path / "repeat.bed"
    callable_bed = tmp_path / "callable.bed"
    out_consensus_map = tmp_path / "consensus_map.tsv.gz"
    out_iupac_map = tmp_path / "iupac_map.tsv.gz"
    out_chain = tmp_path / "consensus.chain"

    _write_tsv(
        pd.DataFrame(
            [
                {"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
                {"sample_id": "s2", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
            ]
        ),
        samples_tsv,
    )
    reference_fna.write_text(">ctg1\nAAC\n", encoding="utf-8")
    repeat_bed.write_text("", encoding="utf-8")
    callable_bed.write_text("s1\tctg1\t0\t3\ns2\tctg1\t0\t3\n", encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            columns=[
                "variant_id",
                "sample_id",
                "contig_id",
                "pos0",
                "ref",
                "alt",
                "var_type",
                "qual",
                "dp",
                "ad_ref",
                "ad_alt",
                "af",
                "call_state",
                "filter_status",
                "in_repeat_region",
                "in_low_coverage_region",
                "notes",
            ]
        ),
        variants_tsv,
    )

    pileup_df = pd.DataFrame(
        [
            {
                "sample_id": sample_id,
                "contig_id": "ctg1",
                "pos0": pos0,
                "ref_base": ref_base,
                "dp": 30,
                "a": 10,
                "c": 10,
                "g": 10,
                "t": 0,
                "n": 0,
                "del": 0,
                "ins": 0,
                "ins_top_seq": None,
                "ins_top_count": None,
            }
            for sample_id in ["s1", "s2"]
            for pos0, ref_base in enumerate("AAC")
        ]
    )
    with gzip.open(pileup_tsv_gz, "wt", encoding="utf-8") as handle:
        pileup_df.to_csv(handle, sep="\t", index=False)

    monkeypatch.setattr(map_module, "PILEUP_CHUNKSIZE", 2)

    build_consensus_map(
        variants_tsv=variants_tsv,
        pileup_by_pos_tsv_gz=pileup_tsv_gz,
        reference_fna=reference_fna,
        samples_tsv=samples_tsv,
        repeat_regions_bed=repeat_bed,
        callable_regions_bed=callable_bed,
        out_consensus_map_tsv_gz=out_consensus_map,
        out_iupac_map_tsv_gz=out_iupac_map,
        out_consensus_chain=out_chain,
        base_policy="strict",
        indel_policy="strict",
        fixed_af_min=0.6,
        mask_ambiguous_with_n=True,
        indel_mask_window_bp=5,
    )

    with gzip.open(out_consensus_map, "rt", encoding="utf-8") as handle:
        consensus = pd.read_csv(handle, sep="\t")
    assert len(consensus) == 6
    assert consensus["sample_id"].tolist() == ["s1", "s1", "s1", "s2", "s2", "s2"]


def test_build_consensus_contigs_from_map_streams_grouped_chunks(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from workflow.scripts.genotyping import emit_consensus_contigs as emit_module

    consensus_map_tsv_gz = tmp_path / "consensus_map.tsv.gz"
    samples_tsv = tmp_path / "samples.tsv"
    out_contigs_fna = tmp_path / "contigs.fna"
    out_contigs_tsv = tmp_path / "contigs.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {"sample_id": "s1", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
                {"sample_id": "s2", "fastq_r1": "r1.fastq.gz", "fastq_r2": "r2.fastq.gz"},
            ]
        ),
        samples_tsv,
    )
    consensus_map = pd.DataFrame(
        [
            {
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 0,
                "ref_base": "A",
                "dp": 20,
                "call_base": "A",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
            {
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 1,
                "ref_base": "C",
                "dp": 20,
                "call_base": "C",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
            {
                "sample_id": "s1",
                "contig_id": "ctg1",
                "pos0": 2,
                "ref_base": "G",
                "dp": 20,
                "call_base": "G",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
            {
                "sample_id": "s2",
                "contig_id": "ctg1",
                "pos0": 0,
                "ref_base": "T",
                "dp": 20,
                "call_base": "T",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
            {
                "sample_id": "s2",
                "contig_id": "ctg1",
                "pos0": 1,
                "ref_base": "G",
                "dp": 20,
                "call_base": "G",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
            {
                "sample_id": "s2",
                "contig_id": "ctg1",
                "pos0": 2,
                "ref_base": "A",
                "dp": 20,
                "call_base": "A",
                "call_base_state": "fixed",
                "call_del": False,
                "call_del_len": None,
                "call_ins": False,
                "call_ins_seq": None,
                "call_indel_state": "none",
                "mask_reason": None,
                "notes": None,
            },
        ]
    )
    with gzip.open(consensus_map_tsv_gz, "wt", encoding="utf-8") as handle:
        consensus_map.to_csv(handle, sep="\t", index=False)

    monkeypatch.setattr(emit_module, "CONSENSUS_MAP_CHUNKSIZE", 2)

    build_consensus_contigs_from_map(
        consensus_map_tsv_gz=consensus_map_tsv_gz,
        samples_tsv=samples_tsv,
        out_contigs_fna=out_contigs_fna,
        out_contigs_tsv=out_contigs_tsv,
    )

    fasta_text = out_contigs_fna.read_text(encoding="utf-8")
    assert ">s1::ctg1" in fasta_text
    assert ">s2::ctg1" in fasta_text
    assert "ACG" in fasta_text
    assert "TGA" in fasta_text


def test_genotyping_bench_compare_variants_emits_diff_and_metrics(tmp_path: Path) -> None:
    authoritative_tsv = tmp_path / "authoritative.tsv"
    baseline_tsv = tmp_path / "baseline.tsv"
    diff_tsv = tmp_path / "variant_diff.tsv"
    metrics_tsv = tmp_path / "variant_metrics.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "a1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 2,
                    "ad_alt": 28,
                    "af": 0.93,
                    "call_state": "fixed_alt",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        authoritative_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "variant_id": "b1",
                    "sample_id": "s1",
                    "contig_id": "ctg1",
                    "pos0": 1,
                    "ref": "A",
                    "alt": "G",
                    "var_type": "snp",
                    "qual": 60.0,
                    "dp": 30,
                    "ad_ref": 10,
                    "ad_alt": 20,
                    "af": 0.67,
                    "call_state": "mixed",
                    "filter_status": "pass",
                    "in_repeat_region": False,
                    "in_low_coverage_region": False,
                    "notes": "",
                }
            ]
        ),
        baseline_tsv,
    )

    compare_variants(
        authoritative_variants_tsv=authoritative_tsv,
        baseline_variants_tsv=baseline_tsv,
        out_variant_diff_tsv=diff_tsv,
        out_variant_metrics_tsv=metrics_tsv,
    )

    diff = pd.read_csv(diff_tsv, sep="\t")
    assert "state_disagree" in set(diff["diff_tag"].astype(str).tolist())
    metrics = pd.read_csv(metrics_tsv, sep="\t")
    metric_names = set(metrics["metric_name"].astype(str).tolist())
    assert "jaccard_pass" in metric_names
