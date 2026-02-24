"""TSV contract validators for pipeline outputs."""


from typing import Iterable

import pandas as pd

from .coords import validate_interval, validate_strand_frame

REQUIRED_COLUMNS: dict[str, tuple[str, ...]] = {
    "contigs": (
        "genome_id",
        "contig_id",
        "contig_len_nt",
        "source_path",
        "contig_sha256",
    ),
    "orfs": (
        "orf_id",
        "peptide_hash",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "aa_len",
        "start_codon_triplet",
        "has_start_codon",
        "stop_codon_present",
        "source",
        "peptide_seq",
    ),
    "dataset": (
        "candidate_id",
        "peptide_seq",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_core",
        "nt_end_core",
        "nterm_extension_aa",
        "cterm_extension_aa",
        "anchor_id",
        "window_up_nt",
        "window_down_nt",
        "nt_start_window",
        "nt_end_window",
        "source_locus_id",
    ),
    "occurrences": (
        "candidate_id",
        "peptide_seq",
        "peptide_hash",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_core",
        "nt_end_core",
        "nt_start_orf",
        "nt_end_orf",
        "orf_type",
        "has_start_codon",
        "start_codon_triplet",
        "start_codon_nt_pos",
        "orf_id",
    ),
    "ranked": (
        "candidate_id",
        "candidate_rank",
        "composite_score",
    ),
    "conservation": (
        "candidate_id",
        "observed_recurrence",
        "observed_identity",
        "null_N",
        "null_mean",
        "null_std",
        "p_value",
        "z_score",
    ),
    "conservation_frameaware": (
        "candidate_id",
        "observed_recurrence",
        "observed_survival",
        "observed_identity",
        "null_N",
        "null_survival_mean",
        "null_survival_std",
        "null_identity_mean",
        "null_identity_std",
        "p_survival",
        "p_identity",
        "z_identity",
    ),
    "hmm_scores": (
        "candidate_id",
        "hmm_hit",
        "hmm_evalue",
        "hmm_bitscore",
    ),
    "rules_scores": (
        "candidate_id",
        "rule_score",
        "rule_failed_constraints",
        "rule_pass",
    ),
    "esm_scores": (
        "candidate_id",
        "esm_similarity_score",
    ),
    "probe_scores": (
        "type",
        "seq_id",
        "best_similarity",
        "top_n_mean_similarity",
    ),
    "holdout_cases": (
        "case_id",
        "peptidase_accession",
        "genome_id",
        "contig_id",
        "record_id",
        "locus_start",
        "locus_end",
        "window_start",
        "window_end",
        "truth_seqs_hash",
    ),
    "holdout_topk": (
        "case_id",
        "method",
        "peptidase_accession",
        "rank",
        "top1",
        "top5",
        "top10",
        "top50",
        "candidate_count",
        "holdout_match_count",
    ),
    "genotyping_samples": (
        "sample_id",
        "fastq_r1",
        "fastq_r2",
    ),
    "genotyping_mapping_qc": (
        "sample_id",
        "total_reads",
        "mapped_reads",
        "mapping_rate",
        "properly_paired_rate",
        "duplicate_rate",
        "mean_depth",
        "median_depth",
        "breadth_1x",
        "breadth_10x",
        "toolchain",
        "reference_id",
    ),
    "genotyping_coverage_summary": (
        "sample_id",
        "contig_id",
        "contig_len_nt",
        "mean_depth",
        "median_depth",
        "breadth_1x",
        "breadth_10x",
    ),
    "genotyping_variants": (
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
    ),
    "genotyping_outliers": (
        "sample_id",
        "outlier_type",
        "severity",
        "metric_name",
        "metric_value",
        "threshold",
        "evidence_ref",
        "followup_hint",
    ),
    "genotyping_variant_effects": (
        "variant_id",
        "sample_id",
        "contig_id",
        "pos0",
        "ref",
        "alt",
        "af",
        "call_state",
        "effect_scope",
        "effect_kind",
        "frame",
        "strand",
        "aa_pos",
        "aa_ref",
        "aa_alt",
        "orf_id",
        "gene_id",
        "notes",
    ),
}


def validate_columns(df: pd.DataFrame, table_name: str) -> None:
    required = REQUIRED_COLUMNS[table_name]
    missing = [column for column in required if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns for {table_name}: {missing}")


def _validate_coords(df: pd.DataFrame, start_col: str, end_col: str) -> None:
    for row in df[[start_col, end_col]].itertuples(index=False):
        validate_interval(int(row[0]), int(row[1]))


def _validate_strand_frame(df: pd.DataFrame) -> None:
    for row in df[["strand", "frame"]].itertuples(index=False):
        validate_strand_frame(str(row[0]), int(row[1]))


def _ensure_sorted(df: pd.DataFrame, sort_cols: Iterable[str]) -> None:
    sorted_df = df.sort_values(list(sort_cols), kind="mergesort").reset_index(drop=True)
    if not df.reset_index(drop=True).equals(sorted_df):
        raise ValueError(f"Rows are not deterministically sorted by {list(sort_cols)}")


def validate_contigs_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "contigs")
    if df["contig_id"].duplicated().any():
        raise ValueError("contig_id must be unique")
    if (df["contig_len_nt"].astype(int) <= 0).any():
        raise ValueError("contig_len_nt must be > 0")
    _ensure_sorted(df, ["contig_id"])


def validate_orfs_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "orfs")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    _ensure_sorted(df, ["contig_id", "strand", "frame", "nt_start_orf", "orf_id"])


def validate_precursor_dataset_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "dataset")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique")
    nterm_ext = pd.to_numeric(df["nterm_extension_aa"], errors="coerce")
    cterm_ext = pd.to_numeric(df["cterm_extension_aa"], errors="coerce")
    if nterm_ext.isna().any() or cterm_ext.isna().any():
        raise ValueError("nterm_extension_aa and cterm_extension_aa must be numeric")
    if (nterm_ext.astype(int) < 0).any() or (cterm_ext.astype(int) < 0).any():
        raise ValueError("nterm_extension_aa and cterm_extension_aa must be >= 0")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_core", "nt_end_core")
    _validate_coords(df, "nt_start_window", "nt_end_window")
    _ensure_sorted(df, ["candidate_id"])


def validate_occurrences_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "occurrences")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_core", "nt_end_core")
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    allowed = {"full", "fragment_leader", "fragment_tail", "internal_peptide"}
    invalid = sorted(set(df["orf_type"]) - allowed)
    if invalid:
        raise ValueError(f"Unsupported orf_type values: {invalid}")
    _ensure_sorted(df, ["candidate_id", "contig_id", "nt_start_core", "orf_id"])


def validate_ranked_candidates_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "ranked")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in ranked output")
    ranks = df["candidate_rank"].astype(int).tolist()
    expected = list(range(1, len(df) + 1))
    if ranks != expected:
        raise ValueError("candidate_rank must be contiguous 1..N in ranked output")
    _ensure_sorted(df, ["candidate_rank", "candidate_id"])


def validate_conservation_metrics_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "conservation")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in conservation metrics")
    if (df["null_N"].astype(int) < 1).any():
        raise ValueError("null_N must be >= 1 for all conservation rows")
    p_values = pd.to_numeric(df["p_value"], errors="coerce")
    if p_values.isna().any():
        raise ValueError("p_value must be numeric for all conservation rows")
    if ((p_values < 0.0) | (p_values > 1.0)).any():
        raise ValueError("p_value must be within [0, 1]")
    _ensure_sorted(df, ["candidate_id"])


def validate_conservation_frameaware_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "conservation_frameaware")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in conservation frameaware metrics")
    if (df["null_N"].astype(int) < 1).any():
        raise ValueError("null_N must be >= 1 for all frameaware conservation rows")
    for p_col in ["p_survival", "p_identity"]:
        p_values = pd.to_numeric(df[p_col], errors="coerce")
        if p_values.isna().any():
            raise ValueError(f"{p_col} must be numeric for all frameaware conservation rows")
        if ((p_values < 0.0) | (p_values > 1.0)).any():
            raise ValueError(f"{p_col} must be within [0, 1]")
    _ensure_sorted(df, ["candidate_id"])


def validate_hmm_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "hmm_scores")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in hmm_scores")
    _ensure_sorted(df, ["candidate_id"])


def validate_rules_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "rules_scores")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in rules_scores")
    _ensure_sorted(df, ["candidate_id"])


def validate_esm_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "esm_scores")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in esm_scores")
    _ensure_sorted(df, ["candidate_id"])


def validate_probe_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "probe_scores")
    allowed = {"positive", "decoy"}
    invalid = sorted(set(df["type"].astype(str)) - allowed)
    if invalid:
        raise ValueError(f"Unsupported probe score types: {invalid}")
    if df[["type", "seq_id"]].duplicated().any():
        raise ValueError("type+seq_id must be unique in probe scores")
    for col in ["best_similarity", "top_n_mean_similarity"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any():
            raise ValueError(f"{col} must be numeric in probe scores")
    _ensure_sorted(df, ["type", "seq_id"])


def validate_holdout_cases_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "holdout_cases")
    if df["case_id"].duplicated().any():
        raise ValueError("case_id must be unique in holdout cases")
    for col in ["case_id", "peptidase_accession", "genome_id", "contig_id", "record_id", "truth_seqs_hash"]:
        values = df[col].astype(str).str.strip()
        if (values == "").any():
            raise ValueError(f"{col} must be non-empty in holdout cases")
    _validate_coords(df, "locus_start", "locus_end")
    _validate_coords(df, "window_start", "window_end")
    if (df["window_start"].astype(int) > df["locus_start"].astype(int)).any():
        raise ValueError("window_start must be <= locus_start in holdout cases")
    if (df["window_end"].astype(int) < df["locus_end"].astype(int)).any():
        raise ValueError("window_end must be >= locus_end in holdout cases")
    _ensure_sorted(df, ["case_id"])


def validate_holdout_topk_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "holdout_topk")
    if df[["case_id", "method"]].duplicated().any():
        raise ValueError("case_id+method must be unique in holdout topk")
    for col in ["case_id", "method", "peptidase_accession"]:
        values = df[col].astype(str).str.strip()
        if (values == "").any():
            raise ValueError(f"{col} must be non-empty in holdout topk")
    rank_values = pd.to_numeric(df["rank"], errors="coerce")
    if rank_values.notna().any() and (rank_values.dropna() < 1).any():
        raise ValueError("rank must be >= 1 when present in holdout topk")
    for col in ["top1", "top5", "top10", "top50"]:
        vals = pd.to_numeric(df[col], errors="coerce")
        if vals.isna().any():
            raise ValueError(f"{col} must be numeric in holdout topk")
        invalid = set(vals.astype(int).tolist()) - {0, 1}
        if invalid:
            raise ValueError(f"{col} must contain only 0/1 in holdout topk")
    for col in ["candidate_count", "holdout_match_count"]:
        vals = pd.to_numeric(df[col], errors="coerce")
        if vals.isna().any() or (vals.astype(int) < 0).any():
            raise ValueError(f"{col} must be >= 0 in holdout topk")
    _ensure_sorted(df, ["case_id", "method"])


def validate_genotyping_samples_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_samples")
    if df["sample_id"].duplicated().any():
        raise ValueError("sample_id must be unique in genotyping samples")
    for col in ["sample_id", "fastq_r1", "fastq_r2"]:
        values = df[col].astype(str).str.strip()
        if (values == "").any():
            raise ValueError(f"{col} must be non-empty in genotyping samples")
    _ensure_sorted(df, ["sample_id"])


def validate_genotyping_mapping_qc_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_mapping_qc")
    if df["sample_id"].duplicated().any():
        raise ValueError("sample_id must be unique in genotyping mapping_qc")
    if (df["sample_id"].astype(str).str.strip() == "").any():
        raise ValueError("sample_id must be non-empty in genotyping mapping_qc")
    for col in ["total_reads", "mapped_reads"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or (values.astype(int) < 0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping mapping_qc")
    for col in ["mapping_rate", "properly_paired_rate", "breadth_1x", "breadth_10x"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or ((values < 0.0) | (values > 1.0)).any():
            raise ValueError(f"{col} must be numeric in [0,1] in genotyping mapping_qc")
    for col in ["mean_depth", "median_depth"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or (values < 0.0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping mapping_qc")
    _ensure_sorted(df, ["sample_id"])


def validate_genotyping_coverage_summary_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_coverage_summary")
    if df[["sample_id", "contig_id"]].duplicated().any():
        raise ValueError("sample_id+contig_id must be unique in genotyping coverage summary")
    contig_len = pd.to_numeric(df["contig_len_nt"], errors="coerce")
    if contig_len.isna().any():
        raise ValueError("contig_len_nt must be numeric in genotyping coverage summary")
    if (contig_len.astype(int) <= 0).any():
        raise ValueError("contig_len_nt must be > 0 in genotyping coverage summary")
    for col in ["mean_depth", "median_depth"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or (values < 0.0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping coverage summary")
    for col in ["breadth_1x", "breadth_10x"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or ((values < 0.0) | (values > 1.0)).any():
            raise ValueError(f"{col} must be numeric in [0,1] in genotyping coverage summary")
    _ensure_sorted(df, ["sample_id", "contig_id"])


def validate_genotyping_variants_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_variants")
    if df["variant_id"].duplicated().any():
        raise ValueError("variant_id must be unique in genotyping variants")
    pos0 = pd.to_numeric(df["pos0"], errors="coerce")
    if pos0.isna().any():
        raise ValueError("pos0 must be numeric in genotyping variants")
    if (pos0.astype(int) < 0).any():
        raise ValueError("pos0 must be >= 0 in genotyping variants")
    allowed_var = {"snp", "ins", "del", "mnp", "complex"}
    invalid_var = sorted(set(df["var_type"].astype(str)) - allowed_var)
    if invalid_var:
        raise ValueError(f"Unsupported genotyping var_type values: {invalid_var}")
    allowed_call = {"fixed_alt", "mixed", "ambiguous"}
    invalid_call = sorted(set(df["call_state"].astype(str)) - allowed_call)
    if invalid_call:
        raise ValueError(f"Unsupported genotyping call_state values: {invalid_call}")
    allowed_filter = {"pass", "filtered"}
    invalid_filter = sorted(set(df["filter_status"].astype(str)) - allowed_filter)
    if invalid_filter:
        raise ValueError(f"Unsupported genotyping filter_status values: {invalid_filter}")
    for col in ["ref", "alt", "sample_id", "contig_id", "variant_id"]:
        if (df[col].astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in genotyping variants")
    af = pd.to_numeric(df["af"], errors="coerce")
    if af.notna().any() and ((af.dropna() < 0.0) | (af.dropna() > 1.0)).any():
        raise ValueError("af must be in [0,1] when present in genotyping variants")
    for col in ["in_repeat_region", "in_low_coverage_region"]:
        as_text = df[col].astype(str).str.lower().str.strip()
        invalid = sorted(set(as_text) - {"true", "false"})
        if invalid:
            raise ValueError(f"{col} must contain boolean values in genotyping variants")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0", "variant_id"])


def validate_genotyping_outliers_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_outliers")
    if df[["sample_id", "outlier_type", "metric_name"]].duplicated().any():
        raise ValueError("sample_id+outlier_type+metric_name must be unique in genotyping outliers")
    allowed_type = {
        "low_mapping_rate",
        "high_unmapped_rate",
        "large_coverage_gaps",
        "repeat_heavy",
        "mixed_population_signal",
        "contamination_suspected",
    }
    invalid_type = sorted(set(df["outlier_type"].astype(str)) - allowed_type)
    if invalid_type:
        raise ValueError(f"Unsupported genotyping outlier_type values: {invalid_type}")
    allowed_severity = {"info", "warn", "critical"}
    invalid_severity = sorted(set(df["severity"].astype(str)) - allowed_severity)
    if invalid_severity:
        raise ValueError(f"Unsupported genotyping severity values: {invalid_severity}")
    metric = pd.to_numeric(df["metric_value"], errors="coerce")
    threshold = pd.to_numeric(df["threshold"], errors="coerce")
    if metric.isna().any() or threshold.isna().any():
        raise ValueError("metric_value and threshold must be numeric in genotyping outliers")
    _ensure_sorted(df, ["sample_id", "outlier_type", "metric_name"])


def validate_genotyping_variant_effects_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_variant_effects")
    if df["variant_id"].duplicated().any():
        raise ValueError("variant_id must be unique in genotyping variant effects")
    pos0 = pd.to_numeric(df["pos0"], errors="coerce")
    if pos0.isna().any() or (pos0.astype(int) < 0).any():
        raise ValueError("pos0 must be numeric and >= 0 in genotyping variant effects")
    allowed_scope = {"cds", "six_frame", "both"}
    invalid_scope = sorted(set(df["effect_scope"].astype(str)) - allowed_scope)
    if invalid_scope:
        raise ValueError(f"Unsupported genotyping effect_scope values: {invalid_scope}")
    allowed_kind = {
        "synonymous",
        "missense",
        "stop_gained",
        "stop_lost",
        "start_lost",
        "frameshift",
        "inframe_indel",
        "noncoding_or_no_orf_context",
        "uncertain",
    }
    invalid_kind = sorted(set(df["effect_kind"].astype(str)) - allowed_kind)
    if invalid_kind:
        raise ValueError(f"Unsupported genotyping effect_kind values: {invalid_kind}")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0", "variant_id"])
