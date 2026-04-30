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
    "genome_ingest_status": (
        "genome_id",
        "source_path",
        "status",
        "contigs_n",
        "cds_n",
        "skipped_cds_n",
        "error_message",
    ),
    "cds_features": (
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
    ),
    "cds_catalog": (
        "genome_id",
        "contig_id",
        "cds_id",
        "start0",
        "end0",
        "strand",
        "frame",
        "translation_table",
        "start_codon",
        "stop_codon",
        "is_partial_5p",
        "is_partial_3p",
        "has_internal_stop",
        "cds_len_nt",
        "cds_sha256",
        "aa_len",
        "aa_sha256",
        "structure_source",
        "structure_rank",
        "annotation_source",
        "annotation_rank",
        "parent_cds_id",
        "gene_id",
        "gene_symbol",
        "product",
        "family_id",
        "notes",
    ),
    "cds_reference_proteome": (
        "genome_id",
        "contig_id",
        "cds_id",
        "gene_id",
        "gene_symbol",
        "product",
        "aa_len",
        "aa_sha256",
        "aa_sequence",
        "structure_source",
        "annotation_source",
        "notes",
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
        "nt_start_window",
        "nt_end_window",
        "source_locus_id",
    ),
    "mapping_queries": (
        "query_id",
        "peptide_seq",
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
        "orf_id",
        "peptide_hash",
        "genome_id",
        "contig_id",
        "observed_recurrence",
        "observed_identity",
        "null_N",
        "null_mean",
        "null_std",
        "p_value",
        "z_score",
    ),
    "conservation_frameaware": (
        "orf_id",
        "peptide_hash",
        "genome_id",
        "contig_id",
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
    "esm_scores": (
        "candidate_id",
        "esm_similarity_score",
    ),
    "hmm_orf_scores": (
        "orf_id",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "peptide_seq",
        "hmm_hit",
        "hmm_evalue",
        "hmm_bitscore",
    ),
    "esm_orf_scores": (
        "orf_id",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "peptide_seq",
        "esm_similarity_score",
        "esm_best_match_id",
        "esm_top_n_mean_similarity",
    ),
    "blast_orf_scores": (
        "orf_id",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "peptide_seq",
        "blast_bitscore",
        "blast_evalue",
        "blast_best_match_id",
        "blast_top_n_mean_similarity",
    ),
    "rules_orf_scores": (
        "orf_id",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "peptide_seq",
        "rule_score",
        "predicted_core_seq",
        "predicted_leader_seq",
        "predicted_core_len",
        "predicted_leader_len",
        "predicted_cleavage_position",
        "predicted_orientation",
        "rule_confidence",
        "rule_reasons",
    ),
    "retrieved_orfs": (
        "orf_id",
        "genome_id",
        "contig_id",
        "strand",
        "frame",
        "nt_start_orf",
        "nt_end_orf",
        "peptide_seq",
        "orf_retrieval_rank_within_genome",
        "retrieval_score",
    ),
    "retrieved_orf_regions": (
        "region_cluster_id",
        "genome_id",
        "contig_id",
        "nt_start_region",
        "nt_end_region",
        "representative_orf_id",
        "representative_retrieval_score",
        "cluster_size",
    ),
    "orf_recurrence_blast_queries": (
        "peptide_hash",
        "peptide_seq",
        "aa_len",
        "genome_count",
        "occurrence_count",
        "recurrence_score",
        "blast_query_selected",
        "blast_representative_peptide_hash",
        "blast_representative_peptide_seq",
    ),
    "orf_recurrence_blast_hits": (
        "query_peptide_hash",
        "query_peptide_seq",
        "query_aa_len",
        "hit_rank",
        "subject_id",
        "subject_accession",
        "subject_description",
        "evalue",
        "bitscore",
        "identities",
        "positives",
        "gaps",
        "align_len",
        "query_start",
        "query_end",
        "subject_start",
        "subject_end",
    ),
    "esm_retrieval_hits": (
        "candidate_id",
        "candidate_genome_id",
        "hit_rank",
        "hit_orf_id",
        "hit_genome_id",
        "hit_similarity_score",
        "hit_peptide_seq",
    ),
    "probe_scores": (
        "type",
        "seq_id",
        "best_similarity",
        "top_n_mean_similarity",
    ),
    "holdout_cases": (
        "case_id",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
        "truth_peptide_hash",
    ),
    "holdout_topk": (
        "case_id",
        "method",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
        "rank",
        "top1",
        "top5",
        "top10",
        "top50",
        "candidate_count",
        "holdout_match_count",
    ),
    "holdout_top_hits": (
        "case_id",
        "method",
        "genome_id",
        "hit_rank",
        "candidate_orf_id",
        "candidate_peptide_seq",
        "candidate_score",
        "candidate_top_n_mean_similarity",
        "is_holdout",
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
    "genotyping_pileup_by_pos": (
        "sample_id",
        "contig_id",
        "pos0",
        "ref_base",
        "dp",
        "a",
        "c",
        "g",
        "t",
        "n",
        "del",
        "ins",
        "ins_top_seq",
        "ins_top_count",
    ),
    "genotyping_pileup_summary": (
        "sample_id",
        "positions_n",
        "mean_dp",
        "ins_events_n",
        "del_events_n",
    ),
    "genotyping_consensus_map": (
        "sample_id",
        "contig_id",
        "pos0",
        "ref_base",
        "dp",
        "call_base",
        "call_base_state",
        "call_del",
        "call_del_len",
        "call_ins",
        "call_ins_seq",
        "call_indel_state",
        "mask_reason",
        "notes",
    ),
    "genotyping_iupac_map": (
        "sample_id",
        "contig_id",
        "pos0",
        "call_base",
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
    "genotyping_bench_variant_diff": (
        "sample_id",
        "contig_id",
        "pos0",
        "ref",
        "alt",
        "diff_tag",
        "authoritative_call_state",
        "baseline_call_state",
        "authoritative_filter_status",
        "baseline_filter_status",
        "authoritative_af",
        "baseline_af",
        "af_delta",
    ),
    "genotyping_bench_variant_metrics": (
        "metric_name",
        "metric_value",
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


def validate_cds_features_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "cds_features")
    if df["cds_id"].duplicated().any():
        raise ValueError("cds_id must be unique")
    for col in ["cds_id", "genome_id", "contig_id", "record_id", "source_path"]:
        if (df[col].astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in cds_features")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_cds", "nt_end_cds")
    for col in ["start_codon_triplet", "stop_codon_triplet"]:
        values = df[col].astype(str).str.upper()
        if values.str.len().ne(3).any():
            raise ValueError(f"{col} must contain 3-nt codon triplets in cds_features")
        if (~values.str.fullmatch(r"[ACGTRYSWKMBDHVN]{3}")).any():
            raise ValueError(
                f"{col} must contain valid IUPAC DNA codons in cds_features"
            )
    _ensure_sorted(df, ["contig_id", "strand", "nt_start_cds", "cds_id"])


def validate_cds_catalog_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "cds_catalog")
    if df["cds_id"].duplicated().any():
        raise ValueError("cds_id must be unique in cds_catalog")
    for col in [
        "genome_id",
        "contig_id",
        "cds_id",
        "structure_source",
        "annotation_source",
    ]:
        if (df[col].astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in cds_catalog")
    _validate_coords(df, "start0", "end0")
    for row in df[["strand", "frame"]].itertuples(index=False):
        validate_strand_frame(str(row[0]), int(row[1]))
    for col in ["start_codon", "stop_codon"]:
        values = df[col].astype(str).str.upper()
        if values.str.len().ne(3).any():
            raise ValueError(f"{col} must contain 3-nt codon triplets in cds_catalog")
        if (~values.str.fullmatch(r"[ACGTRYSWKMBDHVN]{3}")).any():
            raise ValueError(
                f"{col} must contain valid IUPAC DNA codons in cds_catalog"
            )
    for col in ["cds_len_nt", "aa_len", "structure_rank", "annotation_rank", "translation_table"]:
        numeric = pd.to_numeric(df[col], errors="coerce")
        if numeric.isna().any():
            raise ValueError(f"{col} must be numeric in cds_catalog")
        if (numeric.astype(int) < 0).any():
            raise ValueError(f"{col} must be >= 0 in cds_catalog")
    for col in ["is_partial_5p", "is_partial_3p", "has_internal_stop"]:
        if df[col].isna().any():
            raise ValueError(f"{col} must be non-null in cds_catalog")
    for col in ["cds_sha256", "aa_sha256"]:
        values = df[col].astype(str)
        if (~values.str.fullmatch(r"[0-9a-f]{64}")).any():
            raise ValueError(f"{col} must contain 64-char sha256 hex strings in cds_catalog")
    _ensure_sorted(df, ["contig_id", "strand", "start0", "cds_id"])


def validate_cds_reference_proteome_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "cds_reference_proteome")
    if df["cds_id"].duplicated().any():
        raise ValueError("cds_id must be unique in cds_reference_proteome")
    for col in ["genome_id", "contig_id", "cds_id", "aa_sha256", "aa_sequence"]:
        if (df[col].astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in cds_reference_proteome")
    numeric = pd.to_numeric(df["aa_len"], errors="coerce")
    if numeric.isna().any() or (numeric.astype(int) < 0).any():
        raise ValueError("aa_len must be numeric >= 0 in cds_reference_proteome")
    if (~df["aa_sha256"].astype(str).str.fullmatch(r"[0-9a-f]{64}")).any():
        raise ValueError("aa_sha256 must contain 64-char sha256 hex strings in cds_reference_proteome")
    _ensure_sorted(df, ["cds_id"])


def validate_genome_ingest_status_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genome_ingest_status")
    if df["genome_id"].duplicated().any():
        raise ValueError("genome_id must be unique in genome ingest status table")
    statuses = set(df["status"].astype(str).tolist())
    if not statuses.issubset({"ok", "failed"}):
        raise ValueError("genome ingest status must be one of: ok, failed")
    for col in ["contigs_n", "cds_n", "skipped_cds_n"]:
        if (pd.to_numeric(df[col], errors="coerce").isna()).any():
            raise ValueError(f"{col} must be numeric in genome ingest status table")
        if (df[col].astype(int) < 0).any():
            raise ValueError(f"{col} must be >= 0 in genome ingest status table")
    ok_rows = df[df["status"].astype(str) == "ok"]
    if not ok_rows.empty and (ok_rows["contigs_n"].astype(int) <= 0).any():
        raise ValueError("genome ingest ok rows must have contigs_n > 0")
    failed_rows = df[df["status"].astype(str) == "failed"]
    if not failed_rows.empty and (
        failed_rows["error_message"].astype(str).str.strip() == ""
    ).any():
        raise ValueError("genome ingest failed rows must include error_message")
    _ensure_sorted(df, ["genome_id"])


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
    for col in [
        "candidate_id",
        "peptide_seq",
        "genome_id",
        "contig_id",
        "anchor_id",
        "source_locus_id",
    ]:
        values = df[col]
        if values.isna().any() or (values.astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in precursor dataset")
    nterm_ext = pd.to_numeric(df["nterm_extension_aa"], errors="coerce")
    cterm_ext = pd.to_numeric(df["cterm_extension_aa"], errors="coerce")
    if nterm_ext.isna().any() or cterm_ext.isna().any():
        raise ValueError("nterm_extension_aa and cterm_extension_aa must be numeric")
    if (nterm_ext.astype(int) < 0).any() or (cterm_ext.astype(int) < 0).any():
        raise ValueError("nterm_extension_aa and cterm_extension_aa must be >= 0")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_core", "nt_end_core")
    _validate_coords(df, "nt_start_window", "nt_end_window")
    core_start = pd.to_numeric(df["nt_start_core"], errors="coerce").astype(int)
    core_end = pd.to_numeric(df["nt_end_core"], errors="coerce").astype(int)
    nterm_ext = pd.to_numeric(df["nterm_extension_aa"], errors="coerce").astype(int)
    cterm_ext = pd.to_numeric(df["cterm_extension_aa"], errors="coerce").astype(int)
    strand = df["strand"].astype(str)
    candidate_start = core_start.copy()
    candidate_end = core_end.copy()
    plus_mask = strand == "+"
    minus_mask = strand == "-"
    candidate_start.loc[plus_mask] = core_start.loc[plus_mask] - (
        nterm_ext.loc[plus_mask] * 3
    )
    candidate_end.loc[plus_mask] = core_end.loc[plus_mask] + (
        cterm_ext.loc[plus_mask] * 3
    )
    candidate_start.loc[minus_mask] = core_start.loc[minus_mask] - (
        cterm_ext.loc[minus_mask] * 3
    )
    candidate_end.loc[minus_mask] = core_end.loc[minus_mask] + (
        nterm_ext.loc[minus_mask] * 3
    )
    if (candidate_end <= candidate_start).any():
        raise ValueError("Derived candidate interval must satisfy end > start")
    window_start = pd.to_numeric(df["nt_start_window"], errors="coerce").astype(int)
    window_end = pd.to_numeric(df["nt_end_window"], errors="coerce").astype(int)
    if (window_start != candidate_start).any() or (window_end != candidate_end).any():
        raise ValueError(
            "Dataset nt_start_window/nt_end_window must equal the full ORF candidate interval"
        )
    _ensure_sorted(df, ["candidate_id"])


def validate_mapping_queries_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "mapping_queries")
    if df["query_id"].duplicated().any():
        raise ValueError("query_id must be unique in mapping query input")
    for col in ["query_id", "peptide_seq"]:
        values = df[col]
        if values.isna().any() or (values.astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in mapping query input")
    _ensure_sorted(df, ["query_id"])


def validate_occurrences_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "occurrences")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_core", "nt_end_core")
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    allowed = {"full", "internal_peptide"}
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
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in conservation metrics")
    if (df["null_N"].astype(int) < 1).any():
        raise ValueError("null_N must be >= 1 for all conservation rows")
    p_values = pd.to_numeric(df["p_value"], errors="coerce")
    if p_values.isna().any():
        raise ValueError("p_value must be numeric for all conservation rows")
    if ((p_values < 0.0) | (p_values > 1.0)).any():
        raise ValueError("p_value must be within [0, 1]")
    _ensure_sorted(df, ["genome_id", "orf_id"])


def validate_conservation_frameaware_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "conservation_frameaware")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in conservation frameaware metrics")
    if (df["null_N"].astype(int) < 1).any():
        raise ValueError("null_N must be >= 1 for all frameaware conservation rows")
    for p_col in ["p_survival", "p_identity"]:
        p_values = pd.to_numeric(df[p_col], errors="coerce")
        if p_values.isna().any():
            raise ValueError(f"{p_col} must be numeric for all frameaware conservation rows")
        if ((p_values < 0.0) | (p_values > 1.0)).any():
            raise ValueError(f"{p_col} must be within [0, 1]")
    _ensure_sorted(df, ["genome_id", "orf_id"])


def validate_hmm_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "hmm_scores")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in hmm_scores")
    _ensure_sorted(df, ["candidate_id"])


def validate_esm_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "esm_scores")
    if df["candidate_id"].duplicated().any():
        raise ValueError("candidate_id must be unique in esm_scores")
    _ensure_sorted(df, ["candidate_id"])


def validate_hmm_orf_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "hmm_orf_scores")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in hmm_orf_scores")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    _ensure_sorted(df, ["genome_id", "contig_id", "nt_start_orf", "orf_id"])


def validate_esm_orf_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "esm_orf_scores")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in esm_orf_scores")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    _ensure_sorted(df, ["genome_id", "contig_id", "nt_start_orf", "orf_id"])


def validate_blast_orf_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "blast_orf_scores")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in blast_orf_scores")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    for column in ["blast_bitscore", "blast_evalue", "blast_top_n_mean_similarity"]:
        raw = df[column].astype(str).str.strip()
        non_empty = df[column].notna() & (raw != "")
        values = pd.to_numeric(df.loc[non_empty, column], errors="coerce")
        if values.isna().any():
            raise ValueError(f"{column} must be numeric when present in blast_orf_scores")
    _ensure_sorted(df, ["genome_id", "contig_id", "nt_start_orf", "orf_id"])


def validate_rules_orf_scores_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "rules_orf_scores")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in rules_orf_scores")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    allowed_orientation = {"leader_core", "core_leader"}
    invalid_orientation = sorted(
        set(df["predicted_orientation"].astype(str).tolist()) - allowed_orientation
    )
    if invalid_orientation:
        raise ValueError(
            "predicted_orientation must be one of "
            f"{sorted(allowed_orientation)}, got {invalid_orientation}"
        )
    allowed_confidence = {"low", "medium", "high"}
    invalid_confidence = sorted(
        set(df["rule_confidence"].astype(str).tolist()) - allowed_confidence
    )
    if invalid_confidence:
        raise ValueError(
            "rule_confidence must be one of "
            f"{sorted(allowed_confidence)}, got {invalid_confidence}"
        )
    cleavage = pd.to_numeric(df["predicted_cleavage_position"], errors="coerce")
    if cleavage.isna().any():
        raise ValueError("predicted_cleavage_position must be numeric in rules_orf_scores")
    if (cleavage.astype(int) < 0).any():
        raise ValueError("predicted_cleavage_position must be >= 0 in rules_orf_scores")
    for length_col in ["predicted_core_len", "predicted_leader_len"]:
        lengths = pd.to_numeric(df[length_col], errors="coerce")
        if lengths.isna().any():
            raise ValueError(f"{length_col} must be numeric in rules_orf_scores")
        if (lengths.astype(int) < 0).any():
            raise ValueError(f"{length_col} must be >= 0 in rules_orf_scores")
    _ensure_sorted(df, ["genome_id", "contig_id", "nt_start_orf", "orf_id"])


def validate_retrieved_orfs_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "retrieved_orfs")
    if df["orf_id"].duplicated().any():
        raise ValueError("orf_id must be unique in retrieved_orfs")
    _validate_strand_frame(df)
    _validate_coords(df, "nt_start_orf", "nt_end_orf")
    for genome_id, subset in df.groupby(df["genome_id"].astype(str), sort=False):
        ranks = subset["orf_retrieval_rank_within_genome"].astype(int).tolist()
        expected = list(range(1, len(subset) + 1))
        if ranks != expected:
            raise ValueError(
                "orf_retrieval_rank_within_genome must be contiguous 1..N within "
                f"genome_id={genome_id}"
            )
    _ensure_sorted(df, ["genome_id", "orf_retrieval_rank_within_genome", "orf_id"])


def validate_retrieved_orf_regions_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "retrieved_orf_regions")
    if df["region_cluster_id"].duplicated().any():
        raise ValueError("region_cluster_id must be unique in retrieved_orf_regions")
    _validate_coords(df, "nt_start_region", "nt_end_region")
    cluster_sizes = pd.to_numeric(df["cluster_size"], errors="coerce")
    if cluster_sizes.isna().any() or (cluster_sizes.astype(int) < 1).any():
        raise ValueError("cluster_size must be integer >= 1 in retrieved_orf_regions")
    _ensure_sorted(df, ["genome_id", "contig_id", "nt_start_region", "region_cluster_id"])


def validate_orf_recurrence_blast_queries_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "orf_recurrence_blast_queries")
    if df["peptide_hash"].duplicated().any():
        raise ValueError("peptide_hash must be unique in orf_recurrence_blast_queries")
    for column in [
        "peptide_hash",
        "peptide_seq",
        "blast_representative_peptide_hash",
        "blast_representative_peptide_seq",
    ]:
        if (df[column].astype(str).str.strip() == "").any():
            raise ValueError(f"{column} must be non-empty in orf_recurrence_blast_queries")
    for column in ["aa_len", "genome_count", "occurrence_count"]:
        values = pd.to_numeric(df[column], errors="coerce")
        if values.isna().any() or (values.astype(int) < 1).any():
            raise ValueError(f"{column} must be integer >= 1 in orf_recurrence_blast_queries")
    scores = pd.to_numeric(df["recurrence_score"], errors="coerce")
    if scores.isna().any():
        raise ValueError("recurrence_score must be numeric in orf_recurrence_blast_queries")
    selected = df["blast_query_selected"].astype(str)
    if not selected.isin({"True", "False"}).all():
        raise ValueError("blast_query_selected must be boolean in orf_recurrence_blast_queries")
    _ensure_sorted(df, ["peptide_hash"])


def validate_orf_recurrence_blast_hits_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "orf_recurrence_blast_hits")
    if df[["query_peptide_hash", "hit_rank"]].duplicated().any():
        raise ValueError("query_peptide_hash+hit_rank must be unique in orf_recurrence_blast_hits")
    for column in [
        "query_peptide_hash",
        "query_peptide_seq",
        "subject_id",
        "subject_accession",
        "subject_description",
    ]:
        if (df[column].astype(str).str.strip() == "").any():
            raise ValueError(f"{column} must be non-empty in orf_recurrence_blast_hits")
    for column in [
        "query_aa_len",
        "hit_rank",
        "identities",
        "positives",
        "gaps",
        "align_len",
        "query_start",
        "query_end",
        "subject_start",
        "subject_end",
    ]:
        values = pd.to_numeric(df[column], errors="coerce")
        if values.isna().any():
            raise ValueError(f"{column} must be numeric in orf_recurrence_blast_hits")
    for column in ["evalue", "bitscore"]:
        values = pd.to_numeric(df[column], errors="coerce")
        if values.isna().any():
            raise ValueError(f"{column} must be numeric in orf_recurrence_blast_hits")
    _ensure_sorted(df, ["query_peptide_hash", "hit_rank", "subject_accession"])


def validate_esm_retrieval_hits_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "esm_retrieval_hits")
    if df[["candidate_id", "hit_rank"]].duplicated().any():
        raise ValueError("candidate_id+hit_rank must be unique in esm_retrieval_hits")
    for col in [
        "candidate_id",
        "candidate_genome_id",
        "hit_orf_id",
        "hit_genome_id",
        "hit_peptide_seq",
    ]:
        if (df[col].astype(str).str.strip() == "").any():
            raise ValueError(f"{col} must be non-empty in esm_retrieval_hits")
    ranks = pd.to_numeric(df["hit_rank"], errors="coerce")
    if ranks.isna().any() or (ranks.astype(int) < 1).any():
        raise ValueError("hit_rank must be integer >= 1 in esm_retrieval_hits")
    scores = pd.to_numeric(df["hit_similarity_score"], errors="coerce")
    if scores.isna().any():
        raise ValueError("hit_similarity_score must be numeric in esm_retrieval_hits")
    _ensure_sorted(df, ["candidate_id", "hit_rank", "hit_orf_id"])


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
    if df[["case_id", "truth_ref_id"]].duplicated().any():
        raise ValueError("case_id+truth_ref_id must be unique in holdout cases")
    for col in [
        "case_id",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
        "truth_peptide_hash",
    ]:
        values = df[col].astype(str).str.strip()
        if (values == "").any():
            raise ValueError(f"{col} must be non-empty in holdout cases")
    for case_id, subset in df.groupby(df["case_id"].astype(str), sort=False):
        genome_ids = sorted(subset["genome_id"].astype(str).unique().tolist())
        if len(genome_ids) != 1:
            raise ValueError(
                f"Each holdout case_id must map to exactly one genome_id; got {genome_ids} for case_id={case_id}"
            )
    _ensure_sorted(df, ["case_id", "peptidase_accession", "truth_ref_id"])


def validate_holdout_topk_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "holdout_topk")
    if df[["case_id", "method", "truth_ref_id"]].duplicated().any():
        raise ValueError("case_id+method+truth_ref_id must be unique in holdout topk")
    for col in [
        "case_id",
        "method",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
    ]:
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
    _ensure_sorted(df, ["case_id", "method", "truth_ref_id"])


def validate_holdout_top_hits_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "holdout_top_hits")
    if df[["case_id", "method", "hit_rank"]].duplicated().any():
        raise ValueError("case_id+method+hit_rank must be unique in holdout top hits")
    for col in [
        "case_id",
        "method",
        "genome_id",
        "candidate_orf_id",
        "candidate_peptide_seq",
    ]:
        values = df[col].astype(str).str.strip()
        if (values == "").any():
            raise ValueError(f"{col} must be non-empty in holdout top hits")
    ranks = pd.to_numeric(df["hit_rank"], errors="coerce")
    if ranks.isna().any() or (ranks.astype(int) < 1).any():
        raise ValueError("hit_rank must be integer >= 1 in holdout top hits")
    scores = pd.to_numeric(df["candidate_score"], errors="coerce")
    if scores.isna().any():
        raise ValueError("candidate_score must be numeric in holdout top hits")
    top_n_scores = pd.to_numeric(df["candidate_top_n_mean_similarity"], errors="coerce")
    if top_n_scores.isna().any():
        raise ValueError(
            "candidate_top_n_mean_similarity must be numeric in holdout top hits"
        )
    flags = pd.to_numeric(df["is_holdout"], errors="coerce")
    if flags.isna().any():
        raise ValueError("is_holdout must be numeric in holdout top hits")
    invalid_flags = set(flags.astype(int).tolist()) - {0, 1}
    if invalid_flags:
        raise ValueError("is_holdout must contain only 0/1 in holdout top hits")
    _ensure_sorted(df, ["case_id", "method", "hit_rank", "candidate_orf_id"])


def validate_genotyping_samples_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_samples")
    if df["sample_id"].duplicated().any():
        raise ValueError("sample_id must be unique in genotyping samples")
    for col in ["sample_id", "fastq_r1", "fastq_r2"]:
        raw = df[col]
        values = raw.astype(str).str.strip()
        if raw.isna().any() or (values == "").any():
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


def validate_genotyping_pileup_by_pos_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_pileup_by_pos")
    if df[["sample_id", "contig_id", "pos0"]].duplicated().any():
        raise ValueError("sample_id+contig_id+pos0 must be unique in genotyping pileup")
    pos0 = pd.to_numeric(df["pos0"], errors="coerce")
    if pos0.isna().any() or (pos0.astype(int) < 0).any():
        raise ValueError("pos0 must be numeric and >= 0 in genotyping pileup")
    ref = df["ref_base"].astype(str).str.upper()
    if (~ref.str.fullmatch(r"[ACGTN]")).any():
        raise ValueError("ref_base must be one of A/C/G/T/N in genotyping pileup")
    for col in ["dp", "a", "c", "g", "t", "n", "del", "ins"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or (values.astype(int) < 0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping pileup")
    top_seq = df["ins_top_seq"]
    top_count = pd.to_numeric(df["ins_top_count"], errors="coerce")
    if ((top_seq.notna()) != (top_count.notna())).any():
        raise ValueError("ins_top_seq and ins_top_count must both be null or both set")
    if top_count.notna().any() and (top_count.dropna().astype(int) <= 0).any():
        raise ValueError("ins_top_count must be > 0 when present")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0"])


def validate_genotyping_pileup_summary_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_pileup_summary")
    if df["sample_id"].duplicated().any():
        raise ValueError("sample_id must be unique in genotyping pileup summary")
    positions = pd.to_numeric(df["positions_n"], errors="coerce")
    if positions.isna().any() or (positions.astype(int) < 0).any():
        raise ValueError("positions_n must be numeric and >= 0 in genotyping pileup summary")
    mean_dp = pd.to_numeric(df["mean_dp"], errors="coerce")
    if mean_dp.isna().any() or (mean_dp < 0.0).any():
        raise ValueError("mean_dp must be numeric and >= 0 in genotyping pileup summary")
    for col in ["ins_events_n", "del_events_n"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.isna().any() or (values.astype(int) < 0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping pileup summary")
    _ensure_sorted(df, ["sample_id"])


def validate_genotyping_consensus_map_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_consensus_map")
    if df[["sample_id", "contig_id", "pos0"]].duplicated().any():
        raise ValueError("sample_id+contig_id+pos0 must be unique in genotyping consensus map")
    pos0 = pd.to_numeric(df["pos0"], errors="coerce")
    if pos0.isna().any() or (pos0.astype(int) < 0).any():
        raise ValueError("pos0 must be numeric and >= 0 in genotyping consensus map")
    ref = df["ref_base"].astype(str).str.upper()
    if (~ref.str.fullmatch(r"[ACGTN]")).any():
        raise ValueError("ref_base must be one of A/C/G/T/N in genotyping consensus map")
    call_base = df["call_base"].astype(str).str.upper()
    if (~call_base.str.fullmatch(r"[ACGTRYSWKMBDHVN]")).any():
        raise ValueError("call_base must be valid IUPAC DNA base in genotyping consensus map")
    allowed_base_state = {"fixed", "mixed", "ambiguous", "masked"}
    invalid_base_state = sorted(set(df["call_base_state"].astype(str)) - allowed_base_state)
    if invalid_base_state:
        raise ValueError(
            f"Unsupported genotyping call_base_state values: {invalid_base_state}"
        )
    allowed_indel_state = {"none", "fixed", "mixed", "ambiguous"}
    invalid_indel_state = sorted(
        set(df["call_indel_state"].astype(str)) - allowed_indel_state
    )
    if invalid_indel_state:
        raise ValueError(
            f"Unsupported genotyping call_indel_state values: {invalid_indel_state}"
        )
    for col in ["dp", "call_del_len"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if col == "call_del_len":
            values = values.fillna(0)
        if values.isna().any() or (values.astype(int) < 0).any():
            raise ValueError(f"{col} must be numeric and >= 0 in genotyping consensus map")
    for col in ["call_del", "call_ins"]:
        as_text = df[col].astype(str).str.lower().str.strip()
        invalid = sorted(set(as_text) - {"true", "false"})
        if invalid:
            raise ValueError(f"{col} must contain boolean values in genotyping consensus map")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0"])


def validate_genotyping_iupac_map_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_iupac_map")
    if df[["sample_id", "contig_id", "pos0"]].duplicated().any():
        raise ValueError("sample_id+contig_id+pos0 must be unique in genotyping iupac map")
    pos0 = pd.to_numeric(df["pos0"], errors="coerce")
    if pos0.isna().any() or (pos0.astype(int) < 0).any():
        raise ValueError("pos0 must be numeric and >= 0 in genotyping iupac map")
    call_base = df["call_base"].astype(str).str.upper()
    if (~call_base.str.fullmatch(r"[ACGTRYSWKMBDHVN]")).any():
        raise ValueError("call_base must be valid IUPAC DNA base in genotyping iupac map")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0"])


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
    if df[["sample_id", "contig_id", "pos0", "variant_id", "gene_id", "orf_id"]].duplicated().any():
        raise ValueError("genotyping variant effects rows must be unique by sample/contig/pos0/variant_id/gene_id/orf_id")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0", "variant_id", "gene_id", "orf_id"])


def validate_genotyping_bench_variant_diff_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_bench_variant_diff")
    if df[
        ["sample_id", "contig_id", "pos0", "ref", "alt", "diff_tag"]
    ].duplicated().any():
        raise ValueError("variant diff rows must be unique by sample/contig/pos0/ref/alt/diff_tag")
    allowed_diff_tag = {
        "only_in_authoritative",
        "only_in_baseline",
        "state_disagree",
        "filter_disagree",
    }
    invalid = sorted(set(df["diff_tag"].astype(str)) - allowed_diff_tag)
    if invalid:
        raise ValueError(f"Unsupported genotyping bench diff_tag values: {invalid}")
    for col in ["authoritative_af", "baseline_af", "af_delta"]:
        values = pd.to_numeric(df[col], errors="coerce")
        if values.notna().any():
            if col != "af_delta" and ((values.dropna() < 0.0) | (values.dropna() > 1.0)).any():
                raise ValueError(f"{col} must be in [0,1] when present")
    _ensure_sorted(df, ["sample_id", "contig_id", "pos0", "ref", "alt", "diff_tag"])


def validate_genotyping_bench_variant_metrics_tsv(df: pd.DataFrame) -> None:
    validate_columns(df, "genotyping_bench_variant_metrics")
    if df["metric_name"].duplicated().any():
        raise ValueError("metric_name must be unique in genotyping bench variant metrics")
    metric_name = df["metric_name"].astype(str).str.strip()
    if (metric_name == "").any():
        raise ValueError("metric_name must be non-empty in genotyping bench variant metrics")
    metric_value = pd.to_numeric(df["metric_value"], errors="coerce")
    if metric_value.isna().any():
        raise ValueError("metric_value must be numeric in genotyping bench variant metrics")
    _ensure_sorted(df, ["metric_name"])
