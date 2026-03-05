import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
from workflow.contracts.embeddings import validate_embeddings_alignment
from workflow.contracts.json_contracts import (
    validate_codon_usage_payload,
    validate_genotyping_bench_report,
    validate_genotyping_report,
    validate_holdout_summary,
    validate_qc_report,
    validate_run_manifest,
)
from workflow.contracts.tsv import (
    validate_conservation_frameaware_tsv,
    validate_conservation_metrics_tsv,
    validate_esm_retrieval_hits_tsv,
    validate_esm_scores_tsv,
    validate_genotyping_bench_variant_diff_tsv,
    validate_genotyping_bench_variant_metrics_tsv,
    validate_genotyping_consensus_map_tsv,
    validate_genotyping_coverage_summary_tsv,
    validate_genotyping_iupac_map_tsv,
    validate_genotyping_mapping_qc_tsv,
    validate_genotyping_outliers_tsv,
    validate_genotyping_pileup_by_pos_tsv,
    validate_genotyping_pileup_summary_tsv,
    validate_genotyping_samples_tsv,
    validate_genotyping_variants_tsv,
    validate_hmm_scores_tsv,
    validate_holdout_cases_tsv,
    validate_holdout_top_hits_tsv,
    validate_holdout_topk_tsv,
    validate_occurrences_tsv,
    validate_precursor_dataset_tsv,
    validate_probe_scores_tsv,
    validate_ranked_candidates_tsv,
    validate_rules_scores_tsv,
)
from workflow.scripts.genotyping.common import parse_sample_bed_intervals

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _maybe_read_tsv(path: str | None) -> pd.DataFrame | None:
    if not path:
        return None
    if isinstance(path, (list, tuple)):
        if not path:
            return None
        path = path[0]
    target = Path(path)
    if not target.exists():
        raise FileNotFoundError(f"Expected TSV input is missing: {target}")
    return pd.read_csv(target, sep="\t")


def _normalize_path(path: Any) -> str | None:
    if path is None:
        return None
    if isinstance(path, (list, tuple)):
        if not path:
            return None
        return str(path[0])
    return str(path)


def _subset_check(
    df: pd.DataFrame,
    dataset_ids: set[str],
    column: str,
    label: str,
    failures: list[str],
) -> None:
    ids = set(df[column].astype(str).tolist())
    extra = sorted(ids - dataset_ids)
    if extra:
        failures.append(
            f"{label} contains candidate_ids not present in dataset: {extra[:5]}"
        )


def _safe_validate(label: str, failures: list[str], fn: Any) -> None:
    try:
        fn()
    except Exception as exc:
        failures.append(f"{label} contract validation failed: {exc}")


def _required_param(params: Any, name: str) -> Any:
    if isinstance(params, dict):
        if name not in params:
            raise KeyError(f"Missing required Snakemake param: {name}")
        return params[name]
    if hasattr(params, name):
        return getattr(params, name)
    raise KeyError(f"Missing required Snakemake param: {name}")


def qc_validate(snakemake: Any) -> None:
    manifest_path = Path(snakemake.input.manifest)
    dataset = pd.read_csv(snakemake.input.dataset_tsv, sep="\t")
    ranked = pd.read_csv(snakemake.input.ranked_tsv, sep="\t")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)

    failures: list[str] = []
    _safe_validate("dataset", failures, lambda: validate_precursor_dataset_tsv(dataset))
    _safe_validate(
        "ranked",
        failures,
        lambda: validate_ranked_candidates_tsv(
            ranked[["candidate_id", "candidate_rank", "composite_score"]]
        ),
    )

    if dataset["candidate_id"].duplicated().any():
        failures.append("dataset candidate_id values are not unique")

    if ranked["candidate_id"].duplicated().any():
        failures.append("ranked candidate_id values are not unique")

    dataset_ids = set(dataset["candidate_id"].astype(str).tolist())
    ranked_ids = set(ranked["candidate_id"].astype(str).tolist())

    extra_ranked = sorted(ranked_ids - dataset_ids)
    if extra_ranked:
        failures.append(
            f"ranked output references unknown candidate_ids: {extra_ranked[:5]}"
        )

    esm_scores_df: pd.DataFrame | None = None
    for key in ["hmm_tsv", "rules_tsv", "esm_tsv", "esm_hits_tsv"]:
        score_df = _maybe_read_tsv(getattr(snakemake.input, key, None))
        if score_df is not None:
            if key == "hmm_tsv":
                _safe_validate(
                    "hmm_scores", failures, lambda: validate_hmm_scores_tsv(score_df)
                )
            elif key == "rules_tsv":
                _safe_validate(
                    "rules_scores",
                    failures,
                    lambda: validate_rules_scores_tsv(score_df),
                )
            elif key == "esm_tsv":
                _safe_validate(
                    "esm_scores", failures, lambda: validate_esm_scores_tsv(score_df)
                )
                esm_scores_df = score_df
            elif key == "esm_hits_tsv":
                _safe_validate(
                    "esm_retrieval_hits",
                    failures,
                    lambda: validate_esm_retrieval_hits_tsv(score_df),
                )
            _subset_check(score_df, dataset_ids, "candidate_id", key, failures)

    embeddings_ids_path = getattr(snakemake.input, "embeddings_ids", None)
    embeddings_pt_path = getattr(snakemake.input, "embeddings_pt", None)
    embeddings_ids_path = _normalize_path(embeddings_ids_path)
    embeddings_pt_path = _normalize_path(embeddings_pt_path)
    if embeddings_ids_path and embeddings_pt_path:
        import torch

        ids = [
            line.strip()
            for line in Path(embeddings_ids_path)
            .read_text(encoding="utf-8")
            .splitlines()
            if line.strip()
        ]
        tensor = torch.load(Path(embeddings_pt_path))
        _safe_validate(
            "embeddings",
            failures,
            lambda: validate_embeddings_alignment(ids, int(tensor.shape[0])),
        )

    occurrences = _maybe_read_tsv(getattr(snakemake.input, "occurrences_tsv", None))
    occurrences_n = int(len(occurrences)) if occurrences is not None else 0
    if occurrences is not None:
        _safe_validate(
            "occurrences", failures, lambda: validate_occurrences_tsv(occurrences)
        )
        top_n = int(_required_param(snakemake.params, "top_n"))
        ranked_sorted = ranked.sort_values(
            ["candidate_rank", "candidate_id"], kind="mergesort"
        )
        top_ranked = ranked_sorted.head(top_n)
        top_candidate_ids = top_ranked["candidate_id"].astype(str).tolist()
        mapped = set(occurrences["candidate_id"].astype(str).tolist())
        unmapped = [
            candidate_id
            for candidate_id in top_candidate_ids
            if candidate_id not in mapped
        ]
        if unmapped and "unmapped_reason" in top_ranked.columns:
            unresolved: list[str] = []
            reason_map = dict(
                zip(
                    top_ranked["candidate_id"].astype(str),
                    top_ranked["unmapped_reason"].fillna("").astype(str),
                )
            )
            for candidate_id in unmapped:
                if not reason_map[candidate_id].strip():
                    unresolved.append(candidate_id)
            unmapped = unresolved
        if unmapped:
            failures.append(
                f"top ranked candidates missing mapping occurrences: {unmapped[:5]}"
            )

    conservation = _maybe_read_tsv(getattr(snakemake.input, "conservation_tsv", None))
    conservation_n = int(len(conservation)) if conservation is not None else 0
    conservation_candidate_source = str(
        _required_param(snakemake.params, "conservation_candidate_source")
    ).strip()
    conservation_reference_ids = ranked_ids
    conservation_ref_label = "ranked"
    if conservation_candidate_source == "esm_scores":
        conservation_ref_label = "esm_tsv"
        if esm_scores_df is None:
            failures.append(
                "conservation candidate_source=esm_scores but esm_tsv was not provided"
            )
            conservation_reference_ids = set()
        else:
            conservation_reference_ids = set(
                esm_scores_df["candidate_id"].astype(str).tolist()
            )
    elif conservation_candidate_source != "ranking":
        failures.append(
            "Unsupported conservation candidate source in QC validation: "
            f"{conservation_candidate_source}"
        )
        conservation_reference_ids = set()

    if conservation is not None:
        _safe_validate(
            "conservation",
            failures,
            lambda: validate_conservation_metrics_tsv(
                conservation[
                    [
                        "candidate_id",
                        "observed_recurrence",
                        "observed_identity",
                        "null_N",
                        "null_mean",
                        "null_std",
                        "p_value",
                        "z_score",
                    ]
                ]
            ),
        )
        _subset_check(
            conservation,
            conservation_reference_ids,
            "candidate_id",
            f"conservation_tsv (source={conservation_ref_label})",
            failures,
        )

    conservation_frameaware = _maybe_read_tsv(
        getattr(snakemake.input, "conservation_frameaware_tsv", None)
    )
    conservation_frameaware_n = (
        int(len(conservation_frameaware)) if conservation_frameaware is not None else 0
    )
    if conservation_frameaware is not None:
        _safe_validate(
            "conservation_frameaware",
            failures,
            lambda: validate_conservation_frameaware_tsv(
                conservation_frameaware[
                    [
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
                    ]
                ]
            ),
        )
        _subset_check(
            conservation_frameaware,
            conservation_reference_ids,
            "candidate_id",
            f"conservation_frameaware_tsv (source={conservation_ref_label})",
            failures,
        )

    probe_scores = _maybe_read_tsv(getattr(snakemake.input, "probe_scores_tsv", None))
    probe_n = int(len(probe_scores)) if probe_scores is not None else 0
    if probe_scores is not None:
        _safe_validate(
            "probe_scores", failures, lambda: validate_probe_scores_tsv(probe_scores)
        )

    holdout_cases = _maybe_read_tsv(getattr(snakemake.input, "holdout_cases_tsv", None))
    holdout_topk = _maybe_read_tsv(getattr(snakemake.input, "holdout_topk_tsv", None))
    holdout_top_hits = _maybe_read_tsv(
        getattr(snakemake.input, "holdout_top_hits_tsv", None)
    )
    holdout_summary_path = _normalize_path(
        getattr(snakemake.input, "holdout_summary_json", None)
    )
    bench_cases_n = int(len(holdout_cases)) if holdout_cases is not None else 0
    if holdout_cases is not None:
        _safe_validate(
            "holdout_cases", failures, lambda: validate_holdout_cases_tsv(holdout_cases)
        )
    if holdout_topk is not None:
        _safe_validate(
            "holdout_topk", failures, lambda: validate_holdout_topk_tsv(holdout_topk)
        )
        if holdout_cases is not None:
            case_ids = set(holdout_cases["case_id"].astype(str).tolist())
            topk_ids = set(holdout_topk["case_id"].astype(str).tolist())
            extra = sorted(topk_ids - case_ids)
            if extra:
                failures.append(
                    f"holdout_topk references unknown case_id values: {extra[:5]}"
                )
    if holdout_top_hits is not None:
        _safe_validate(
            "holdout_top_hits",
            failures,
            lambda: validate_holdout_top_hits_tsv(holdout_top_hits),
        )
        if holdout_cases is not None:
            case_ids = set(holdout_cases["case_id"].astype(str).tolist())
            top_hits_ids = set(holdout_top_hits["case_id"].astype(str).tolist())
            extra = sorted(top_hits_ids - case_ids)
            if extra:
                failures.append(
                    f"holdout_top_hits references unknown case_id values: {extra[:5]}"
                )
    if holdout_summary_path:
        summary_target = Path(holdout_summary_path)
        if summary_target.exists():
            summary_payload = json.loads(summary_target.read_text(encoding="utf-8"))
            _safe_validate(
                "holdout_summary",
                failures,
                lambda: validate_holdout_summary(summary_payload),
            )
            if str(summary_payload["run_id"]) != str(manifest["run_id"]):
                failures.append(
                    "holdout_summary.run_id does not match run_manifest.run_id"
                )
            if str(summary_payload["config_hash"]) != str(
                manifest["config_sha256"]
            ):
                failures.append(
                    "holdout_summary.config_hash does not match run_manifest.config_sha256"
                )
        else:
            failures.append(
                "holdout_summary_json path configured but file does not exist"
            )

    codon_usage_payload: dict[str, object] | None = None
    codon_usage_profiles_n = 0
    codon_usage_path = _normalize_path(
        getattr(snakemake.input, "codon_usage_json", None)
    )
    if codon_usage_path:
        codon_target = Path(codon_usage_path)
        if codon_target.exists():
            try:
                codon_usage_payload = json.loads(
                    codon_target.read_text(encoding="utf-8")
                )
                validate_codon_usage_payload(codon_usage_payload)
                profiles = codon_usage_payload["profiles"]
                codon_usage_profiles_n = (
                    int(len(profiles)) if isinstance(profiles, dict) else 0
                )
            except Exception as exc:
                failures.append(f"codon_usage contract validation failed: {exc}")
        else:
            failures.append("codon_usage_json path configured but file does not exist")

    conservation_cfg = {}
    if isinstance(manifest["config_normalized"], dict):
        conservation_cfg = manifest["config_normalized"].get("conservation", {}) or {}
    weighted_mode = (
        str(conservation_cfg.get("shuffle_mode", ""))
        == "weighted_synonymous_replacement"
    )
    if weighted_mode and codon_usage_payload is None:
        failures.append(
            "weighted conservation mode requires valid codon_usage artifact"
        )
    if weighted_mode and occurrences is not None and codon_usage_payload is not None:
        scope = str(codon_usage_payload["scope"])
        if scope == "per_genome":
            profiles = codon_usage_payload["profiles"]
            profile_keys = set(profiles.keys()) if isinstance(profiles, dict) else set()
            genome_ids = set(occurrences["genome_id"].astype(str).tolist())
            missing_profiles = sorted(genome_ids - profile_keys)
            if missing_profiles:
                failures.append(
                    f"codon_usage per_genome profiles missing genome_id keys required by occurrences: {missing_profiles[:5]}"
                )

    genotyping_samples_n = 0
    genotyping_outliers_n = 0
    genotyping_variants_fixed_n = 0
    genotyping_variants_mixed_n = 0
    genotyping_variants_ambiguous_n = 0
    genotyping_pileup_positions_n = 0
    genotyping_baseline_variants_n = 0
    genotyping_bench_diffs_n = 0

    genotyping_samples = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_samples_tsv", None)
    )
    genotyping_mapping_qc = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_mapping_qc_tsv", None)
    )
    genotyping_coverage_summary = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_coverage_summary_tsv", None)
    )
    genotyping_variants = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_variants_tsv", None)
    )
    genotyping_pileup_by_pos = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_pileup_by_pos_tsv", None)
    )
    genotyping_pileup_summary = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_pileup_summary_tsv", None)
    )
    genotyping_consensus_map = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_consensus_map_tsv", None)
    )
    genotyping_iupac_map = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_iupac_map_tsv", None)
    )
    genotyping_outliers = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_outliers_tsv", None)
    )
    genotyping_report_path = _normalize_path(
        getattr(snakemake.input, "genotyping_report_json", None)
    )
    repeat_regions_path = _normalize_path(
        getattr(snakemake.input, "genotyping_repeat_regions_bed", None)
    )
    callable_regions_path = _normalize_path(
        getattr(snakemake.input, "genotyping_callable_regions_bed", None)
    )

    if genotyping_samples is not None:
        _safe_validate(
            "genotyping_samples",
            failures,
            lambda: validate_genotyping_samples_tsv(
                genotyping_samples[["sample_id", "fastq_r1", "fastq_r2"]]
            ),
        )
        genotyping_samples_n = int(len(genotyping_samples))
    if genotyping_mapping_qc is not None:
        _safe_validate(
            "genotyping_mapping_qc",
            failures,
            lambda: validate_genotyping_mapping_qc_tsv(genotyping_mapping_qc),
        )
    if genotyping_coverage_summary is not None:
        _safe_validate(
            "genotyping_coverage_summary",
            failures,
            lambda: validate_genotyping_coverage_summary_tsv(
                genotyping_coverage_summary
            ),
        )
    if genotyping_variants is not None:
        _safe_validate(
            "genotyping_variants",
            failures,
            lambda: validate_genotyping_variants_tsv(genotyping_variants),
        )
        genotyping_variants_fixed_n = int(
            (genotyping_variants["call_state"].astype(str) == "fixed_alt").sum()
        )
        genotyping_variants_mixed_n = int(
            (genotyping_variants["call_state"].astype(str) == "mixed").sum()
        )
        genotyping_variants_ambiguous_n = int(
            (genotyping_variants["call_state"].astype(str) == "ambiguous").sum()
        )
    if genotyping_outliers is not None:
        _safe_validate(
            "genotyping_outliers",
            failures,
            lambda: validate_genotyping_outliers_tsv(genotyping_outliers),
        )
        genotyping_outliers_n = int(len(genotyping_outliers))
    if genotyping_pileup_by_pos is not None:
        _safe_validate(
            "genotyping_pileup_by_pos",
            failures,
            lambda: validate_genotyping_pileup_by_pos_tsv(genotyping_pileup_by_pos),
        )
        genotyping_pileup_positions_n = int(len(genotyping_pileup_by_pos))
    if genotyping_pileup_summary is not None:
        _safe_validate(
            "genotyping_pileup_summary",
            failures,
            lambda: validate_genotyping_pileup_summary_tsv(genotyping_pileup_summary),
        )
    if genotyping_consensus_map is not None:
        _safe_validate(
            "genotyping_consensus_map",
            failures,
            lambda: validate_genotyping_consensus_map_tsv(genotyping_consensus_map),
        )
    if genotyping_iupac_map is not None:
        _safe_validate(
            "genotyping_iupac_map",
            failures,
            lambda: validate_genotyping_iupac_map_tsv(genotyping_iupac_map),
        )

    if genotyping_samples is not None and genotyping_mapping_qc is not None:
        expected_samples = set(genotyping_samples["sample_id"].astype(str).tolist())
        mapped_samples = set(genotyping_mapping_qc["sample_id"].astype(str).tolist())
        missing = sorted(expected_samples - mapped_samples)
        if missing:
            failures.append(f"genotyping mapping_qc missing sample rows: {missing[:5]}")

    contig_len_by_sample_contig: dict[tuple[str, str], int] = {}
    if genotyping_coverage_summary is not None:
        for row in genotyping_coverage_summary.itertuples(index=False):
            key = (str(row.sample_id), str(row.contig_id))
            contig_len_by_sample_contig[key] = int(row.contig_len_nt)

    if genotyping_variants is not None and contig_len_by_sample_contig:
        for row in genotyping_variants.itertuples(index=False):
            key = (str(row.sample_id), str(row.contig_id))
            pos0 = int(row.pos0)
            contig_len = contig_len_by_sample_contig.get(key)
            if contig_len is None:
                failures.append(
                    f"genotyping variant references unknown sample/contig in coverage summary: {key[0]}::{key[1]}"
                )
            elif pos0 < 0 or pos0 >= contig_len:
                failures.append(
                    f"genotyping variant out of contig bounds for {key[0]}::{key[1]} at pos0={pos0} (len={contig_len})"
                )
                break

    repeat_intervals: dict[tuple[str, str], list[tuple[int, int]]] = {}
    callable_intervals: dict[tuple[str, str], list[tuple[int, int]]] = {}
    if repeat_regions_path:
        try:
            repeat_intervals = parse_sample_bed_intervals(Path(repeat_regions_path))
        except Exception as exc:
            failures.append(f"genotyping_repeat_regions_bed parse failed: {exc}")
    if callable_regions_path:
        try:
            callable_intervals = parse_sample_bed_intervals(Path(callable_regions_path))
        except Exception as exc:
            failures.append(f"genotyping_callable_regions_bed parse failed: {exc}")

    if contig_len_by_sample_contig:
        for label, intervals_by_key in [
            ("genotyping_repeat_regions_bed", repeat_intervals),
            ("genotyping_callable_regions_bed", callable_intervals),
        ]:
            label_has_failure = False
            for (sample_id, contig_id), intervals in intervals_by_key.items():
                for start, end in intervals:
                    if start < 0:
                        failures.append(
                            f"{label} contains invalid interval: {sample_id}\t{contig_id}\t{start}\t{end}"
                        )
                        label_has_failure = True
                        break
                    contig_len = contig_len_by_sample_contig.get((sample_id, contig_id))
                    if contig_len is None:
                        failures.append(
                            f"{label} references unknown sample/contig: {sample_id}::{contig_id}"
                        )
                        label_has_failure = True
                        break
                    if end > contig_len:
                        failures.append(
                            f"{label} interval exceeds contig bounds for {sample_id}::{contig_id}: end={end}, len={contig_len}"
                        )
                        label_has_failure = True
                        break
                if label_has_failure:
                    break

    if genotyping_report_path:
        report_target = Path(genotyping_report_path)
        if report_target.exists():
            payload = json.loads(report_target.read_text(encoding="utf-8"))
            _safe_validate(
                "genotyping_report",
                failures,
                lambda: validate_genotyping_report(payload),
            )
            if str(payload["run_id"]) != str(manifest["run_id"]):
                failures.append(
                    "genotyping_report.run_id does not match run_manifest.run_id"
                )
            if str(payload["config_hash"]) != str(
                manifest["config_sha256"]
            ):
                failures.append(
                    "genotyping_report.config_hash does not match run_manifest.config_sha256"
                )
        else:
            failures.append(
                "genotyping_report_json path configured but file does not exist"
            )

    genotyping_baseline_variants = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_baseline_variants_tsv", None)
    )
    genotyping_baseline_report_path = _normalize_path(
        getattr(snakemake.input, "genotyping_baseline_report_json", None)
    )
    if genotyping_baseline_variants is not None:
        _safe_validate(
            "genotyping_baseline_variants",
            failures,
            lambda: validate_genotyping_variants_tsv(genotyping_baseline_variants),
        )
        genotyping_baseline_variants_n = int(len(genotyping_baseline_variants))
    if genotyping_baseline_report_path:
        baseline_report_target = Path(genotyping_baseline_report_path)
        if baseline_report_target.exists():
            payload = json.loads(baseline_report_target.read_text(encoding="utf-8"))
            _safe_validate(
                "genotyping_baseline_report",
                failures,
                lambda: validate_genotyping_report(payload),
            )
        else:
            failures.append(
                "genotyping_baseline_report_json path configured but file does not exist"
            )

    genotyping_bench_variant_diff = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_bench_variant_diff_tsv", None)
    )
    genotyping_bench_variant_metrics = _maybe_read_tsv(
        getattr(snakemake.input, "genotyping_bench_variant_metrics_tsv", None)
    )
    genotyping_bench_report_path = _normalize_path(
        getattr(snakemake.input, "genotyping_bench_report_json", None)
    )
    if genotyping_bench_variant_diff is not None:
        _safe_validate(
            "genotyping_bench_variant_diff",
            failures,
            lambda: validate_genotyping_bench_variant_diff_tsv(
                genotyping_bench_variant_diff
            ),
        )
        genotyping_bench_diffs_n = int(len(genotyping_bench_variant_diff))
    if genotyping_bench_variant_metrics is not None:
        _safe_validate(
            "genotyping_bench_variant_metrics",
            failures,
            lambda: validate_genotyping_bench_variant_metrics_tsv(
                genotyping_bench_variant_metrics
            ),
        )
    if genotyping_bench_report_path:
        bench_report_target = Path(genotyping_bench_report_path)
        if bench_report_target.exists():
            payload = json.loads(bench_report_target.read_text(encoding="utf-8"))
            _safe_validate(
                "genotyping_bench_report",
                failures,
                lambda: validate_genotyping_bench_report(payload),
            )
        else:
            failures.append(
                "genotyping_bench_report_json path configured but file does not exist"
            )

    report = {
        "ok": len(failures) == 0,
        "failures": failures,
        "summary": {
            "dataset_n": int(len(dataset)),
            "ranked_n": int(len(ranked)),
            "occurrences_n": occurrences_n,
            "conservation_n": conservation_n,
            "conservation_frameaware_n": conservation_frameaware_n,
            "codon_usage_profiles_n": codon_usage_profiles_n,
            "probe_n": probe_n,
            "bench_cases_n": bench_cases_n,
            "genotyping_samples_n": genotyping_samples_n,
            "genotyping_outliers_n": genotyping_outliers_n,
            "genotyping_variants_fixed_n": genotyping_variants_fixed_n,
            "genotyping_variants_mixed_n": genotyping_variants_mixed_n,
            "genotyping_variants_ambiguous_n": genotyping_variants_ambiguous_n,
            "genotyping_pileup_positions_n": genotyping_pileup_positions_n,
            "genotyping_baseline_variants_n": genotyping_baseline_variants_n,
            "genotyping_bench_diffs_n": genotyping_bench_diffs_n,
        },
        "config_hash": manifest["config_sha256"],
        "run_id": manifest["run_id"],
    }
    _safe_validate("qc_report", failures, lambda: validate_qc_report(report))
    report["ok"] = len(failures) == 0
    report["failures"] = failures

    out_path = Path(snakemake.output.report)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    qc_validate(snakemake)
