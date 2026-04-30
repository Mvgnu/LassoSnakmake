"""JSON contract validators for pipeline outputs."""

from typing import TypeGuard, TypedDict

from .codons import codon_maps_for_table


class CodonUsageProfile(TypedDict):
    total_codons: int
    aa: dict[str, dict[str, float]]


class CodonUsagePayload(TypedDict):
    schema_version: int
    genetic_table: int
    basis: str
    scope: str
    pseudocount: float
    profiles: dict[str, CodonUsageProfile]


def _is_numeric(value: object) -> TypeGuard[int | float]:
    return isinstance(value, (int, float))


def _aa_to_codons_for_table(genetic_table: int) -> dict[str, set[str]]:
    _, aa_to_codons = codon_maps_for_table(
        int(genetic_table),
        include_stop_codons=True,
    )
    return {aa: set(codons) for aa, codons in aa_to_codons.items()}


def validate_qc_report(payload: dict[str, object]) -> None:
    required_root = {"ok", "failures", "summary", "config_hash", "run_id"}
    missing_root = sorted(required_root - set(payload.keys()))
    if missing_root:
        raise ValueError(f"qc_report missing required keys: {missing_root}")

    if not isinstance(payload["ok"], bool):
        raise ValueError("qc_report.ok must be bool")
    if not isinstance(payload["failures"], list):
        raise ValueError("qc_report.failures must be list")

    summary = payload["summary"]
    if not isinstance(summary, dict):
        raise ValueError("qc_report.summary must be dict")
    if (
        not isinstance(payload["config_hash"], str)
        or not payload["config_hash"].strip()
    ):
        raise ValueError("qc_report.config_hash must be non-empty string")
    if not isinstance(payload["run_id"], str) or not payload["run_id"].strip():
        raise ValueError("qc_report.run_id must be non-empty string")

    required_summary = {"dataset_n", "ranked_n", "occurrences_n", "conservation_n"}
    missing_summary = sorted(required_summary - set(summary.keys()))
    if missing_summary:
        raise ValueError(f"qc_report.summary missing required keys: {missing_summary}")

    for key in sorted(required_summary):
        value = summary[key]
        if not isinstance(value, int):
            raise ValueError(f"qc_report.summary.{key} must be int")
        if value < 0:
            raise ValueError(f"qc_report.summary.{key} must be >= 0")


def validate_run_manifest(payload: dict[str, object]) -> None:
    required_root = {
        "run_id",
        "timestamp_utc",
        "git_commit",
        "config_sha256",
        "config_normalized_path",
        "config_normalized",
        "enabled_domains",
        "input_checksums",
        "software_versions",
    }
    missing_root = sorted(required_root - set(payload.keys()))
    if missing_root:
        raise ValueError(f"run_manifest missing required keys: {missing_root}")

    if not isinstance(payload["run_id"], str) or not payload["run_id"].strip():
        raise ValueError("run_manifest.run_id must be non-empty string")
    if (
        not isinstance(payload["timestamp_utc"], str)
        or not payload["timestamp_utc"].strip()
    ):
        raise ValueError("run_manifest.timestamp_utc must be non-empty string")
    if payload["git_commit"] is not None and not isinstance(payload["git_commit"], str):
        raise ValueError("run_manifest.git_commit must be string or null")
    if (
        not isinstance(payload["config_sha256"], str)
        or len(payload["config_sha256"]) != 64
    ):
        raise ValueError("run_manifest.config_sha256 must be 64-char sha256 hex string")
    if (
        not isinstance(payload["config_normalized_path"], str)
        or not payload["config_normalized_path"].strip()
    ):
        raise ValueError("run_manifest.config_normalized_path must be non-empty string")
    if not isinstance(payload["config_normalized"], dict):
        raise ValueError("run_manifest.config_normalized must be dict")

    enabled_domains = payload["enabled_domains"]
    if not isinstance(enabled_domains, dict):
        raise ValueError("run_manifest.enabled_domains must be dict")
    for key, value in enabled_domains.items():
        if not isinstance(key, str):
            raise ValueError("run_manifest.enabled_domains keys must be strings")
        if not isinstance(value, bool):
            raise ValueError("run_manifest.enabled_domains values must be bool")

    checksums = payload["input_checksums"]
    if not isinstance(checksums, dict):
        raise ValueError("run_manifest.input_checksums must be dict")
    for key, value in checksums.items():
        if not isinstance(key, str) or not key.strip():
            raise ValueError(
                "run_manifest.input_checksums keys must be non-empty strings"
            )
        if not isinstance(value, str) or len(value) != 64:
            raise ValueError(
                "run_manifest.input_checksums values must be 64-char sha256 hex strings"
            )

    versions = payload["software_versions"]
    if not isinstance(versions, dict):
        raise ValueError("run_manifest.software_versions must be dict")
    if "python" not in versions:
        raise ValueError("run_manifest.software_versions must include python")
    if "snakemake" not in versions:
        raise ValueError("run_manifest.software_versions must include snakemake")
    for key, value in versions.items():
        if not isinstance(key, str):
            raise ValueError("run_manifest.software_versions keys must be strings")
        if not isinstance(value, str) or not value.strip():
            raise ValueError(
                "run_manifest.software_versions values must be non-empty strings"
            )


def validate_holdout_summary(payload: dict[str, object]) -> None:
    required_root = {
        "method",
        "run_id",
        "config_hash",
        "cluster_hits",
        "search_scope",
        "cases_evaluated",
        "heldout_truths_evaluated",
        "reference_top_n",
        "model",
        "ranking_topk",
    }
    missing_root = sorted(required_root - set(payload.keys()))
    if missing_root:
        raise ValueError(f"holdout_summary missing required keys: {missing_root}")

    for key in ["method", "run_id", "config_hash", "model"]:
        value = payload[key]
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"holdout_summary.{key} must be non-empty string")

    cases_evaluated = payload["cases_evaluated"]
    if not isinstance(cases_evaluated, int) or cases_evaluated < 0:
        raise ValueError("holdout_summary.cases_evaluated must be int >= 0")
    heldout_truths_evaluated = payload["heldout_truths_evaluated"]
    if (
        not isinstance(heldout_truths_evaluated, int)
        or heldout_truths_evaluated < 0
    ):
        raise ValueError("holdout_summary.heldout_truths_evaluated must be int >= 0")
    reference_top_n = payload["reference_top_n"]
    if not isinstance(reference_top_n, int) or reference_top_n < 1:
        raise ValueError("holdout_summary.reference_top_n must be int >= 1")
    if "layer" in payload and not isinstance(payload["layer"], int):
        raise ValueError("holdout_summary.layer must be int when present")
    if not isinstance(payload["cluster_hits"], bool):
        raise ValueError("holdout_summary.cluster_hits must be bool")
    search_scope = payload["search_scope"]
    if search_scope != "genome_wide":
        raise ValueError("holdout_summary.search_scope must be genome_wide")

    ranking_topk = payload["ranking_topk"]
    if not isinstance(ranking_topk, dict):
        raise ValueError("holdout_summary.ranking_topk must be dict")
    required_topk = {"top1", "top5", "top10", "top50"}
    missing_topk = sorted(required_topk - set(ranking_topk.keys()))
    if missing_topk:
        raise ValueError(
            f"holdout_summary.ranking_topk missing required keys: {missing_topk}"
        )
    for key in sorted(required_topk):
        value = ranking_topk[key]
        if not isinstance(value, (int, float)):
            raise ValueError(f"holdout_summary.ranking_topk.{key} must be numeric")
        if value < 0.0 or value > 1.0:
            raise ValueError(f"holdout_summary.ranking_topk.{key} must be in [0,1]")


def validate_codon_usage_payload(payload: dict[str, object]) -> None:
    required_root = {
        "schema_version",
        "genetic_table",
        "basis",
        "scope",
        "pseudocount",
        "profiles",
    }
    missing_root = sorted(required_root - set(payload.keys()))
    if missing_root:
        raise ValueError(f"codon_usage missing required keys: {missing_root}")

    schema_version = payload["schema_version"]
    if not isinstance(schema_version, int) or schema_version < 1:
        raise ValueError("codon_usage.schema_version must be int >= 1")
    genetic_table = payload["genetic_table"]
    if not isinstance(genetic_table, int):
        raise ValueError("codon_usage.genetic_table must be int")
    try:
        aa_to_codons = _aa_to_codons_for_table(int(genetic_table))
    except KeyError as exc:
        raise ValueError(
            f"codon_usage.genetic_table must reference a supported codon table id, got {genetic_table}"
        ) from exc
    if str(payload["basis"]) not in {"cds", "six_frame_highconf"}:
        raise ValueError("codon_usage.basis must be one of: cds, six_frame_highconf")
    scope = str(payload["scope"])
    if scope not in {"per_genome", "global"}:
        raise ValueError("codon_usage.scope must be one of: per_genome, global")
    pseudocount = payload["pseudocount"]
    if not _is_numeric(pseudocount) or float(pseudocount) < 0.0:
        raise ValueError("codon_usage.pseudocount must be numeric and >= 0")

    profiles = payload["profiles"]
    if not isinstance(profiles, dict) or not profiles:
        raise ValueError("codon_usage.profiles must be a non-empty dict")
    profile_keys = {str(key) for key in profiles.keys()}
    if scope == "global":
        if profile_keys != {"__global__"}:
            raise ValueError(
                "codon_usage global scope requires exactly one profile key: '__global__'"
            )
    elif "__global__" in profile_keys:
        raise ValueError(
            "codon_usage per_genome scope must not include '__global__' profile key"
        )

    for profile_id, profile_obj in profiles.items():
        if not isinstance(profile_id, str) or not profile_id.strip():
            raise ValueError("codon_usage profile IDs must be non-empty strings")
        if not isinstance(profile_obj, dict):
            raise ValueError(f"codon_usage profile '{profile_id}' must be dict")
        if "total_codons" not in profile_obj or "aa" not in profile_obj:
            raise ValueError(
                f"codon_usage profile '{profile_id}' missing keys: total_codons, aa"
            )
        if (
            not isinstance(profile_obj["total_codons"], int)
            or int(profile_obj["total_codons"]) < 0
        ):
            raise ValueError(
                f"codon_usage profile '{profile_id}'.total_codons must be int >= 0"
            )

        aa_map = profile_obj["aa"]
        if not isinstance(aa_map, dict) or not aa_map:
            raise ValueError(
                f"codon_usage profile '{profile_id}'.aa must be non-empty dict"
            )

        # While we infer the codons directly from the DNA sequence,
        # we still validate that the codons
        # encode valid amino acids
        for aa, codon_probs in aa_map.items():
            aa_key = str(aa)
            expected_codons = aa_to_codons.get(aa_key)
            if expected_codons is None:
                raise ValueError(
                    f"codon_usage profile '{profile_id}' has unsupported amino acid '{aa_key}'"
                )
            if not isinstance(codon_probs, dict):
                raise ValueError(
                    f"codon_usage profile '{profile_id}'.aa['{aa_key}'] must be dict"
                )

            seen_codons = {str(codon) for codon in codon_probs.keys()}
            if seen_codons != expected_codons:
                missing = sorted(expected_codons - seen_codons)
                extra = sorted(seen_codons - expected_codons)
                raise ValueError(
                    f"codon_usage profile '{profile_id}'.aa['{aa_key}'] codon set mismatch "
                    f"(missing={missing}, extra={extra})"
                )

            prob_sum = 0.0
            for codon in sorted(expected_codons):
                value = codon_probs[codon]
                # Codon not found in the genetic code table
                if not _is_numeric(value):
                    raise ValueError(
                        f"codon_usage profile '{profile_id}'.aa['{aa_key}']['{codon}'] must be numeric"
                    )
                # Codon usage prob is in expected range
                prob = float(value)
                if prob < 0.0 or prob > 1.0:
                    raise ValueError(
                        f"codon_usage profile '{profile_id}'.aa['{aa_key}']['{codon}'] must be in [0,1]"
                    )
                prob_sum += prob
            if abs(prob_sum - 1.0) > 1e-6:
                raise ValueError(
                    f"codon_usage profile '{profile_id}'.aa['{aa_key}'] probabilities must sum to 1 (got {prob_sum})"
                )


def validate_genotyping_report(payload: dict[str, object]) -> None:
    required = {
        "run_id",
        "config_hash",
        "reference_id",
        "samples_n",
        "per_sample_summary",
        "totals",
        "warnings",
    }
    missing = sorted(required - set(payload.keys()))
    if missing:
        raise ValueError(f"genotyping_report missing required keys: {missing}")
    for key in ["run_id", "config_hash", "reference_id"]:
        value = payload[key]
        if not isinstance(value, str):
            raise ValueError(f"genotyping_report.{key} must be string")
    if not isinstance(payload["samples_n"], int) or int(payload["samples_n"]) < 0:
        raise ValueError("genotyping_report.samples_n must be int >= 0")
    if not isinstance(payload["per_sample_summary"], dict):
        raise ValueError("genotyping_report.per_sample_summary must be dict")
    totals = payload["totals"]
    if not isinstance(totals, dict):
        raise ValueError("genotyping_report.totals must be dict")
    for key in [
        "variant_count_fixed",
        "variant_count_mixed",
        "variant_count_ambiguous",
    ]:
        value = totals.get(key)
        if not isinstance(value, int) or int(value) < 0:
            raise ValueError(f"genotyping_report.totals.{key} must be int >= 0")
    warnings = payload["warnings"]
    if not isinstance(warnings, list):
        raise ValueError("genotyping_report.warnings must be list")
    for value in warnings:
        if not isinstance(value, str):
            raise ValueError("genotyping_report.warnings entries must be strings")
    evidence_summary = payload.get("evidence_summary")
    if evidence_summary is not None:
        if not isinstance(evidence_summary, dict):
            raise ValueError("genotyping_report.evidence_summary must be dict when present")
        required_summary = {
            "pileup_positions_n",
            "pileup_mean_dp",
            "pileup_ins_events_n",
            "pileup_del_events_n",
        }
        missing_summary = sorted(required_summary - set(evidence_summary.keys()))
        if missing_summary:
            raise ValueError(
                "genotyping_report.evidence_summary missing required keys: "
                f"{missing_summary}"
            )
        int_keys = ["pileup_positions_n", "pileup_ins_events_n", "pileup_del_events_n"]
        for key in int_keys:
            value = evidence_summary[key]
            if not isinstance(value, int) or value < 0:
                raise ValueError(
                    f"genotyping_report.evidence_summary.{key} must be int >= 0"
                )
        mean_dp = evidence_summary["pileup_mean_dp"]
        if not _is_numeric(mean_dp) or float(mean_dp) < 0.0:
            raise ValueError(
                "genotyping_report.evidence_summary.pileup_mean_dp must be numeric and >= 0"
            )


def validate_genotyping_bench_report(payload: dict[str, object]) -> None:
    required = {
        "run_id",
        "reference_id",
        "config_hash_authoritative",
        "config_hash_baseline",
        "variant_metrics",
        "consensus_metrics",
        "proteome_metrics",
        "top_diffs",
    }
    missing = sorted(required - set(payload.keys()))
    if missing:
        raise ValueError(f"genotyping_bench_report missing required keys: {missing}")
    for key in ["run_id", "reference_id", "config_hash_authoritative", "config_hash_baseline"]:
        value = payload[key]
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"genotyping_bench_report.{key} must be non-empty string")
    variant_metrics = payload["variant_metrics"]
    if not isinstance(variant_metrics, dict):
        raise ValueError("genotyping_bench_report.variant_metrics must be dict")
    for key, value in variant_metrics.items():
        if not isinstance(key, str) or not key.strip():
            raise ValueError("genotyping_bench_report.variant_metrics keys must be non-empty strings")
        if not _is_numeric(value):
            raise ValueError("genotyping_bench_report.variant_metrics values must be numeric")
    for key in ["consensus_metrics", "proteome_metrics"]:
        value = payload[key]
        if value is not None and not isinstance(value, dict):
            raise ValueError(f"genotyping_bench_report.{key} must be dict or null")
    top_diffs = payload["top_diffs"]
    if not isinstance(top_diffs, list):
        raise ValueError("genotyping_bench_report.top_diffs must be list")
    for entry in top_diffs:
        if not isinstance(entry, dict):
            raise ValueError("genotyping_bench_report.top_diffs entries must be dict")
        for key in ["sample_id", "contig_id", "pos0", "ref", "alt", "diff_tag"]:
            if key not in entry:
                raise ValueError(
                    f"genotyping_bench_report.top_diffs entry missing required key '{key}'"
                )
