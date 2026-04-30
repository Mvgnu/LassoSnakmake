"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_genotyping_bench_variant_diff_tsv,
    validate_genotyping_bench_variant_metrics_tsv,
    validate_genotyping_variants_tsv,
)
from workflow.scripts.genotyping.common import write_tsv

VariantKey = tuple[str, str, int, str, str]


def _key(row: pd.Series) -> VariantKey:
    return (
        str(row["sample_id"]),
        str(row["contig_id"]),
        int(row["pos0"]),
        str(row["ref"]),
        str(row["alt"]),
    )


def compare_variants(
    authoritative_variants_tsv: Path,
    baseline_variants_tsv: Path,
    out_variant_diff_tsv: Path,
    out_variant_metrics_tsv: Path,
) -> None:
    authoritative = pd.read_csv(authoritative_variants_tsv, sep="\t")
    baseline = pd.read_csv(baseline_variants_tsv, sep="\t")
    validate_genotyping_variants_tsv(authoritative)
    validate_genotyping_variants_tsv(baseline)

    auth_map: dict[VariantKey, pd.Series] = {
        _key(row): row for _, row in authoritative.iterrows()
    }
    base_map: dict[VariantKey, pd.Series] = {
        _key(row): row for _, row in baseline.iterrows()
    }

    all_keys = sorted(set(auth_map.keys()) | set(base_map.keys()))

    diff_rows: list[dict[str, object]] = []
    for key in all_keys:
        sample_id, contig_id, pos0, ref, alt = key
        auth_row = auth_map.get(key)
        base_row = base_map.get(key)

        if auth_row is None:
            diff_rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": int(pos0),
                    "ref": ref,
                    "alt": alt,
                    "diff_tag": "only_in_baseline",
                    "authoritative_call_state": None,
                    "baseline_call_state": str(base_row["call_state"]),
                    "authoritative_filter_status": None,
                    "baseline_filter_status": str(base_row["filter_status"]),
                    "authoritative_af": None,
                    "baseline_af": None
                    if pd.isna(base_row["af"])
                    else float(base_row["af"]),
                    "af_delta": None,
                }
            )
            continue

        if base_row is None:
            diff_rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": int(pos0),
                    "ref": ref,
                    "alt": alt,
                    "diff_tag": "only_in_authoritative",
                    "authoritative_call_state": str(auth_row["call_state"]),
                    "baseline_call_state": None,
                    "authoritative_filter_status": str(auth_row["filter_status"]),
                    "baseline_filter_status": None,
                    "authoritative_af": None
                    if pd.isna(auth_row["af"])
                    else float(auth_row["af"]),
                    "baseline_af": None,
                    "af_delta": None,
                }
            )
            continue

        auth_af = None if pd.isna(auth_row["af"]) else float(auth_row["af"])
        base_af = None if pd.isna(base_row["af"]) else float(base_row["af"])
        af_delta = None
        if auth_af is not None and base_af is not None:
            af_delta = float(abs(auth_af - base_af))

        if str(auth_row["call_state"]) != str(base_row["call_state"]):
            diff_rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": int(pos0),
                    "ref": ref,
                    "alt": alt,
                    "diff_tag": "state_disagree",
                    "authoritative_call_state": str(auth_row["call_state"]),
                    "baseline_call_state": str(base_row["call_state"]),
                    "authoritative_filter_status": str(auth_row["filter_status"]),
                    "baseline_filter_status": str(base_row["filter_status"]),
                    "authoritative_af": auth_af,
                    "baseline_af": base_af,
                    "af_delta": af_delta,
                }
            )
        if str(auth_row["filter_status"]) != str(base_row["filter_status"]):
            diff_rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": int(pos0),
                    "ref": ref,
                    "alt": alt,
                    "diff_tag": "filter_disagree",
                    "authoritative_call_state": str(auth_row["call_state"]),
                    "baseline_call_state": str(base_row["call_state"]),
                    "authoritative_filter_status": str(auth_row["filter_status"]),
                    "baseline_filter_status": str(base_row["filter_status"]),
                    "authoritative_af": auth_af,
                    "baseline_af": base_af,
                    "af_delta": af_delta,
                }
            )

    if diff_rows:
        variant_diff = pd.DataFrame(diff_rows).sort_values(
            ["sample_id", "contig_id", "pos0", "ref", "alt", "diff_tag"],
            kind="mergesort",
        )
    else:
        variant_diff = pd.DataFrame(
            columns=[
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
            ]
        )
    validate_genotyping_bench_variant_diff_tsv(variant_diff)

    auth_pass = {
        key for key, row in auth_map.items() if str(row["filter_status"]) == "pass"
    }
    base_pass = {
        key for key, row in base_map.items() if str(row["filter_status"]) == "pass"
    }

    overlap_pass = len(auth_pass & base_pass)
    auth_pass_n = len(auth_pass)
    base_pass_n = len(base_pass)
    union_pass_n = len(auth_pass | base_pass)
    jaccard_pass = float(overlap_pass / union_pass_n) if union_pass_n > 0 else 1.0
    precision_auth_vs_base = (
        float(overlap_pass / base_pass_n) if base_pass_n > 0 else 0.0
    )
    recall_auth_vs_base = float(overlap_pass / auth_pass_n) if auth_pass_n > 0 else 0.0
    precision_base_vs_auth = (
        float(overlap_pass / auth_pass_n) if auth_pass_n > 0 else 0.0
    )
    recall_base_vs_auth = float(overlap_pass / base_pass_n) if base_pass_n > 0 else 0.0

    state_disagree_n = int(
        (variant_diff["diff_tag"].astype(str) == "state_disagree").sum()
    )
    filter_disagree_n = int(
        (variant_diff["diff_tag"].astype(str) == "filter_disagree").sum()
    )

    metric_rows: list[dict[str, object]] = [
        {
            "metric_name": "authoritative_variants_n",
            "metric_value": float(len(auth_map)),
        },
        {"metric_name": "baseline_variants_n", "metric_value": float(len(base_map))},
        {"metric_name": "authoritative_pass_n", "metric_value": float(auth_pass_n)},
        {"metric_name": "baseline_pass_n", "metric_value": float(base_pass_n)},
        {"metric_name": "overlap_pass_n", "metric_value": float(overlap_pass)},
        {"metric_name": "jaccard_pass", "metric_value": jaccard_pass},
        {
            "metric_name": "precision_auth_vs_base",
            "metric_value": precision_auth_vs_base,
        },
        {"metric_name": "recall_auth_vs_base", "metric_value": recall_auth_vs_base},
        {
            "metric_name": "precision_base_vs_auth",
            "metric_value": precision_base_vs_auth,
        },
        {"metric_name": "recall_base_vs_auth", "metric_value": recall_base_vs_auth},
        {"metric_name": "state_disagree_n", "metric_value": float(state_disagree_n)},
        {"metric_name": "filter_disagree_n", "metric_value": float(filter_disagree_n)},
    ]

    for var_type in ["snp", "ins", "del", "mnp", "complex"]:
        auth_count = int((authoritative["var_type"].astype(str) == var_type).sum())
        base_count = int((baseline["var_type"].astype(str) == var_type).sum())
        metric_rows.append(
            {
                "metric_name": f"authoritative_{var_type}_n",
                "metric_value": float(auth_count),
            }
        )
        metric_rows.append(
            {"metric_name": f"baseline_{var_type}_n", "metric_value": float(base_count)}
        )

    metrics = pd.DataFrame(metric_rows).sort_values(["metric_name"], kind="mergesort")
    validate_genotyping_bench_variant_metrics_tsv(metrics)

    write_tsv(variant_diff, out_variant_diff_tsv)
    write_tsv(metrics, out_variant_metrics_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    compare_variants(
        authoritative_variants_tsv=Path(snakemake.input.authoritative_variants_tsv),
        baseline_variants_tsv=Path(snakemake.input.baseline_variants_tsv),
        out_variant_diff_tsv=Path(snakemake.output.variant_diff_tsv),
        out_variant_metrics_tsv=Path(snakemake.output.variant_metrics_tsv),
    )
