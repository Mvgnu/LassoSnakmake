"""
License: MIT
Author: Magnus Ohle
"""

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import (
    validate_genotyping_bench_report,
    validate_genotyping_report,
    validate_run_manifest,
)


def emit_bench_report(
    manifest_json: Path,
    authoritative_report_json: Path,
    baseline_report_json: Path,
    variant_diff_tsv: Path,
    variant_metrics_tsv: Path,
    out_report_json: Path,
) -> None:
    manifest = json.loads(manifest_json.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)

    authoritative_report = json.loads(
        authoritative_report_json.read_text(encoding="utf-8")
    )
    baseline_report = json.loads(baseline_report_json.read_text(encoding="utf-8"))
    validate_genotyping_report(authoritative_report)
    validate_genotyping_report(baseline_report)

    variant_diff = pd.read_csv(variant_diff_tsv, sep="\t")
    variant_metrics = pd.read_csv(variant_metrics_tsv, sep="\t")
    metric_map = {
        str(row.metric_name): float(row.metric_value)
        for row in variant_metrics.itertuples(index=False)
    }

    top_diffs: list[dict[str, object]] = []
    if not variant_diff.empty:
        ranked = variant_diff.copy()
        ranked["severity_rank"] = ranked["diff_tag"].map(
            {
                "only_in_authoritative": 1,
                "only_in_baseline": 1,
                "state_disagree": 2,
                "filter_disagree": 2,
            }
        )
        ranked = ranked.sort_values(
            [
                "severity_rank",
                "sample_id",
                "contig_id",
                "pos0",
                "ref",
                "alt",
                "diff_tag",
            ],
            ascending=[False, True, True, True, True, True, True],
            kind="mergesort",
        )
        for row in ranked.head(50).itertuples(index=False):
            top_diffs.append(
                {
                    "sample_id": str(row.sample_id),
                    "contig_id": str(row.contig_id),
                    "pos0": int(row.pos0),
                    "ref": str(row.ref),
                    "alt": str(row.alt),
                    "diff_tag": str(row.diff_tag),
                    "authoritative_call_state": None
                    if pd.isna(row.authoritative_call_state)
                    else str(row.authoritative_call_state),
                    "baseline_call_state": None
                    if pd.isna(row.baseline_call_state)
                    else str(row.baseline_call_state),
                }
            )

    report = {
        "run_id": str(manifest["run_id"]),
        "reference_id": str(authoritative_report["reference_id"]),
        "config_hash_authoritative": str(authoritative_report["config_hash"]),
        "config_hash_baseline": str(baseline_report["config_hash"]),
        "variant_metrics": metric_map,
        "consensus_metrics": None,
        "proteome_metrics": None,
        "top_diffs": top_diffs,
    }
    validate_genotyping_bench_report(report)

    out_report_json.parent.mkdir(parents=True, exist_ok=True)
    out_report_json.write_text(
        json.dumps(report, indent=2, sort_keys=True), encoding="utf-8"
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    emit_bench_report(
        manifest_json=Path(snakemake.input.manifest_json),
        authoritative_report_json=Path(snakemake.input.authoritative_report_json),
        baseline_report_json=Path(snakemake.input.baseline_report_json),
        variant_diff_tsv=Path(snakemake.input.variant_diff_tsv),
        variant_metrics_tsv=Path(snakemake.input.variant_metrics_tsv),
        out_report_json=Path(snakemake.output.report_json),
    )
