"""
License: MIT
Author: Magnus Ohle
"""

import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
from workflow.contracts.json_contracts import validate_qc_report
from workflow.contracts.tsv import (
    validate_conservation_metrics_tsv,
    validate_retrieved_orfs_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _normalize_optional(path: Any) -> Path | None:
    if not path:
        return None
    if isinstance(path, (list, tuple)):
        if not path:
            return None
        return Path(str(path[0]))
    return Path(str(path))


def build_report(
    ranked_tsv: Path,
    out_summary_tsv: Path,
    out_summary_html: Path,
    top_n: int,
    conservation_tsv: Path | None = None,
    qc_json: Path | None = None,
) -> None:
    ranked = pd.read_csv(ranked_tsv, sep="\t").sort_values(
        ["genome_id", "orf_retrieval_rank_within_genome", "orf_id"], kind="mergesort"
    )
    validate_retrieved_orfs_tsv(
        ranked[
            [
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
            ]
        ]
    )
    if int(top_n) > 0:
        ranked = ranked.head(int(top_n))

    summary = ranked.copy()

    if conservation_tsv and conservation_tsv.exists():
        conservation = pd.read_csv(conservation_tsv, sep="\t")
        validate_conservation_metrics_tsv(
            conservation[
                [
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
                ]
            ]
        )
        keep = [
            column
            for column in [
                "orf_id",
                "observed_recurrence",
                "observed_identity",
                "p_value",
                "z_score",
                "reference_family_identity_score",
                "reference_family_identity_baseline_mean",
                "reference_family_identity_baseline_std",
                "reference_family_identity_z",
                "reference_family_null_z_baseline_mean",
                "reference_family_null_z_baseline_std",
                "reference_family_null_z_relative",
            ]
            if column in conservation.columns
        ]
        if keep:
            summary = summary.merge(conservation[keep], on="orf_id", how="left")

    qc = None
    if qc_json and qc_json.exists():
        qc = json.loads(qc_json.read_text(encoding="utf-8"))
        if isinstance(qc, dict):
            validate_qc_report(qc)

    out_summary_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_summary_html.parent.mkdir(parents=True, exist_ok=True)

    summary.to_csv(out_summary_tsv, sep="\t", index=False)

    title = "LabRotation-2026 Pipeline Report"
    qc_banner = ""
    if isinstance(qc, dict):
        ok = bool(qc.get("ok", False))
        status = "PASS" if ok else "FAIL"
        failures = qc.get("failures", [])
        failure_html = ""
        if failures:
            failure_items = "".join(f"<li>{str(item)}</li>" for item in failures)
            failure_html = f"<ul>{failure_items}</ul>"
        qc_banner = (
            f"<section><h2>QC Status: {status}</h2>"
            f"<p>run_id: {qc.get('run_id')}</p>"
            f"<p>config_hash: {qc.get('config_hash')}</p>"
            f"{failure_html}</section>"
        )

    table_html = summary.to_html(index=False, border=0)
    html = (
        "<!doctype html><html><head><meta charset='utf-8'>"
        f"<title>{title}</title>"
        "<style>body{font-family:Arial,sans-serif;padding:24px;}"
        "table{border-collapse:collapse;}th,td{border:1px solid #ccc;padding:6px 10px;font-size:12px;}"
        "h1,h2{margin:0 0 12px 0;}section{margin-bottom:16px;}</style></head><body>"
        f"<h1>{title}</h1>"
        f"<section><p>Rows: {len(summary)}</p></section>"
        f"{qc_banner}"
        f"<section><h2>Top Retrieved ORFs</h2>{table_html}</section>"
        "</body></html>"
    )
    out_summary_html.write_text(html, encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_report(
        Path(snakemake.input.ranked_tsv),
        Path(snakemake.output.summary_tsv),
        Path(snakemake.output.summary_html),
        int(snakemake.params.top_n),
        conservation_tsv=_normalize_optional(
            getattr(snakemake.input, "conservation_tsv", None)
        ),
        qc_json=_normalize_optional(getattr(snakemake.input, "qc_json", None)),
    )
