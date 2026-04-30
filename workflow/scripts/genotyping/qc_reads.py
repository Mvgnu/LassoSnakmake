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

from workflow.contracts.tsv import validate_genotyping_samples_tsv
from workflow.scripts.genotyping.common import require_binary, run_checked, write_tsv


def _float_or_zero(value: object) -> float:
    try:
        return float(value)
    except Exception:
        return 0.0


def run_fastp_for_samples(
    normalized_tsv: Path,
    out_filtered_tsv: Path,
    out_raw_qc_tsv: Path,
    fastp_bin: str,
    threads: int,
) -> None:
    fastp = require_binary(fastp_bin)
    samples = pd.read_csv(normalized_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    filtered_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []

    for row in samples.itertuples(index=False):
        sample_id = str(row.sample_id)
        r1 = Path(str(row.fastq_r1))
        r2 = Path(str(row.fastq_r2))
        if not r1.exists() or not r2.exists():
            raise FileNotFoundError(
                f"FASTQ pair missing for sample '{sample_id}': {r1}, {r2}"
            )

        fastq_dir = out_filtered_tsv.parent / "fastq"
        raw_qc_dir = out_raw_qc_tsv.parent / "raw"
        fastq_dir.mkdir(parents=True, exist_ok=True)
        raw_qc_dir.mkdir(parents=True, exist_ok=True)

        out_r1 = fastq_dir / f"{sample_id}.R1.filtered.fastq.gz"
        out_r2 = fastq_dir / f"{sample_id}.R2.filtered.fastq.gz"
        out_json = raw_qc_dir / f"{sample_id}.fastp.json"
        out_html = raw_qc_dir / f"{sample_id}.fastp.html"

        cmd = [
            fastp,
            "-i",
            str(r1),
            "-I",
            str(r2),
            "-o",
            str(out_r1),
            "-O",
            str(out_r2),
            "-w",
            str(max(1, int(threads))),
            "-j",
            str(out_json),
            "-h",
            str(out_html),
        ]
        run_checked(cmd)

        payload = json.loads(out_json.read_text(encoding="utf-8"))
        summary = payload.get("summary", {}) if isinstance(payload, dict) else {}
        before = (
            summary.get("before_filtering", {}) if isinstance(summary, dict) else {}
        )
        after = summary.get("after_filtering", {}) if isinstance(summary, dict) else {}
        adapter = (
            payload.get("adapter_cutting", {}) if isinstance(payload, dict) else {}
        )

        filtered_rows.append(
            {
                "sample_id": sample_id,
                "fastq_r1": str(out_r1),
                "fastq_r2": str(out_r2),
            }
        )
        qc_rows.append(
            {
                "sample_id": sample_id,
                "input_reads": int(before.get("total_reads", 0)),
                "output_reads": int(after.get("total_reads", 0)),
                "input_bases": int(before.get("total_bases", 0)),
                "output_bases": int(after.get("total_bases", 0)),
                "q30_rate_after": _float_or_zero(after.get("q30_rate", 0.0)),
                "pct_adapter": _float_or_zero(
                    adapter.get("adapter_trimmed_reads", 0.0)
                ),
                "fastp_json": str(out_json),
                "fastp_html": str(out_html),
            }
        )

    filtered_df = pd.DataFrame(filtered_rows).sort_values(
        ["sample_id"], kind="mergesort"
    )
    validate_genotyping_samples_tsv(filtered_df[["sample_id", "fastq_r1", "fastq_r2"]])
    qc_df = pd.DataFrame(qc_rows).sort_values(["sample_id"], kind="mergesort")

    write_tsv(filtered_df, out_filtered_tsv)
    write_tsv(qc_df, out_raw_qc_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    run_fastp_for_samples(
        normalized_tsv=Path(snakemake.input.normalized_tsv),
        out_filtered_tsv=Path(snakemake.output.filtered_tsv),
        out_raw_qc_tsv=Path(snakemake.output.raw_qc_tsv),
        fastp_bin=str(snakemake.params.fastp_bin),
        threads=int(snakemake.params.threads),
    )
