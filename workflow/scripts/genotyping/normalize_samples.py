from __future__ import annotations

from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_genotyping_samples_tsv
from workflow.scripts.genotyping.common import write_tsv


REQUIRED_COLUMNS = ("sample_id", "fastq_r1", "fastq_r2")


def normalize_samples(samples_tsv: Path, out_tsv: Path) -> None:
    df = pd.read_csv(samples_tsv, sep="\t")
    missing = [column for column in REQUIRED_COLUMNS if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required sample columns: {missing}")

    out = df.copy()
    for column in REQUIRED_COLUMNS:
        out[column] = out[column].astype(str).str.strip()
    out = out[(out["sample_id"] != "") & (out["fastq_r1"] != "") & (out["fastq_r2"] != "")]
    if out["sample_id"].duplicated().any():
        raise ValueError("sample_id values must be unique in genotyping sample manifest")
    out = out.sort_values(["sample_id"], kind="mergesort")

    validate_genotyping_samples_tsv(out[["sample_id", "fastq_r1", "fastq_r2"]])
    write_tsv(out, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    normalize_samples(
        samples_tsv=Path(snakemake.input.samples_tsv),
        out_tsv=Path(snakemake.output.normalized_tsv),
    )
