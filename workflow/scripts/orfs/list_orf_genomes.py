"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_genome_ingest_status_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def write_orf_genomes(ingest_status_tsv: Path, out_txt: Path) -> None:
    ingest_status = pd.read_csv(ingest_status_tsv, sep="\t", keep_default_na=False)
    validate_genome_ingest_status_tsv(ingest_status)
    ok_rows = ingest_status[ingest_status["status"].astype(str) == "ok"].copy()
    genome_ids = sorted(ok_rows["genome_id"].astype(str).unique().tolist())
    if not genome_ids:
        raise ValueError("No successful genome_id values found in ingest_status.tsv")
    out_txt.parent.mkdir(parents=True, exist_ok=True)
    out_txt.write_text("\n".join(genome_ids) + "\n", encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    write_orf_genomes(
        ingest_status_tsv=Path(str(snakemake.input.ingest_status_tsv)),
        out_txt=Path(str(snakemake.output.genome_ids_txt)),
    )
