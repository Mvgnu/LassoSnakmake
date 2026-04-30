"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_contigs_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def write_scoring_genomes(contigs_tsv: Path, out_txt: Path) -> None:
    contigs = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs)
    genome_ids = sorted(set(contigs["genome_id"].astype(str).tolist()))
    if not genome_ids:
        raise ValueError("No genome_id values found in contigs.tsv")
    out_txt.parent.mkdir(parents=True, exist_ok=True)
    out_txt.write_text("\n".join(genome_ids) + "\n", encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    write_scoring_genomes(
        contigs_tsv=Path(str(snakemake.input.contigs_tsv)),
        out_txt=Path(str(snakemake.output.genome_ids_txt)),
    )
