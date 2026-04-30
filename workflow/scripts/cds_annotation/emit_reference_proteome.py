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
    validate_cds_reference_proteome_tsv,
)
from workflow.scripts.genotyping.common import ensure_parent, write_tsv
from workflow.scripts.utils.sequence_io import write_fasta_entries

OUTPUT_COLUMNS = [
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
]


def emit_reference_proteome(
    cds_catalog_tsv: Path,
    out_faa: Path,
    out_tsv: Path,
) -> None:
    ensure_parent(out_faa)
    catalog = pd.read_csv(
        cds_catalog_tsv, sep="\t", usecols=lambda col: col in OUTPUT_COLUMNS
    )
    if catalog.empty:
        write_tsv(pd.DataFrame(columns=OUTPUT_COLUMNS), out_tsv)
        write_fasta_entries([], out_faa)
        return

    missing = [column for column in OUTPUT_COLUMNS if column not in catalog.columns]
    if missing:
        raise ValueError(
            f"cds.catalog.tsv missing proteome emission columns: {missing}"
        )

    proteome = catalog[OUTPUT_COLUMNS].copy()
    proteome = proteome.sort_values(["cds_id"], kind="mergesort").reset_index(drop=True)
    validate_cds_reference_proteome_tsv(proteome)
    write_tsv(proteome, out_tsv)

    entries = []
    for row in proteome.itertuples(index=False):
        description = " ".join(
            value
            for value in [
                f"gene_id={row.gene_id}" if str(row.gene_id) else "",
                f"gene_symbol={row.gene_symbol}" if str(row.gene_symbol) else "",
                f"product={row.product}" if str(row.product) else "",
            ]
            if value
        )
        entries.append((str(row.cds_id), str(row.aa_sequence), description))
    write_fasta_entries(entries, out_faa)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    emit_reference_proteome(
        cds_catalog_tsv=Path(snakemake.input.cds_catalog_tsv),
        out_faa=Path(snakemake.output.proteome_faa),
        out_tsv=Path(snakemake.output.proteome_tsv),
    )
