"""
License: MIT
Author: Magnus Ohle
"""

import logging
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_cds_features_tsv
from workflow.scripts.cds_annotation.common import (
    STRUCTURAL_CANDIDATE_COLUMNS,
    build_contig_lookup,
    text_or_empty,
)
from workflow.scripts.genotyping.common import write_tsv


def import_structural_tsv(
    normalized_sources_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    *,
    genetic_table: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    sources = pd.read_csv(normalized_sources_tsv, sep="\t")
    tsv_sources = sources[sources["format"].astype(str).str.lower() == "tsv"].copy()
    contigs, _ = build_contig_lookup(contigs_fna)
    rows: list[dict[str, object]] = []

    for source in tsv_sources.itertuples(index=False):
        source_path = Path(str(source.path))
        logging.info("Importing TSV structural annotation from %s", source_path)
        table = pd.read_csv(source_path, sep="\t")
        if table.empty:
            logging.info("TSV source %s is empty", source_path)
            continue
        validate_cds_features_tsv(table)
        imported_n = 0
        skipped_n = 0
        for row in table.itertuples(index=False):
            try:
                contig_id = str(row.contig_id)
                if contig_id not in contigs:
                    raise ValueError(
                        f"contig_id '{contig_id}' missing from contigs FASTA"
                    )
                rows.append(
                    {
                        "source_id": str(source.source_id),
                        "source_kind": str(source.source_kind),
                        "structure_source": str(source.structure_source),
                        "structure_rank": int(source.structure_rank),
                        "annotation_source": str(source.annotation_source),
                        "annotation_rank": int(source.annotation_rank),
                        "genome_id": str(row.genome_id),
                        "contig_id": contig_id,
                        "record_id": str(row.record_id),
                        "source_cds_id": str(row.cds_id),
                        "start0": int(row.nt_start_cds),
                        "end0": int(row.nt_end_cds),
                        "strand": str(row.strand),
                        "frame": int(row.frame),
                        "translation_table": int(genetic_table),
                        "is_partial_5p": False,
                        "is_partial_3p": False,
                        "gene_id": text_or_empty(row.locus_tag)
                        or text_or_empty(row.protein_id),
                        "gene_symbol": text_or_empty(row.gene),
                        "product": "",
                        "family_id": "",
                        "notes": f"imported_from={source.source_id}",
                    }
                )
                imported_n += 1
            except (ValueError, TypeError) as exc:
                skipped_n += 1
                logging.warning(
                    "Skipping TSV CDS row source=%s cds_id=%s: %s",
                    source.source_id,
                    getattr(row, "cds_id", ""),
                    exc,
                )
        logging.info(
            "Imported %d CDS rows from TSV source %s; skipped %d problematic rows",
            imported_n,
            source.source_id,
            skipped_n,
        )

    frame = pd.DataFrame(rows, columns=STRUCTURAL_CANDIDATE_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(
            ["contig_id", "strand", "start0", "end0", "source_id", "source_cds_id"],
            kind="mergesort",
        ).reset_index(drop=True)
    write_tsv(frame, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    import_structural_tsv(
        normalized_sources_tsv=Path(snakemake.input.normalized_sources_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        genetic_table=int(snakemake.params.genetic_table),
    )
