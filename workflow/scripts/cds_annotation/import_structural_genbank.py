"""
License: MIT
Author: Magnus Ohle
"""

import logging
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqFeature import AfterPosition, BeforePosition

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import (
    STRUCTURAL_CANDIDATE_COLUMNS,
    build_contig_lookup,
    canonical_frame,
)
from workflow.scripts.genotyping.common import write_tsv


def _extract_partial_flags(feature, strand: str) -> tuple[bool, bool]:
    partial_left = isinstance(feature.location.start, BeforePosition)
    partial_right = isinstance(feature.location.end, AfterPosition)
    if strand == "+":
        return partial_left, partial_right
    return partial_right, partial_left


def import_structural_genbank(
    normalized_sources_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    *,
    genetic_table: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    sources = pd.read_csv(normalized_sources_tsv, sep="\t")
    gbk_sources = sources[sources["format"].astype(str).str.lower() == "gbk"].copy()
    _, aliases = build_contig_lookup(contigs_fna)
    rows: list[dict[str, object]] = []

    for source in gbk_sources.itertuples(index=False):
        source_path = Path(str(source.path))
        logging.info("Importing GenBank structural annotation from %s", source_path)
        imported_n = 0
        skipped_n = 0
        for record in SeqIO.parse(str(source_path), "genbank"):
            record_id = str(record.id)
            contig_id = aliases.get(record_id)
            if contig_id is None:
                logging.warning(
                    "Skipping GenBank record %s from source %s because it is missing from contigs FASTA",
                    record_id,
                    source.source_id,
                )
                skipped_n += 1
                continue
            genome_id = contig_id.split("::", 1)[0] if "::" in contig_id else record_id
            for idx, feature in enumerate(record.features):
                if str(feature.type) != "CDS":
                    continue
                try:
                    strand = "-" if int(feature.location.strand or 1) < 0 else "+"
                    qualifiers = feature.qualifiers
                    protein_id = str(qualifiers.get("protein_id", [""])[0])
                    locus_tag = str(qualifiers.get("locus_tag", [""])[0])
                    gene_symbol = str(qualifiers.get("gene", [""])[0])
                    product = str(qualifiers.get("product", [""])[0])
                    codon_start = int(qualifiers.get("codon_start", [1])[0])
                    translation_table = int(
                        qualifiers.get("transl_table", [genetic_table])[0]
                    )
                    is_partial_5p, is_partial_3p = _extract_partial_flags(
                        feature, strand
                    )
                    notes = [f"imported_from={source.source_id}"]
                    if codon_start != 1:
                        notes.append(f"genbank_codon_start={codon_start}")
                    rows.append(
                        {
                            "source_id": str(source.source_id),
                            "source_kind": str(source.source_kind),
                            "structure_source": str(source.structure_source),
                            "structure_rank": int(source.structure_rank),
                            "annotation_source": str(source.annotation_source),
                            "annotation_rank": int(source.annotation_rank),
                            "genome_id": genome_id,
                            "contig_id": contig_id,
                            "record_id": record_id,
                            "source_cds_id": protein_id
                            or locus_tag
                            or f"{record_id}_cds_{idx + 1}",
                            "start0": int(feature.location.start),
                            "end0": int(feature.location.end),
                            "strand": strand,
                            "frame": canonical_frame(
                                int(feature.location.start),
                                int(feature.location.end),
                                strand,
                            ),
                            "translation_table": translation_table,
                            "is_partial_5p": bool(is_partial_5p),
                            "is_partial_3p": bool(is_partial_3p),
                            "gene_id": locus_tag or protein_id or "",
                            "gene_symbol": gene_symbol,
                            "product": product,
                            "family_id": "",
                            "notes": ";".join(notes),
                        }
                    )
                    imported_n += 1
                except (ValueError, TypeError, IndexError) as exc:
                    skipped_n += 1
                    logging.warning(
                        "Skipping GenBank CDS source=%s record=%s feature_idx=%d: %s",
                        source.source_id,
                        record_id,
                        idx,
                        exc,
                    )
        logging.info(
            "Imported %d CDS rows from GenBank source %s; skipped %d problematic rows",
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

    import_structural_genbank(
        normalized_sources_tsv=Path(snakemake.input.normalized_sources_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        genetic_table=int(snakemake.params.genetic_table),
    )
