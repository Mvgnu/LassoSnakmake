"""
License: MIT
Author: Magnus Ohle
"""

import logging
import sys
from pathlib import Path
from urllib.parse import unquote

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import (
    STRUCTURAL_CANDIDATE_COLUMNS,
    build_contig_lookup,
    canonical_frame,
)
from workflow.scripts.genotyping.common import write_tsv


def _parse_attributes(raw: str) -> dict[str, str]:
    values: dict[str, str] = {}
    for chunk in str(raw).strip().split(";"):
        token = chunk.strip()
        if not token:
            continue
        if "=" in token:
            key, value = token.split("=", 1)
        elif " " in token:
            key, value = token.split(" ", 1)
        else:
            key, value = token, ""
        values[unquote(key.strip())] = unquote(value.strip().strip('"'))
    return values


def _attribute_bool(attributes: dict[str, str], *keys: str) -> bool:
    for key in keys:
        value = attributes.get(key)
        if value is None:
            continue
        if str(value).strip().lower() in {"1", "true", "yes"}:
            return True
    return False


def _attribute_text(attributes: dict[str, str], *keys: str) -> str:
    for key in keys:
        value = attributes.get(key)
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def _translation_table(attributes: dict[str, str], default_table: int) -> int:
    for key in ["transl_table", "translation_table", "genetic_code"]:
        value = attributes.get(key)
        if value is None or str(value).strip() == "":
            continue
        return int(value)
    return int(default_table)


def import_structural_gff3(
    normalized_sources_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    *,
    genetic_table: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    sources = pd.read_csv(normalized_sources_tsv, sep="\t")
    gff3_sources = sources[sources["format"].astype(str).str.lower() == "gff3"].copy()
    _, aliases = build_contig_lookup(contigs_fna)
    rows: list[dict[str, object]] = []
    for source in gff3_sources.itertuples(index=False):
        source_path = Path(str(source.path))
        logging.info("Importing GFF3 structural annotation from %s", source_path)
        imported_n = 0
        skipped_n = 0
        with source_path.open("r", encoding="utf-8") as handle:
            for line_no, raw in enumerate(handle, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) != 9:
                    skipped_n += 1
                    logging.warning(
                        "Skipping malformed GFF3 row source=%s line=%d: expected 9 columns",
                        source.source_id,
                        line_no,
                    )
                    continue
                seqid, _, feature_type, start, end, _, strand, phase, attributes_raw = (
                    parts
                )
                if str(feature_type) != "CDS":
                    continue
                contig_id = aliases.get(str(seqid))
                if contig_id is None:
                    skipped_n += 1
                    logging.warning(
                        "Skipping GFF3 CDS source=%s line=%d because seqid %s is missing from contigs FASTA",
                        source.source_id,
                        line_no,
                        seqid,
                    )
                    continue
                try:
                    attributes = _parse_attributes(attributes_raw)
                    genome_id = (
                        contig_id.split("::", 1)[0] if "::" in contig_id else str(seqid)
                    )
                    gff_phase = 0 if phase in {"", "."} else int(phase)
                    start0 = int(start) - 1
                    end0 = int(end)
                    if start0 < 0 or end0 <= start0:
                        raise ValueError(f"invalid interval start={start} end={end}")
                    notes = [f"imported_from={source.source_id}"]
                    if phase not in {"", "."}:
                        notes.append(f"gff_phase={gff_phase}")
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
                            "record_id": str(seqid),
                            "source_cds_id": _attribute_text(
                                attributes,
                                "protein_id",
                                "locus_tag",
                                "ID",
                                "Parent",
                            )
                            or f"{seqid}_cds_{line_no}",
                            "start0": start0,
                            "end0": end0,
                            "strand": str(strand),
                            "frame": canonical_frame(start0, end0, str(strand)),
                            "translation_table": _translation_table(
                                attributes, int(genetic_table)
                            ),
                            "is_partial_5p": _attribute_bool(
                                attributes,
                                "partial",
                                "five_prime_partial",
                                "partial5",
                            )
                            or ("start_range" in attributes),
                            "is_partial_3p": _attribute_bool(
                                attributes,
                                "partial",
                                "three_prime_partial",
                                "partial3",
                            )
                            or ("end_range" in attributes),
                            "gene_id": _attribute_text(
                                attributes,
                                "locus_tag",
                                "protein_id",
                                "ID",
                                "Parent",
                            ),
                            "gene_symbol": _attribute_text(attributes, "gene", "Name"),
                            "product": _attribute_text(attributes, "product"),
                            "family_id": _attribute_text(
                                attributes, "family_id", "family", "orthogroup"
                            ),
                            "notes": ";".join(notes),
                        }
                    )
                    imported_n += 1
                except (ValueError, TypeError) as exc:
                    skipped_n += 1
                    logging.warning(
                        "Skipping GFF3 CDS source=%s line=%d: %s",
                        source.source_id,
                        line_no,
                        exc,
                    )
        logging.info(
            "Imported %d CDS rows from GFF3 source %s; skipped %d problematic rows",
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

    import_structural_gff3(
        normalized_sources_tsv=Path(snakemake.input.normalized_sources_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        genetic_table=int(snakemake.params.genetic_table),
    )
