"""
License: MIT
Author: Magnus Ohle
"""

import logging
import sys
from importlib import import_module
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import (
    STRUCTURAL_CANDIDATE_COLUMNS,
    build_contig_lookup,
    canonical_frame,
)
from workflow.scripts.genotyping.common import ensure_parent, write_tsv


def _load_pyrodigal():
    return import_module("pyrodigal")


def _training_file_path(value: object) -> Path | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return Path(text)


def call_cds_pyrodigal(
    normalized_sources_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    *,
    enabled: bool,
    mode: str,
    pyrodigal_mode: str,
    translation_table: str | int,
    min_gene_nt: int,
    mask_unknown_regions: bool,
    closed_ends: bool,
    training_file: Path | None,
    default_translation_table: int,
    structure_rank: int,
    annotation_rank: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if not enabled or str(mode).strip() == "import_only":
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return

    pd.read_csv(normalized_sources_tsv, sep="\t")
    contigs, _ = build_contig_lookup(contigs_fna)
    if not contigs:
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return

    pyrodigal = _load_pyrodigal()
    rows: list[dict[str, object]] = []
    meta_mode = str(pyrodigal_mode).strip() == "meta"
    logging.info(
        "Calling CDS with Pyrodigal in %s mode over %d contigs",
        pyrodigal_mode,
        len(contigs),
    )

    if meta_mode:
        finder = pyrodigal.GeneFinder(
            meta=True,
            closed=bool(closed_ends),
            mask=bool(mask_unknown_regions),
            min_gene=int(min_gene_nt),
        )
    else:
        finder = pyrodigal.GeneFinder(
            closed=bool(closed_ends),
            mask=bool(mask_unknown_regions),
            min_gene=int(min_gene_nt),
        )
        training = None
        if training_file is not None and training_file.exists():
            with training_file.open("rb") as handle:
                training = pyrodigal.TrainingInfo.load(handle)
            finder = pyrodigal.GeneFinder(
                training_info=training,
                closed=bool(closed_ends),
                mask=bool(mask_unknown_regions),
                min_gene=int(min_gene_nt),
            )
            logging.info("Loaded Pyrodigal training info from %s", training_file)
        else:
            training_table = (
                int(default_translation_table)
                if str(translation_table).strip().lower() == "auto"
                else int(translation_table)
            )
            seqs = list(contigs.values())
            training = finder.train(
                seqs[0], *seqs[1:], translation_table=training_table
            )
            logging.info(
                "Trained Pyrodigal on %d contigs using translation table %d",
                len(seqs),
                training_table,
            )
            if training_file is not None:
                ensure_parent(training_file)
                with training_file.open("wb") as handle:
                    training.dump(handle)
                logging.info("Persisted Pyrodigal training info to %s", training_file)

    for contig_id, sequence in sorted(contigs.items()):
        genome_id = contig_id.split("::", 1)[0] if "::" in contig_id else contig_id
        record_id = contig_id.split("::", 1)[1] if "::" in contig_id else contig_id
        genes = finder.find_genes(sequence)
        for idx, gene in enumerate(genes, start=1):
            gene_strand = "-" if int(gene.strand) < 0 else "+"
            start0 = int(gene.begin) - 1
            end0 = int(gene.end)
            gene_tt = int(
                getattr(
                    gene,
                    "translation_table",
                    getattr(
                        genes.training_info,
                        "translation_table",
                        default_translation_table,
                    ),
                )
            )
            notes = [
                "imported_from=pyrodigal_call",
                f"pyrodigal_score={float(getattr(gene, 'score', 0.0)):.4f}",
            ]
            confidence = getattr(gene, "confidence", None)
            if callable(confidence):
                try:
                    notes.append(f"pyrodigal_confidence={float(confidence()):.2f}")
                except (TypeError, ValueError):
                    pass
            start_type = str(getattr(gene, "start_type", "") or "")
            if start_type:
                notes.append(f"pyrodigal_start_type={start_type}")
            rows.append(
                {
                    "source_id": "pyrodigal_call",
                    "source_kind": "structural_caller",
                    "structure_source": "pyrodigal",
                    "structure_rank": int(structure_rank),
                    "annotation_source": "pyrodigal",
                    "annotation_rank": int(annotation_rank),
                    "genome_id": genome_id,
                    "contig_id": contig_id,
                    "record_id": record_id,
                    "source_cds_id": f"{record_id}_pyrodigal_{idx}",
                    "start0": start0,
                    "end0": end0,
                    "strand": gene_strand,
                    "frame": canonical_frame(start0, end0, gene_strand),
                    "translation_table": gene_tt,
                    "is_partial_5p": bool(getattr(gene, "partial_begin", False)),
                    "is_partial_3p": bool(getattr(gene, "partial_end", False)),
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "family_id": "",
                    "notes": ";".join(notes),
                }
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

    call_cds_pyrodigal(
        normalized_sources_tsv=Path(snakemake.input.normalized_sources_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        enabled=bool(snakemake.params.enabled),
        mode=str(snakemake.params.mode),
        pyrodigal_mode=str(snakemake.params.pyrodigal_mode),
        translation_table=snakemake.params.translation_table,
        min_gene_nt=int(snakemake.params.min_gene_nt),
        mask_unknown_regions=bool(snakemake.params.mask_unknown_regions),
        closed_ends=bool(snakemake.params.closed_ends),
        training_file=_training_file_path(snakemake.params.training_file),
        default_translation_table=int(snakemake.params.default_translation_table),
        structure_rank=int(snakemake.params.structure_rank),
        annotation_rank=int(snakemake.params.annotation_rank),
    )
