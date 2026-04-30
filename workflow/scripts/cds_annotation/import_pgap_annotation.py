"""
License: MIT
Author: Magnus Ohle
"""

import logging
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import STRUCTURAL_CANDIDATE_COLUMNS
from workflow.scripts.cds_annotation.import_structural_genbank import (
    import_structural_genbank,
)
from workflow.scripts.cds_annotation.import_structural_gff3 import (
    import_structural_gff3,
)
from workflow.scripts.genotyping.common import write_tsv

NORMALIZED_SOURCE_COLUMNS = [
    "source_id",
    "source_kind",
    "path",
    "format",
    "scope",
    "structure_source",
    "structure_rank",
    "annotation_source",
    "annotation_rank",
]


def _optional_path(value: object) -> Path | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return Path(text)


def import_pgap_annotation(
    contigs_fna: Path,
    out_tsv: Path,
    *,
    enabled: bool,
    pgap_gbk: Path | None,
    pgap_gff3: Path | None,
    genetic_table: int,
    structure_rank: int,
    annotation_rank: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if not enabled:
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return

    source_rows: list[dict[str, object]] = []
    if pgap_gbk is not None:
        resolved = pgap_gbk.expanduser().resolve()
        if not resolved.exists():
            raise FileNotFoundError(
                f"Configured PGAP GenBank import does not exist: {resolved}"
            )
        source_rows.append(
            {
                "source_id": "pgap_import_gbk",
                "source_kind": "pgap_annotation",
                "path": str(resolved),
                "format": "gbk",
                "scope": "reference",
                "structure_source": "pgap_import",
                "structure_rank": int(structure_rank),
                "annotation_source": "pgap_import",
                "annotation_rank": int(annotation_rank),
            }
        )
    if pgap_gff3 is not None:
        resolved = pgap_gff3.expanduser().resolve()
        if not resolved.exists():
            raise FileNotFoundError(
                f"Configured PGAP GFF3 import does not exist: {resolved}"
            )
        source_rows.append(
            {
                "source_id": "pgap_import_gff3",
                "source_kind": "pgap_annotation",
                "path": str(resolved),
                "format": "gff3",
                "scope": "reference",
                "structure_source": "pgap_import",
                "structure_rank": int(structure_rank),
                "annotation_source": "pgap_import",
                "annotation_rank": int(annotation_rank),
            }
        )

    if not source_rows:
        logging.info("PGAP import enabled, but no PGAP GBK/GFF3 source was configured")
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return

    with tempfile.TemporaryDirectory(prefix="pgap_import_") as tmp_dir_str:
        tmp_dir = Path(tmp_dir_str)
        normalized_sources_tsv = tmp_dir / "normalized_sources.tsv"
        gbk_out = tmp_dir / "pgap.gbk.tsv"
        gff3_out = tmp_dir / "pgap.gff3.tsv"

        pd.DataFrame(source_rows, columns=NORMALIZED_SOURCE_COLUMNS).to_csv(
            normalized_sources_tsv,
            sep="\t",
            index=False,
        )

        import_structural_genbank(
            normalized_sources_tsv=normalized_sources_tsv,
            contigs_fna=contigs_fna,
            out_tsv=gbk_out,
            genetic_table=int(genetic_table),
        )
        import_structural_gff3(
            normalized_sources_tsv=normalized_sources_tsv,
            contigs_fna=contigs_fna,
            out_tsv=gff3_out,
            genetic_table=int(genetic_table),
        )

        frames: list[pd.DataFrame] = []
        for path in [gbk_out, gff3_out]:
            frame = pd.read_csv(path, sep="\t")
            if not frame.empty:
                frames.append(frame)

        if not frames:
            write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
            return

        merged = pd.concat(frames, ignore_index=True)
        merged = (
            merged[STRUCTURAL_CANDIDATE_COLUMNS]
            .sort_values(
                ["contig_id", "strand", "start0", "end0", "source_id", "source_cds_id"],
                kind="mergesort",
            )
            .reset_index(drop=True)
        )
        logging.info("Imported %d PGAP CDS candidates", len(merged))
        write_tsv(merged, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    import_pgap_annotation(
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        enabled=bool(snakemake.params.enabled),
        pgap_gbk=_optional_path(snakemake.params.pgap_gbk),
        pgap_gff3=_optional_path(snakemake.params.pgap_gff3),
        genetic_table=int(snakemake.params.genetic_table),
        structure_rank=int(snakemake.params.structure_rank),
        annotation_rank=int(snakemake.params.annotation_rank),
    )
