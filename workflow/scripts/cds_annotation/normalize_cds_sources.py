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

from workflow.scripts.genotyping.common import write_tsv

OUTPUT_COLUMNS = [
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


def _rank_map(values: list[str]) -> dict[str, int]:
    return {str(value): idx + 1 for idx, value in enumerate(values)}


def normalize_cds_sources(
    ingest_cds_tsv: Path,
    out_tsv: Path,
    *,
    mode: str,
    imported_gbk: Path | None,
    imported_gff3: Path | None,
    imported_cds_tsv: Path | None,
    reference_gbk: Path | None,
    structure_precedence: list[str],
    annotation_precedence: list[str],
) -> None:
    structure_ranks = _rank_map(structure_precedence)
    annotation_ranks = _rank_map(annotation_precedence)
    rows: list[dict[str, object]] = []
    seen_paths: set[Path] = set()

    def add_source(
        source_id: str,
        source_kind: str,
        path: Path | None,
        fmt: str,
        structure_source: str,
        annotation_source: str,
    ) -> None:
        if path is None:
            return
        resolved = path.expanduser().resolve()
        if resolved in seen_paths:
            return
        if not resolved.exists():
            raise FileNotFoundError(f"Configured CDS source does not exist: {resolved}")
        seen_paths.add(resolved)
        rows.append(
            {
                "source_id": source_id,
                "source_kind": source_kind,
                "path": str(resolved),
                "format": fmt,
                "scope": "reference",
                "structure_source": structure_source,
                "structure_rank": int(
                    structure_ranks.get(structure_source, len(structure_ranks) + 100)
                ),
                "annotation_source": annotation_source,
                "annotation_rank": int(
                    annotation_ranks.get(annotation_source, len(annotation_ranks) + 100)
                ),
            }
        )

    normalized_mode = str(mode).strip()
    if normalized_mode not in {"import_only", "call_only", "hybrid"}:
        raise ValueError(f"Unsupported cds_annotation mode: {normalized_mode}")

    if normalized_mode in {"import_only", "hybrid"}:
        add_source(
            "imported_cds_tsv",
            "imported_structural_annotation",
            imported_cds_tsv,
            "tsv",
            "imported_curated",
            "imported_curated",
        )
        add_source(
            "imported_gbk",
            "imported_structural_annotation",
            imported_gbk,
            "gbk",
            "imported_curated",
            "imported_curated",
        )
        add_source(
            "imported_gff3",
            "imported_structural_annotation",
            imported_gff3,
            "gff3",
            "imported_curated",
            "imported_curated",
        )
        add_source(
            "reference_gbk",
            "reference_annotation",
            reference_gbk,
            "gbk",
            "imported_curated",
            "imported_curated",
        )
        if ingest_cds_tsv.exists():
            add_source(
                "genome_ingest_cds",
                "genome_ingest_cds",
                ingest_cds_tsv,
                "tsv",
                "genome_ingest",
                "genome_ingest",
            )

    frame = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(
            ["structure_rank", "annotation_rank", "source_id"],
            kind="mergesort",
        ).reset_index(drop=True)
    write_tsv(frame, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    normalize_cds_sources(
        ingest_cds_tsv=Path(snakemake.input.ingest_cds_tsv),
        out_tsv=Path(snakemake.output.normalized_sources_tsv),
        mode=str(snakemake.params.mode),
        imported_gbk=_optional_path(snakemake.params.imported_gbk),
        imported_gff3=_optional_path(snakemake.params.imported_gff3),
        imported_cds_tsv=_optional_path(snakemake.params.imported_cds_tsv),
        reference_gbk=_optional_path(snakemake.params.reference_gbk),
        structure_precedence=[
            str(value) for value in list(snakemake.params.structure_precedence)
        ],
        annotation_precedence=[
            str(value) for value in list(snakemake.params.annotation_precedence)
        ],
    )
