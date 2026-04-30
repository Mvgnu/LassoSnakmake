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

from workflow.contracts.tsv import validate_cds_catalog_tsv
from workflow.scripts.cds_annotation.build_cds_catalog import (
    CATALOG_COLUMNS,
    QC_COLUMNS,
)
from workflow.scripts.cds_annotation.common import text_or_empty
from workflow.scripts.genotyping.common import read_json, write_json, write_tsv


def _best_homology_hits(df: pd.DataFrame) -> dict[str, pd.Series]:
    if df.empty:
        return {}
    ordered = df.sort_values(
        ["cds_id", "identity", "query_cov", "subject_cov", "target_id"],
        ascending=[True, False, False, False, True],
        kind="mergesort",
    )
    best = ordered.drop_duplicates(subset=["cds_id"], keep="first")
    return {str(row["cds_id"]): row for _, row in best.iterrows()}


def _best_domain_hits(df: pd.DataFrame) -> dict[str, pd.Series]:
    if df.empty:
        return {}
    ordered = df.sort_values(
        ["cds_id", "evalue", "bitscore", "hmm_id"],
        ascending=[True, True, False, True],
        kind="mergesort",
    )
    best = ordered.drop_duplicates(subset=["cds_id"], keep="first")
    return {str(row["cds_id"]): row for _, row in best.iterrows()}


def _annotation_blank(row: pd.Series) -> bool:
    return not any(
        [
            text_or_empty(row.get("gene_id", "")),
            text_or_empty(row.get("gene_symbol", "")),
            text_or_empty(row.get("product", "")),
            text_or_empty(row.get("family_id", "")),
        ]
    )


def finalize_cds_catalog(
    raw_catalog_tsv: Path,
    raw_qc_tsv: Path,
    raw_report_json: Path,
    homology_hits_tsv: Path,
    domain_hits_tsv: Path,
    out_catalog_tsv: Path,
    out_qc_tsv: Path,
    out_report_json: Path,
    *,
    diamond_rank: int,
    hmmer_rank: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    catalog = pd.read_csv(raw_catalog_tsv, sep="\t")
    qc = pd.read_csv(raw_qc_tsv, sep="\t")
    report = read_json(raw_report_json)

    if catalog.empty:
        write_tsv(pd.DataFrame(columns=CATALOG_COLUMNS), out_catalog_tsv)
        write_tsv(pd.DataFrame(columns=QC_COLUMNS), out_qc_tsv)
        write_json(report, out_report_json)
        return

    homology_hits = pd.read_csv(homology_hits_tsv, sep="\t")
    domain_hits = pd.read_csv(domain_hits_tsv, sep="\t")
    best_homology = _best_homology_hits(homology_hits)
    best_domain = _best_domain_hits(domain_hits)

    homology_applied_n = 0
    domain_applied_n = 0
    rows: list[dict[str, object]] = []

    for row in catalog.itertuples(index=False):
        row_dict = row._asdict()
        cds_id = str(row_dict["cds_id"])
        notes = [
            value for value in str(row_dict.get("notes", "") or "").split(";") if value
        ]
        original_blank = _annotation_blank(pd.Series(row_dict))
        homology = best_homology.get(cds_id)
        homology_applied = False
        if homology is not None:
            gene_symbol = text_or_empty(row_dict.get("gene_symbol", ""))
            product = text_or_empty(row_dict.get("product", ""))
            family_id = text_or_empty(row_dict.get("family_id", ""))
            if not gene_symbol and text_or_empty(
                homology.get("transfer_gene_symbol", "")
            ):
                row_dict["gene_symbol"] = text_or_empty(
                    homology.get("transfer_gene_symbol", "")
                )
                homology_applied = True
            if not product and text_or_empty(homology.get("transfer_product", "")):
                row_dict["product"] = text_or_empty(
                    homology.get("transfer_product", "")
                )
                homology_applied = True
            if not family_id and text_or_empty(homology.get("transfer_family_id", "")):
                row_dict["family_id"] = text_or_empty(
                    homology.get("transfer_family_id", "")
                )
                homology_applied = True
            if homology_applied:
                notes.append(
                    f"diamond_target={text_or_empty(homology.get('target_id', ''))}"
                )
                homology_applied_n += 1
                if original_blank:
                    row_dict["annotation_source"] = "diamond"
                    row_dict["annotation_rank"] = int(diamond_rank)

        domain = best_domain.get(cds_id)
        domain_applied = False
        if domain is not None and not text_or_empty(row_dict.get("family_id", "")):
            row_dict["family_id"] = text_or_empty(domain.get("hmm_id", ""))
            notes.append(f"hmmer_hit={text_or_empty(domain.get('hmm_id', ''))}")
            domain_applied = True
            domain_applied_n += 1
            if original_blank and not homology_applied:
                row_dict["annotation_source"] = "hmmer"
                row_dict["annotation_rank"] = int(hmmer_rank)

        row_dict["notes"] = ";".join(notes)
        rows.append(row_dict)

    out_catalog = pd.DataFrame(rows, columns=CATALOG_COLUMNS)
    out_catalog = out_catalog.sort_values(
        ["contig_id", "strand", "start0", "cds_id"],
        kind="mergesort",
    ).reset_index(drop=True)
    validate_cds_catalog_tsv(out_catalog)
    write_tsv(out_catalog, out_catalog_tsv)
    write_tsv(qc, out_qc_tsv)

    report["diamond_annotation_transfers_n"] = int(homology_applied_n)
    report["hmmer_family_assignments_n"] = int(domain_applied_n)
    write_json(report, out_report_json)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    finalize_cds_catalog(
        raw_catalog_tsv=Path(snakemake.input.raw_catalog_tsv),
        raw_qc_tsv=Path(snakemake.input.raw_qc_tsv),
        raw_report_json=Path(snakemake.input.raw_report_json),
        homology_hits_tsv=Path(snakemake.input.homology_hits_tsv),
        domain_hits_tsv=Path(snakemake.input.domain_hits_tsv),
        out_catalog_tsv=Path(snakemake.output.cds_catalog_tsv),
        out_qc_tsv=Path(snakemake.output.cds_qc_tsv),
        out_report_json=Path(snakemake.output.report_json),
        diamond_rank=int(snakemake.params.diamond_rank),
        hmmer_rank=int(snakemake.params.hmmer_rank),
    )
