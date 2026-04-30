"""
License: MIT
Author: Magnus Ohle
"""

import csv
import logging
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_cds_catalog_tsv
from workflow.scripts.cds_annotation.common import (
    compute_sequence_metrics,
    text_or_empty,
    three_prime_anchor,
)
from workflow.scripts.genotyping.common import read_json, write_json, write_tsv

CATALOG_COLUMNS = [
    "genome_id",
    "contig_id",
    "cds_id",
    "start0",
    "end0",
    "strand",
    "frame",
    "translation_table",
    "start_codon",
    "stop_codon",
    "is_partial_5p",
    "is_partial_3p",
    "has_internal_stop",
    "cds_len_nt",
    "cds_sha256",
    "aa_len",
    "aa_sha256",
    "aa_sequence",
    "structure_source",
    "structure_rank",
    "annotation_source",
    "annotation_rank",
    "parent_cds_id",
    "gene_id",
    "gene_symbol",
    "product",
    "family_id",
    "notes",
]

QC_COLUMNS = [
    "genome_id",
    "contig_id",
    "cluster_id",
    "source_id",
    "source_cds_id",
    "decision",
    "structure_source",
    "structure_rank",
    "annotation_source",
    "annotation_rank",
    "notes",
]

MAX_REPORT_WARNINGS = 1000
VALIDATION_ROW_THRESHOLD = 250_000


def _stable_cds_id(row: pd.Series, seen: set[str]) -> tuple[str, str]:
    preferred = str(row.get("source_cds_id", "") or "").strip()
    if preferred and preferred not in seen:
        return preferred, ""
    fallback = f"cds::{row['genome_id']}::{row['contig_id']}::{int(row['start0'])}:{int(row['end0'])}:{row['strand']}"
    parent = preferred if preferred and preferred != fallback else ""
    suffix = 1
    candidate = fallback
    while candidate in seen:
        suffix += 1
        candidate = f"{fallback}::{suffix}"
    return candidate, parent


def _cluster_id_from_parts(
    *,
    genome_id: str,
    contig_id: str,
    strand: str,
    start0: int,
    end0: int,
    translation_table: int,
) -> str:
    anchor = three_prime_anchor(start0, end0, strand)
    return (
        f"{genome_id}::{contig_id}::{strand}::"
        f"anchor3p={anchor}::frame={int(start0) % 3 if strand == '+' else int(end0) % 3}::tt={int(translation_table)}"
    )


def _structure_top_tie(group: pd.DataFrame) -> pd.DataFrame:
    min_rank = int(group["structure_rank"].min())
    return group[group["structure_rank"].astype(int) == min_rank].copy()


def _annotation_top_tie(group: pd.DataFrame) -> pd.DataFrame:
    min_rank = int(group["annotation_rank"].min())
    return group[group["annotation_rank"].astype(int) == min_rank].copy()


def _pick_structure_winner(group: pd.DataFrame) -> tuple[pd.Series, bool]:
    tied = _structure_top_tie(group)
    startsite_support = (
        tied.groupby(["start0"], dropna=False)
        .size()
        .rename("_startsite_support_n")
        .reset_index()
    )
    tied = tied.merge(startsite_support, on=["start0"], how="left")
    tied = tied.sort_values(
        [
            "structure_rank",
            "is_partial_5p",
            "_has_internal_stop",
            "_startsite_support_n",
            "_cds_len_nt",
            "source_id",
            "source_cds_id",
        ],
        kind="mergesort",
        ascending=[True, True, True, False, True, True, True],
    ).reset_index(drop=False)
    return tied.iloc[0], len(tied) > 1


def _non_empty_flag(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip().ne("").astype(int)


def _normalized_text(series: pd.Series) -> pd.Series:
    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
        .str.replace(r"[^a-z0-9]+", " ", regex=True)
        .str.strip()
    )


def _product_quality(series: pd.Series) -> pd.Series:
    normalized = _normalized_text(series)
    vague_exact = {
        "",
        "hypothetical protein",
        "uncharacterized protein",
        "predicted protein",
        "putative protein",
        "unknown protein",
        "conserved protein",
    }
    vague_prefixes = (
        "protein of unknown function",
        "domain containing protein",
        "duf",
        "orf",
    )
    vague_mask = normalized.isin(vague_exact)
    for prefix in vague_prefixes:
        vague_mask = vague_mask | normalized.str.startswith(prefix)
    generic_mask = normalized.str.contains("protein", regex=False) & ~vague_mask
    quality = pd.Series(2, index=series.index, dtype="int64")
    quality = quality.mask(generic_mask, 1)
    quality = quality.mask(vague_mask, 0)
    return quality


def _symbol_quality(series: pd.Series) -> pd.Series:
    normalized = _normalized_text(series)
    placeholder_mask = (
        normalized.eq("")
        | normalized.str.fullmatch(r"orf\d+[a-z]*", na=False)
        | normalized.str.fullmatch(r"gene\d+[a-z]*", na=False)
        | normalized.str.fullmatch(r"locus[_ ]?tag\d*", na=False)
    )
    quality = pd.Series(2, index=series.index, dtype="int64")
    quality = quality.mask(placeholder_mask, 0)
    return quality


def _pick_annotation_winner(group: pd.DataFrame) -> tuple[pd.Series, bool]:
    tied = _annotation_top_tie(group).copy()
    tied["_product_quality"] = _product_quality(tied["product"])
    tied["_gene_symbol_quality"] = _symbol_quality(tied["gene_symbol"])
    tied["_gene_id_present"] = _non_empty_flag(tied["gene_id"])
    tied["_family_id_present"] = _non_empty_flag(tied["family_id"])
    tied = tied.sort_values(
        [
            "annotation_rank",
            "_product_quality",
            "_family_id_present",
            "_gene_symbol_quality",
            "_gene_id_present",
            "source_id",
            "source_cds_id",
        ],
        kind="mergesort",
        ascending=[True, False, False, False, False, True, True],
    ).reset_index(drop=False)
    return tied.iloc[0], len(tied) > 1


def _exact_coordinate_match(left: pd.Series, right: pd.Series) -> bool:
    return (
        int(left["start0"]) == int(right["start0"])
        and int(left["end0"]) == int(right["end0"])
        and str(left["strand"]) == str(right["strand"])
    )


def _append_warning(warnings: list[str], warning: str, overflow_n: int) -> int:
    if len(warnings) < MAX_REPORT_WARNINGS:
        warnings.append(warning)
        return overflow_n
    return int(overflow_n) + 1


def _sort_tsv_data_file(
    data_path: Path,
    out_path: Path,
    header: list[str],
    sort_args: list[str],
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        handle.flush()
        if data_path.exists() and data_path.stat().st_size > 0:
            subprocess.run(
                ["sort", "-t", "\t", *sort_args, str(data_path)],
                check=True,
                stdout=handle,
                text=True,
            )


def build_cds_catalog(
    manifest_json: Path,
    structural_candidates_tsv: Path,
    contigs_fna: Path,
    out_catalog_tsv: Path,
    out_qc_tsv: Path,
    out_report_json: Path,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    manifest = read_json(manifest_json)
    candidates = pd.read_csv(structural_candidates_tsv, sep="\t")

    if candidates.empty:
        empty_catalog = pd.DataFrame(columns=CATALOG_COLUMNS)
        empty_qc = pd.DataFrame(columns=QC_COLUMNS)
        write_tsv(empty_catalog, out_catalog_tsv)
        write_tsv(empty_qc, out_qc_tsv)
        write_json(
            {
                "config_hash": str(manifest.get("config_sha256", "")),
                "input_candidates_n": 0,
                "catalog_cds_n": 0,
                "selected_by_structure_source": {},
                "selected_by_annotation_source": {},
                "clusters_with_startsite_drift_n": 0,
                "structure_rank_ties_n": 0,
                "annotation_rank_ties_n": 0,
                "skipped_candidates_n": 0,
                "warnings": [],
            },
            out_report_json,
        )
        return

    raw_input_candidates_n = int(len(candidates))
    strand_plus = candidates["strand"].astype(str).eq("+")
    candidates["_startsite_anchor3p"] = (
        candidates["end0"].where(strand_plus, candidates["start0"]).astype(int)
    )

    selected_structure = Counter()
    selected_annotation = Counter()
    warnings: list[str] = []
    warnings_overflow_n = 0
    seen_cds_ids: set[str] = set()
    structure_rank_ties_n = 0
    annotation_rank_ties_n = 0
    startsite_drift_clusters_n = 0
    skipped_candidates_n = 0
    catalog_rows_n = 0

    catalog_data_path = out_catalog_tsv.with_suffix(
        out_catalog_tsv.suffix + ".data.tmp"
    )
    qc_data_path = out_qc_tsv.with_suffix(out_qc_tsv.suffix + ".data.tmp")
    catalog_data_path.parent.mkdir(parents=True, exist_ok=True)
    qc_data_path.parent.mkdir(parents=True, exist_ok=True)
    grouped = candidates.groupby(
        [
            "genome_id",
            "contig_id",
            "strand",
            "_startsite_anchor3p",
            "frame",
            "translation_table",
        ],
        sort=False,
        dropna=False,
    )
    fasta_index = SeqIO.index(str(contigs_fna), "fasta")
    current_contig_id = ""
    current_contig_seq = ""
    metrics_cache: dict[tuple[int, int, str, int], dict[str, object]] = {}
    try:
        with (
            catalog_data_path.open("w", encoding="utf-8", newline="") as catalog_handle,
            qc_data_path.open("w", encoding="utf-8", newline="") as qc_handle,
        ):
            catalog_writer = csv.DictWriter(
                catalog_handle,
                fieldnames=CATALOG_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            qc_writer = csv.DictWriter(
                qc_handle,
                fieldnames=QC_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )

            for _, group in grouped:
                group = group.copy()
                enriched_rows: list[dict[str, object]] = []
                for row in group.itertuples(index=True):
                    contig_id = str(row.contig_id)
                    if contig_id != current_contig_id:
                        record = fasta_index.get(contig_id)
                        if record is None:
                            skipped_candidates_n += int(len(group))
                            logging.warning(
                                "Skipping cluster on contig %s because it is missing from contigs FASTA",
                                contig_id,
                            )
                            enriched_rows = []
                            break
                        current_contig_id = contig_id
                        current_contig_seq = str(record.seq).upper()
                        metrics_cache = {}
                    metric_key = (
                        int(row.start0),
                        int(row.end0),
                        str(row.strand),
                        int(row.translation_table),
                    )
                    metrics = metrics_cache.get(metric_key)
                    if metrics is None:
                        try:
                            metrics = compute_sequence_metrics(
                                contig_seq=current_contig_seq,
                                start0=int(row.start0),
                                end0=int(row.end0),
                                strand=str(row.strand),
                                translation_table=int(row.translation_table),
                            )
                        except ValueError as exc:
                            skipped_candidates_n += 1
                            logging.warning(
                                "Skipping structural candidate source=%s cds_id=%s because sequence metrics failed: %s",
                                row.source_id,
                                row.source_cds_id,
                                exc,
                            )
                            continue
                        metrics_cache[metric_key] = metrics

                    row_dict = row._asdict()
                    row_dict["_cluster_id"] = _cluster_id_from_parts(
                        genome_id=str(row.genome_id),
                        contig_id=contig_id,
                        strand=str(row.strand),
                        start0=int(row.start0),
                        end0=int(row.end0),
                        translation_table=int(row.translation_table),
                    )
                    row_dict["_cds_len_nt"] = int(metrics["cds_len_nt"])
                    row_dict["_has_internal_stop"] = bool(metrics["has_internal_stop"])
                    row_dict["_aa_len"] = int(metrics["aa_len"])
                    row_dict["start_codon"] = str(metrics["start_codon"])
                    row_dict["stop_codon"] = str(metrics["stop_codon"])
                    row_dict["has_internal_stop"] = bool(metrics["has_internal_stop"])
                    row_dict["cds_len_nt"] = int(metrics["cds_len_nt"])
                    row_dict["cds_sha256"] = str(metrics["cds_sha256"])
                    row_dict["aa_len"] = int(metrics["aa_len"])
                    row_dict["aa_sha256"] = str(metrics["aa_sha256"])
                    row_dict["aa_sequence"] = str(metrics["aa_sequence"])
                    enriched_rows.append(row_dict)

                if not enriched_rows:
                    continue

                enriched = pd.DataFrame(enriched_rows)
                enriched["_source_row_idx"] = enriched.index.astype(int)
                structure_winner, structure_tied = _pick_structure_winner(enriched)
                annotation_winner, annotation_tied = _pick_annotation_winner(enriched)
                cluster_id = str(structure_winner["_cluster_id"])
                if structure_tied:
                    structure_rank_ties_n += 1
                    warnings_overflow_n = _append_warning(
                        warnings,
                        f"structure_rank_tie:{cluster_id}",
                        warnings_overflow_n,
                    )
                    logging.info(
                        "Structure rank tie in cluster %s resolved by completeness/startsite_support/upstream_extension/source_id/source_cds_id",
                        cluster_id,
                    )
                if annotation_tied:
                    annotation_rank_ties_n += 1
                    warnings_overflow_n = _append_warning(
                        warnings,
                        f"annotation_rank_tie:{cluster_id}",
                        warnings_overflow_n,
                    )
                    logging.info(
                        "Annotation rank tie in cluster %s resolved by annotation_quality/family_id/gene_symbol/gene_id/source_id/source_cds_id",
                        cluster_id,
                    )
                cds_id, parent_cds_id = _stable_cds_id(structure_winner, seen_cds_ids)
                seen_cds_ids.add(cds_id)

                notes = [str(structure_winner.get("notes", "") or "").strip()]
                if structure_tied:
                    notes.append(
                        "structure_tiebreak=completeness,startsite_support,shorter_upstream_extension,source_id,source_cds_id"
                    )
                if annotation_tied:
                    notes.append(
                        "annotation_tiebreak=annotation_quality,family_id,gene_symbol,gene_id,source_id,source_cds_id"
                    )
                if len(enriched) > 1:
                    if all(
                        _exact_coordinate_match(structure_winner, row)
                        for _, row in enriched.iterrows()
                    ):
                        notes.append(f"duplicate_structures={len(enriched)}")
                    else:
                        notes.append(f"startsite_variants={len(enriched)}")
                        startsite_drift_clusters_n += 1
                        warnings_overflow_n = _append_warning(
                            warnings,
                            f"startsite_drift:{cluster_id}",
                            warnings_overflow_n,
                        )
                catalog_writer.writerow(
                    {
                        "genome_id": str(structure_winner["genome_id"]),
                        "contig_id": str(structure_winner["contig_id"]),
                        "cds_id": cds_id,
                        "start0": int(structure_winner["start0"]),
                        "end0": int(structure_winner["end0"]),
                        "strand": str(structure_winner["strand"]),
                        "frame": int(structure_winner["frame"]),
                        "translation_table": int(structure_winner["translation_table"]),
                        "start_codon": str(structure_winner["start_codon"]),
                        "stop_codon": str(structure_winner["stop_codon"]),
                        "is_partial_5p": bool(structure_winner["is_partial_5p"]),
                        "is_partial_3p": bool(structure_winner["is_partial_3p"]),
                        "has_internal_stop": bool(
                            structure_winner["has_internal_stop"]
                        ),
                        "cds_len_nt": int(structure_winner["_cds_len_nt"]),
                        "cds_sha256": str(structure_winner["cds_sha256"]),
                        "aa_len": int(structure_winner["_aa_len"]),
                        "aa_sha256": str(structure_winner["aa_sha256"]),
                        "aa_sequence": str(structure_winner["aa_sequence"]),
                        "structure_source": str(structure_winner["structure_source"]),
                        "structure_rank": int(structure_winner["structure_rank"]),
                        "annotation_source": str(
                            annotation_winner["annotation_source"]
                        ),
                        "annotation_rank": int(annotation_winner["annotation_rank"]),
                        "parent_cds_id": parent_cds_id,
                        "gene_id": text_or_empty(annotation_winner.get("gene_id", "")),
                        "gene_symbol": text_or_empty(
                            annotation_winner.get("gene_symbol", "")
                        ),
                        "product": text_or_empty(annotation_winner.get("product", "")),
                        "family_id": text_or_empty(
                            annotation_winner.get("family_id", "")
                        ),
                        "notes": ";".join([value for value in notes if value]),
                    }
                )
                catalog_rows_n += 1
                selected_structure[str(structure_winner["structure_source"])] += 1
                selected_annotation[str(annotation_winner["annotation_source"])] += 1

                for idx, row in enriched.iterrows():
                    decision = "selected"
                    if (
                        int(idx) != int(structure_winner["_source_row_idx"])
                        and len(enriched) > 1
                    ):
                        decision = (
                            "suppressed_duplicate_structure"
                            if _exact_coordinate_match(structure_winner, row)
                            else "suppressed_startsite_variant"
                        )
                    qc_writer.writerow(
                        {
                            "genome_id": str(row["genome_id"]),
                            "contig_id": str(row["contig_id"]),
                            "cluster_id": cluster_id,
                            "source_id": str(row["source_id"]),
                            "source_cds_id": str(row.get("source_cds_id", "") or ""),
                            "decision": decision,
                            "structure_source": str(row["structure_source"]),
                            "structure_rank": int(row["structure_rank"]),
                            "annotation_source": str(row["annotation_source"]),
                            "annotation_rank": int(row["annotation_rank"]),
                            "notes": str(row.get("notes", "") or ""),
                        }
                    )
    finally:
        fasta_index.close()

    _sort_tsv_data_file(
        data_path=catalog_data_path,
        out_path=out_catalog_tsv,
        header=CATALOG_COLUMNS,
        sort_args=["-k2,2", "-k6,6", "-k4,4n", "-k3,3"],
    )
    _sort_tsv_data_file(
        data_path=qc_data_path,
        out_path=out_qc_tsv,
        header=QC_COLUMNS,
        sort_args=["-k2,2", "-k8,8n", "-k10,10n", "-k4,4", "-k5,5"],
    )
    if catalog_rows_n == 0 and skipped_candidates_n > 0:
        warnings_overflow_n = _append_warning(
            warnings, "all_structural_candidates_skipped", warnings_overflow_n
        )
    if catalog_rows_n <= VALIDATION_ROW_THRESHOLD:
        catalog = pd.read_csv(out_catalog_tsv, sep="\t")
        if not catalog.empty:
            catalog = catalog.sort_values(
                ["contig_id", "strand", "start0", "cds_id"],
                kind="mergesort",
            ).reset_index(drop=True)
            catalog.to_csv(out_catalog_tsv, sep="\t", index=False)
        validate_cds_catalog_tsv(catalog)
    else:
        logging.info(
            "Skipping full in-memory catalog validation for %d rows; output was externally sorted on disk",
            catalog_rows_n,
        )
    for tmp_path in [catalog_data_path, qc_data_path]:
        if tmp_path.exists():
            tmp_path.unlink()

    write_json(
        {
            "config_hash": str(manifest.get("config_sha256", "")),
            "input_candidates_n": raw_input_candidates_n,
            "catalog_cds_n": int(catalog_rows_n),
            "selected_by_structure_source": dict(sorted(selected_structure.items())),
            "selected_by_annotation_source": dict(sorted(selected_annotation.items())),
            "clusters_with_startsite_drift_n": int(startsite_drift_clusters_n),
            "structure_rank_ties_n": int(structure_rank_ties_n),
            "annotation_rank_ties_n": int(annotation_rank_ties_n),
            "skipped_candidates_n": int(skipped_candidates_n),
            "warnings": warnings,
            "warnings_truncated_n": int(warnings_overflow_n),
        },
        out_report_json,
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_cds_catalog(
        manifest_json=Path(snakemake.input.manifest),
        structural_candidates_tsv=Path(snakemake.input.structural_candidates_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_catalog_tsv=Path(snakemake.output.cds_catalog_tsv),
        out_qc_tsv=Path(snakemake.output.cds_qc_tsv),
        out_report_json=Path(snakemake.output.report_json),
    )
