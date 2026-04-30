#!/usr/bin/env python3
"""
License: MIT
Author: Magnus Ohle
"""

import argparse
import csv
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LAB_CORE = ROOT / "input" / "lab_core_lasso.tsv"
DEFAULT_GBK_ROOT = ROOT / "dataset_genomes"
DEFAULT_OUT_DIR = ROOT / "experimental" / "cds_core_match_report"
GBK_SUFFIXES = {".gbk", ".gb", ".gbff"}

ANCHOR_COLS = ["anchor_id", "Anchor ID", "Lasso peptide", "anchor", "name"]
CORE_COLS = ["core_peptide", "core_aa", "Core peptide sequence", "peptide_seq", "core"]


def _load_lab_cores(path: Path) -> list[dict[str, str]]:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            raise ValueError(f"No header found in {path}")
        anchor_col = next(
            (col for col in ANCHOR_COLS if col in reader.fieldnames), None
        )
        core_col = next((col for col in CORE_COLS if col in reader.fieldnames), None)
        if anchor_col is None or core_col is None:
            raise ValueError(f"Could not find anchor/core columns in {path}")

        rows: list[dict[str, str]] = []
        for raw in reader:
            anchor_id = str(raw.get(anchor_col, "")).strip()
            core_peptide = str(raw.get(core_col, "")).strip().upper()
            if not anchor_id or not core_peptide:
                continue
            rows.append({"anchor_id": anchor_id, "core_peptide": core_peptide})
        return rows


def _iter_gbks(root: Path) -> list[Path]:
    return sorted(
        path
        for path in root.rglob("*")
        if path.is_file() and path.suffix.lower() in GBK_SUFFIXES
    )


def _translation_from_cds(feature, record_seq, default_translation_table: int) -> str:
    qualifiers = feature.qualifiers
    if "translation" in qualifiers and qualifiers["translation"]:
        peptide = str(qualifiers["translation"][0]).strip().upper()
    else:
        table = int(qualifiers.get("transl_table", [default_translation_table])[0])
        nt_seq = feature.extract(record_seq)
        trim = len(nt_seq) - (len(nt_seq) % 3)
        if trim == 0:
            return ""
        peptide = str(nt_seq[:trim].translate(table=table, to_stop=False)).upper()
    peptide = peptide.rstrip("*")
    if not peptide or "*" in peptide:
        return ""
    return peptide


def _iter_core_match_starts(peptide: str, core: str) -> list[int]:
    starts: list[int] = []
    offset = peptide.find(core)
    while offset >= 0:
        starts.append(offset)
        offset = peptide.find(core, offset + 1)
    return starts


def _write_tsv(
    path: Path, fieldnames: list[str], rows: list[dict[str, object]]
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Check how many lab cores can be matched to CDS-annotated peptides only."
    )
    parser.add_argument("--lab-core", type=Path, default=DEFAULT_LAB_CORE)
    parser.add_argument("--gbk-root", type=Path, default=DEFAULT_GBK_ROOT)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--cterm-max-aa", type=int, default=4)
    parser.add_argument("--default-translation-table", type=int, default=11)
    args = parser.parse_args()

    anchors = _load_lab_cores(args.lab_core)
    gbk_paths = _iter_gbks(args.gbk_root)
    if not gbk_paths:
        raise FileNotFoundError(f"No GenBank files found under {args.gbk_root}")

    args.out_dir.mkdir(parents=True, exist_ok=True)

    hit_rows: list[dict[str, object]] = []
    total_cds = 0
    skipped_cds = 0

    for gbk_path in gbk_paths:
        genome_id = gbk_path.parent.name
        for record in SeqIO.parse(str(gbk_path), "genbank"):
            for feature_index, feature in enumerate(record.features, start=1):
                if str(feature.type) != "CDS" or feature.location is None:
                    continue
                total_cds += 1
                peptide = _translation_from_cds(
                    feature, record.seq, args.default_translation_table
                )
                if not peptide:
                    skipped_cds += 1
                    continue
                qualifiers = feature.qualifiers
                for anchor in anchors:
                    core = anchor["core_peptide"]
                    for match_start in _iter_core_match_starts(peptide, core):
                        match_end = match_start + len(core)
                        cterm_extension_aa = len(peptide) - match_end
                        if cterm_extension_aa < 0 or cterm_extension_aa > int(
                            args.cterm_max_aa
                        ):
                            continue
                        hit_rows.append(
                            {
                                "anchor_id": anchor["anchor_id"],
                                "core_peptide": core,
                                "genome_id": genome_id,
                                "gbk_path": str(gbk_path),
                                "record_id": str(record.id),
                                "feature_index": feature_index,
                                "locus_tag": str(qualifiers.get("locus_tag", [""])[0]),
                                "protein_id": str(
                                    qualifiers.get("protein_id", [""])[0]
                                ),
                                "product": str(qualifiers.get("product", [""])[0]),
                                "peptide_len": len(peptide),
                                "match_start_aa": match_start,
                                "match_end_aa": match_end,
                                "cterm_extension_aa": cterm_extension_aa,
                                "peptide_seq": peptide,
                            }
                        )

    matched_anchor_ids = {str(row["anchor_id"]) for row in hit_rows}
    summary_rows = []
    for anchor in anchors:
        anchor_id = anchor["anchor_id"]
        anchor_hits = [row for row in hit_rows if row["anchor_id"] == anchor_id]
        summary_rows.append(
            {
                "anchor_id": anchor_id,
                "core_peptide": anchor["core_peptide"],
                "matched": int(bool(anchor_hits)),
                "matched_cds_count": len(anchor_hits),
                "matched_genome_count": len(
                    {str(row["genome_id"]) for row in anchor_hits}
                ),
            }
        )

    _write_tsv(
        args.out_dir / "anchor_summary.tsv",
        [
            "anchor_id",
            "core_peptide",
            "matched",
            "matched_cds_count",
            "matched_genome_count",
        ],
        summary_rows,
    )
    _write_tsv(
        args.out_dir / "anchor_hits.tsv",
        [
            "anchor_id",
            "core_peptide",
            "genome_id",
            "gbk_path",
            "record_id",
            "feature_index",
            "locus_tag",
            "protein_id",
            "product",
            "peptide_len",
            "match_start_aa",
            "match_end_aa",
            "cterm_extension_aa",
            "peptide_seq",
        ],
        hit_rows,
    )

    print(f"GBK files scanned: {len(gbk_paths)}")
    print(f"CDS features scanned: {total_cds}")
    print(f"CDS features skipped as invalid translations: {skipped_cds}")
    print(f"Lab cores scanned: {len(anchors)}")
    print(
        f"Lab cores matched with CDS-only + cterm<={int(args.cterm_max_aa)} aa: {len(matched_anchor_ids)}"
    )
    print(f"Summary TSV: {args.out_dir / 'anchor_summary.tsv'}")
    print(f"Hits TSV: {args.out_dir / 'anchor_hits.tsv'}")


if __name__ == "__main__":
    main()
