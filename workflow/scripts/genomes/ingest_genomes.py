"""
License: MIT
Author: Magnus Ohle
"""

import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from workflow.contracts.tsv import (
    validate_cds_features_tsv,
    validate_contigs_tsv,
    validate_genome_ingest_status_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CONTIG_COLUMNS = [
    "genome_id",
    "contig_id",
    "contig_len_nt",
    "source_path",
    "contig_sha256",
]

CDS_COLUMNS = [
    "cds_id",
    "genome_id",
    "contig_id",
    "record_id",
    "strand",
    "frame",
    "nt_start_cds",
    "nt_end_cds",
    "start_codon_triplet",
    "stop_codon_triplet",
    "protein_id",
    "locus_tag",
    "gene",
    "source_path",
]

INGEST_STATUS_COLUMNS = [
    "genome_id",
    "source_path",
    "status",
    "contigs_n",
    "cds_n",
    "skipped_cds_n",
    "error_message",
]

ACCESSION_COLUMN_CANDIDATES = [
    "Peptidase accessione",
    "Peptidase accession",
    "accession",
    "protein_id",
]


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _cds_id(
    contig_id: str, strand: str, nt_start: int, nt_end: int, ordinal: int
) -> str:
    token = f"{contig_id}|{strand}|{int(nt_start)}|{int(nt_end)}|{int(ordinal)}"
    return hashlib.blake2b(token.encode("utf-8"), digest_size=12).hexdigest()


def _empty_contigs_df() -> pd.DataFrame:
    return pd.DataFrame(columns=CONTIG_COLUMNS)


def _empty_cds_df() -> pd.DataFrame:
    return pd.DataFrame(columns=CDS_COLUMNS)


def _empty_status_df() -> pd.DataFrame:
    return pd.DataFrame(columns=INGEST_STATUS_COLUMNS)


def _slug_token(text: str) -> str:
    value = str(text).strip().replace(" ", "_")
    return value or "region"


def _normalize_accession_token(text: object) -> str:
    raw = str(text or "").strip().lstrip("\ufeff")
    if not raw:
        return ""
    if raw.casefold() == "unknown":
        return ""
    # remove trailing letter e.g. .9b -> .9 because that fucks up lookup
    raw = re.sub(r"(\.[0-9]+)[A-Za-z]$", r"\1", raw)
    # remove trailing .numba cause that shit also f's up lookup
    return re.sub(r"\.[0-9]+$", "", raw)


def _resolve_anchor_csv(path_text: str) -> Path:
    path = Path(str(path_text))
    return path if path.is_absolute() else ROOT / path


# very fancy delimiter resolver i guess
def _resolve_csv_delimiter(anchor_csv: Path, configured: str | None) -> str:
    if configured is not None and str(configured) != "":
        return str(configured)
    header = anchor_csv.read_text(encoding="utf-8").splitlines()[0]
    if ";" in header:
        return ";"
    if "\t" in header:
        return "\t"
    return ","


def _load_anchor_accessions(
    anchor_csv: Path,
    accession_column: str | None,
    delimiter: str | None,
) -> set[str]:
    csv_delimiter = _resolve_csv_delimiter(anchor_csv, delimiter)
    with anchor_csv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=csv_delimiter)
        if reader.fieldnames is None:
            raise ValueError(f"Anchor CSV has no header: {anchor_csv}")
        # if accession column is defined
        if accession_column is not None and str(accession_column).strip() != "":
            accession_col = str(accession_column)
            if accession_col not in reader.fieldnames:
                raise ValueError(
                    f"Configured anchor accession column '{accession_col}' not found in {anchor_csv}"
                )
        # else best guess the accession column by looking for any of the ACCESSION_COLUMN_CANDIDATES values and setting that as the accession column
        else:
            accession_col = next(
                (
                    col
                    for col in ACCESSION_COLUMN_CANDIDATES
                    if col in reader.fieldnames
                ),
                None,
            )
            if accession_col is None:
                raise ValueError(
                    f"Could not detect an accession column in {anchor_csv}; checked {ACCESSION_COLUMN_CANDIDATES}"
                )

        accessions: set[str] = set()
        for row in reader:
            # this strips the trailing peptide accession so matching works more reliably
            token = _normalize_accession_token(row.get(accession_col, ""))
            if token:
                accessions.add(token)
    if not accessions:
        raise ValueError(f"Anchor CSV yielded zero accession tokens: {anchor_csv}")
    return accessions


def _normalize_region_filter(
    region_filter: dict[str, object] | None,
) -> dict[str, object]:
    cfg = dict(region_filter or {})
    if not bool(cfg.get("enabled", False)):
        return {"enabled": False}

    mode = str(cfg.get("mode", "feature_qualifier")).strip()
    normalized: dict[str, object] = {
        "enabled": True,
        "mode": mode,
        "flank_nt": int(cfg.get("flank_nt", 20000)),
        "feature_type": str(cfg.get("feature_type", "region")),
        "feature_qualifier": str(cfg.get("feature_qualifier", "product")),
        "feature_value": str(cfg.get("feature_value", "lassopeptide")),
        "accession_feature_types": [
            str(value) for value in cfg.get("accession_feature_types", ["CDS"])
        ],
        "accession_qualifiers": [
            str(value)
            for value in cfg.get(
                "accession_qualifiers",
                ["protein_id", "locus_tag", "gene", "old_locus_tag"],
            )
        ],
    }
    if mode == "accession_window":
        anchor_csv_raw = cfg.get("anchor_csv")
        if anchor_csv_raw is None or str(anchor_csv_raw).strip() == "":
            raise ValueError("accession_window region filter requires anchor_csv")
        anchor_csv = _resolve_anchor_csv(str(anchor_csv_raw))
        if not anchor_csv.exists():
            raise FileNotFoundError(f"Anchor CSV not found: {anchor_csv}")
        normalized["anchor_csv"] = anchor_csv
        normalized["anchor_accessions"] = _load_anchor_accessions(
            anchor_csv=anchor_csv,
            accession_column=cfg.get("anchor_accession_column"),
            delimiter=cfg.get("anchor_csv_delimiter"),
        )
    elif mode != "feature_qualifier":
        raise ValueError(f"Unsupported genome_ingest region filter mode: {mode}")
    return normalized


# In case 2 regions e.g. based on accession windows or region annotations are overlapping they are merged to avoid duplicate orfs downstream
def _merge_regions(
    regions: list[tuple[int, int, list[str]]],
) -> list[tuple[int, int, list[str]]]:
    if not regions:
        return []
    merged: list[tuple[int, int, list[str]]] = []
    for start, end, labels in sorted(
        regions, key=lambda item: (int(item[0]), int(item[1]), tuple(item[2]))
    ):
        if not merged or int(start) > int(merged[-1][1]):
            merged.append((int(start), int(end), list(labels)))
            continue
        prev_start, prev_end, prev_labels = merged[-1]
        merged[-1] = (
            int(prev_start),
            max(int(prev_end), int(end)),
            sorted({*prev_labels, *labels}),
        )
    return merged


def _feature_region_label(feature) -> str:
    for key in ["region_number", "candidate_cluster_numbers", "product", "tool"]:
        values = feature.qualifiers.get(key, [])
        if values:
            return _slug_token(str(values[0]))
    return "region"


def _location_parts(location) -> list[tuple[int, int]]:
    parts = getattr(location, "parts", None)
    if parts is None:
        return [(int(location.start), int(location.end))]
    return [(int(part.start), int(part.end)) for part in parts]


def _select_record_regions(
    record, region_filter: dict[str, object]
) -> list[tuple[int, int, list[str]]]:
    seq_len = int(len(record.seq))
    if not bool(region_filter.get("enabled", False)):
        return [(0, seq_len, ["full_record"])]

    mode = str(region_filter["mode"])
    selected: list[tuple[int, int, list[str]]] = []

    if mode == "feature_qualifier":
        feature_type = str(region_filter["feature_type"])
        qualifier_key = str(region_filter["feature_qualifier"])
        qualifier_value = str(region_filter["feature_value"]).casefold()
        # iterate over features from gbk and look for string match to config key
        for feature in record.features:
            if str(feature.type) != feature_type or feature.location is None:
                continue
            values = [
                str(value).strip()
                for value in feature.qualifiers.get(qualifier_key, [])
                if str(value).strip() != ""
            ]
            if not any(str(value).casefold() == qualifier_value for value in values):
                continue
            feature_label = _feature_region_label(feature)
            parts = _location_parts(feature.location)
            for part_index, (part_start, part_end) in enumerate(parts, start=1):
                labels = [feature_label]
                if len(parts) > 1:
                    labels = [f"{feature_label}_part{part_index}"]
                selected.append((int(part_start), int(part_end), labels))
        return _merge_regions(selected)

    # if we work with an anchor, e.g. accession, this path is used
    flank_nt = int(region_filter["flank_nt"])
    anchor_accessions = set(region_filter.get("anchor_accessions", set()))
    feature_types = {str(value) for value in region_filter["accession_feature_types"]}
    qualifiers = [str(value) for value in region_filter["accession_qualifiers"]]
    # iterate over features from gbk
    for feature in record.features:
        if str(feature.type) not in feature_types or feature.location is None:
            continue
        matched_accessions: set[str] = set()
        for qualifier in qualifiers:
            for raw_value in feature.qualifiers.get(qualifier, []):
                # remove that [dot]number+letter
                token = _normalize_accession_token(raw_value)
                if token and token in anchor_accessions:
                    matched_accessions.add(token)
        if not matched_accessions:
            continue
        # add to list with configurated "window" aka flank_nt up- and downstream
        selected.append(
            (
                max(0, int(feature.location.start) - flank_nt),
                min(seq_len, int(feature.location.end) + flank_nt),
                [
                    f"anchor_{_slug_token(token)}"
                    for token in sorted(matched_accessions)
                ],
            )
        )
    return _merge_regions(selected)


def _region_contig_id(
    genome_id: str,
    contig_local: str,
    region_filter_enabled: bool,
    region_start: int,
    region_end: int,
    region_labels: list[str],
) -> str:
    if not region_filter_enabled and int(region_start) == 0:
        return f"{genome_id}::{contig_local}"
    label = _slug_token("__".join(region_labels[:3]))
    return (
        f"{genome_id}::{contig_local}::{label}::{int(region_start)}_{int(region_end)}"
    )


def _extract_single_gbk(
    gbk_path: Path,
    genome_id_override: str | None = None,
    region_filter: dict[str, object] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, list[SeqRecord], int]:
    contig_rows: list[dict[str, object]] = []
    cds_rows: list[dict[str, object]] = []
    fasta_records: list[SeqRecord] = []
    skipped_cds_n = 0
    normalized_region_filter = _normalize_region_filter(region_filter)
    genome_id = (
        str(genome_id_override).strip()
        if genome_id_override is not None
        else str(gbk_path.stem)
    )
    # pretty much straight forward parsing and helper calling here
    for idx, record in enumerate(SeqIO.parse(str(gbk_path), "genbank"), start=1):
        contig_local = str(record.id or record.name or f"contig_{idx:04d}")
        seq = str(record.seq).upper()
        if not seq:
            raise ValueError(
                f"Encountered empty contig sequence for {genome_id}::{contig_local} in {gbk_path}"
            )
        selected_regions = _select_record_regions(record, normalized_region_filter)
        for region_ordinal, (region_start, region_end, region_labels) in enumerate(
            selected_regions, start=1
        ):
            region_seq = seq[int(region_start) : int(region_end)]
            if not region_seq:
                continue
            contig_id = _region_contig_id(
                genome_id=genome_id,
                contig_local=contig_local,
                region_filter_enabled=bool(
                    normalized_region_filter.get("enabled", False)
                ),
                region_start=int(region_start),
                region_end=int(region_end),
                region_labels=region_labels,
            )
            fasta_records.append(
                SeqRecord(
                    Seq(region_seq),
                    id=contig_id,
                    description=(
                        f"genome_id={genome_id}|contig_len_nt={len(region_seq)}"
                        f"|source_record_id={contig_local}|slice_start_nt={int(region_start)}"
                        f"|slice_end_nt={int(region_end)}|region_label={_slug_token('__'.join(region_labels))}"
                    ),
                )
            )
            contig_rows.append(
                {
                    "genome_id": genome_id,
                    "contig_id": contig_id,
                    "contig_len_nt": len(region_seq),
                    "source_path": str(gbk_path),
                    "contig_sha256": _sha256(region_seq),
                }
            )
            # cds skipping needed in case of malformed gbk which happens
            for ordinal, feature in enumerate(record.features, start=1):
                if feature.type != "CDS" or feature.location is None:
                    continue
                strand_raw = feature.location.strand
                if strand_raw is None:
                    skipped_cds_n += 1
                    continue
                strand_value = int(strand_raw)
                if strand_value not in {1, -1}:
                    skipped_cds_n += 1
                    continue
                # here we set start n stop
                nt_start_cds = int(feature.location.start)
                nt_end_cds = int(feature.location.end)
                if nt_end_cds <= nt_start_cds:
                    skipped_cds_n += 1
                    continue
                # so if a region/window is filtered we drop the cds to only collect cds within said window
                if not (
                    int(region_start) <= nt_start_cds and nt_end_cds <= int(region_end)
                ):
                    continue
                cds_seq = str(feature.extract(record.seq)).upper()
                # probably never but okay
                if len(cds_seq) < 3:
                    skipped_cds_n += 1
                    continue
                # we track strand directionality with +/- while standard gbk annotation uses 1 / -1 which we need to convert
                strand = "+" if strand_value == 1 else "-"
                # basically location within the region instead of full genome
                local_start = nt_start_cds - int(region_start)
                local_end = nt_end_cds - int(region_start)
                frame = (
                    local_start % 3
                    if strand == "+"
                    else (len(region_seq) - local_end) % 3
                )
                cds_rows.append(
                    {
                        "cds_id": _cds_id(
                            contig_id,
                            strand,
                            local_start,
                            local_end,
                            region_ordinal * 1000000 + ordinal,
                        ),
                        "genome_id": genome_id,
                        "contig_id": contig_id,
                        "record_id": contig_local,
                        "strand": strand,
                        "frame": int(frame),
                        "nt_start_cds": int(local_start),
                        "nt_end_cds": int(local_end),
                        "start_codon_triplet": cds_seq[:3],
                        "stop_codon_triplet": cds_seq[-3:],
                        "protein_id": str(
                            feature.qualifiers.get("protein_id", [""])[0] or ""
                        ),
                        "locus_tag": str(
                            feature.qualifiers.get("locus_tag", [""])[0] or ""
                        ),
                        "gene": str(feature.qualifiers.get("gene", [""])[0] or ""),
                        "source_path": str(gbk_path),
                    }
                )

    if not contig_rows:
        if bool(normalized_region_filter.get("enabled", False)):
            raise ValueError(
                f"No contigs matched the configured ingest region filter in {gbk_path}"
            )
        raise ValueError(f"No contigs were parsed from {gbk_path}")

    contigs_df = pd.DataFrame(contig_rows).sort_values(["contig_id"], kind="mergesort")
    cds_df = (
        pd.DataFrame(cds_rows).sort_values(
            ["contig_id", "strand", "nt_start_cds", "cds_id"], kind="mergesort"
        )
        if cds_rows
        else _empty_cds_df()
    )
    fasta_records.sort(key=lambda record: record.id)
    validate_contigs_tsv(contigs_df)
    if not cds_df.empty:
        validate_cds_features_tsv(cds_df)
    return contigs_df, cds_df, fasta_records, int(skipped_cds_n)


# straight forward
def ingest_single_gbk(
    gbk_path: Path,
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    status_json: Path,
    fail_on_malformed_gbk: bool = False,
    genome_id_override: str | None = None,
    region_filter: dict[str, object] | None = None,
) -> None:
    status_payload: dict[str, object]
    genome_id = (
        str(genome_id_override).strip()
        if genome_id_override is not None
        else str(gbk_path.stem)
    )
    try:
        contigs_df, cds_df, fasta_records, skipped_cds_n = _extract_single_gbk(
            gbk_path,
            genome_id_override=genome_id,
            region_filter=region_filter,
        )
        status_payload = {
            "genome_id": genome_id,
            "source_path": str(gbk_path),
            "status": "ok",
            "contigs_n": int(len(contigs_df)),
            "cds_n": int(len(cds_df)),
            "skipped_cds_n": int(skipped_cds_n),
            "error_message": "",
        }
    except Exception as exc:
        contigs_df = _empty_contigs_df()
        cds_df = _empty_cds_df()
        fasta_records = []
        status_payload = {
            "genome_id": genome_id,
            "source_path": str(gbk_path),
            "status": "failed",
            "contigs_n": 0,
            "cds_n": 0,
            "skipped_cds_n": 0,
            "error_message": f"{type(exc).__name__}: {exc}",
        }

    contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    cds_tsv.parent.mkdir(parents=True, exist_ok=True)
    status_json.parent.mkdir(parents=True, exist_ok=True)

    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(fasta_records, handle, "fasta")
    contigs_df.to_csv(contigs_tsv, sep="\t", index=False)
    cds_df.to_csv(cds_tsv, sep="\t", index=False)
    status_json.write_text(
        json.dumps(status_payload, indent=2, sort_keys=True), encoding="utf-8"
    )

    if bool(fail_on_malformed_gbk) and str(status_payload["status"]) == "failed":
        raise ValueError(str(status_payload["error_message"]))


# straight forward too
def ingest_gbk_group(
    gbk_paths: list[Path],
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    status_json: Path,
    genome_id_override: str,
    fail_on_malformed_gbk: bool = False,
    region_filter: dict[str, object] | None = None,
) -> None:
    contig_frames: list[pd.DataFrame] = []
    cds_frames: list[pd.DataFrame] = []
    fasta_records: list[SeqRecord] = []
    error_messages: list[str] = []
    total_skipped_cds = 0

    for gbk_path in sorted(gbk_paths):
        try:
            contigs_df, cds_df, gbk_fasta_records, skipped_cds_n = _extract_single_gbk(
                gbk_path,
                genome_id_override=genome_id_override,
                region_filter=region_filter,
            )
            contig_frames.append(contigs_df)
            cds_frames.append(cds_df)
            fasta_records.extend(gbk_fasta_records)
            total_skipped_cds += int(skipped_cds_n)
        except Exception as exc:
            error_message = f"{gbk_path}: {type(exc).__name__}: {exc}"
            error_messages.append(error_message)
            if bool(fail_on_malformed_gbk):
                raise ValueError(error_message) from exc

    contigs_df = (
        pd.concat(contig_frames, ignore_index=True)
        if contig_frames
        else _empty_contigs_df()
    )
    cds_df = pd.concat(cds_frames, ignore_index=True) if cds_frames else _empty_cds_df()
    if not contigs_df.empty:
        contigs_df = contigs_df.sort_values(["contig_id"], kind="mergesort")
        validate_contigs_tsv(contigs_df)
    if not cds_df.empty:
        cds_df = cds_df.sort_values(
            ["contig_id", "strand", "nt_start_cds", "cds_id"], kind="mergesort"
        )
        validate_cds_features_tsv(cds_df)
    fasta_records.sort(key=lambda record: record.id)

    status_payload = {
        "genome_id": str(genome_id_override),
        "source_path": ";".join(str(path) for path in sorted(gbk_paths)),
        "status": "ok" if not contigs_df.empty else "failed",
        "contigs_n": int(len(contigs_df)),
        "cds_n": int(len(cds_df)),
        "skipped_cds_n": int(total_skipped_cds),
        "error_message": " | ".join(error_messages),
    }

    contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    cds_tsv.parent.mkdir(parents=True, exist_ok=True)
    status_json.parent.mkdir(parents=True, exist_ok=True)

    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(fasta_records, handle, "fasta")
    contigs_df.to_csv(contigs_tsv, sep="\t", index=False)
    cds_df.to_csv(cds_tsv, sep="\t", index=False)
    status_json.write_text(
        json.dumps(status_payload, indent=2, sort_keys=True), encoding="utf-8"
    )


# straight forward
def merge_ingest_parts(
    part_contigs_fna: list[Path],
    part_contigs_tsv: list[Path],
    part_cds_tsv: list[Path],
    part_status_json: list[Path],
    out_contigs_fna: Path,
    out_contigs_tsv: Path,
    out_cds_tsv: Path,
    out_status_tsv: Path,
) -> None:
    status_rows: list[dict[str, object]] = []
    for status_path in sorted(part_status_json):
        payload = json.loads(status_path.read_text(encoding="utf-8"))
        status_rows.append(
            {
                "genome_id": str(payload["genome_id"]),
                "source_path": str(payload["source_path"]),
                "status": str(payload["status"]),
                "contigs_n": int(payload["contigs_n"]),
                "cds_n": int(payload["cds_n"]),
                "skipped_cds_n": int(payload["skipped_cds_n"]),
                "error_message": str(payload["error_message"]),
            }
        )

    status_df = (
        pd.DataFrame(status_rows).sort_values(["genome_id"], kind="mergesort")
        if status_rows
        else _empty_status_df()
    )
    validate_genome_ingest_status_tsv(status_df)

    out_contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    out_contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_cds_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_status_tsv.parent.mkdir(parents=True, exist_ok=True)
    status_df.to_csv(out_status_tsv, sep="\t", index=False)

    wrote_contig_header = False
    for contigs_path in sorted(part_contigs_tsv):
        contigs_df = pd.read_csv(contigs_path, sep="\t", keep_default_na=False)
        if not contigs_df.empty:
            validate_contigs_tsv(contigs_df)
        contigs_df.to_csv(
            out_contigs_tsv,
            sep="\t",
            index=False,
            mode="a" if wrote_contig_header else "w",
            header=not wrote_contig_header,
        )
        wrote_contig_header = True
    if not wrote_contig_header:
        _empty_contigs_df().to_csv(out_contigs_tsv, sep="\t", index=False)

    wrote_cds_header = False
    for cds_path in sorted(part_cds_tsv):
        cds_df = pd.read_csv(cds_path, sep="\t", keep_default_na=False)
        if not cds_df.empty:
            validate_cds_features_tsv(cds_df)
        cds_df.to_csv(
            out_cds_tsv,
            sep="\t",
            index=False,
            mode="a" if wrote_cds_header else "w",
            header=not wrote_cds_header,
        )
        wrote_cds_header = True
    if not wrote_cds_header:
        _empty_cds_df().to_csv(out_cds_tsv, sep="\t", index=False)

    with out_contigs_fna.open("w", encoding="utf-8") as handle:
        for fasta_path in sorted(part_contigs_fna):
            with fasta_path.open("r", encoding="utf-8") as fasta_handle:
                for line in fasta_handle:
                    handle.write(line)

    attempted = int(len(status_df))
    successful = (
        int((status_df["status"].astype(str) == "ok").sum()) if attempted else 0
    )
    if attempted > 0 and successful == 0:
        raise ValueError(
            "All GBK ingest jobs failed; see output/genomes/ingest_status.tsv for error details"
        )


def ingest_genomes(
    gbk_paths: list[Path],
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    ingest_status_tsv: Path | None = None,
    fail_on_malformed_gbk: bool = False,
    region_filter: dict[str, object] | None = None,
) -> None:
    all_records: list[SeqRecord] = []
    contig_frames: list[pd.DataFrame] = []
    cds_frames: list[pd.DataFrame] = []
    status_rows: list[dict[str, object]] = []

    for gbk_path in sorted(gbk_paths):
        try:
            contigs_df, cds_df, fasta_records, skipped_cds_n = _extract_single_gbk(
                gbk_path,
                region_filter=region_filter,
            )
            status_rows.append(
                {
                    "genome_id": str(gbk_path.stem),
                    "source_path": str(gbk_path),
                    "status": "ok",
                    "contigs_n": int(len(contigs_df)),
                    "cds_n": int(len(cds_df)),
                    "skipped_cds_n": int(skipped_cds_n),
                    "error_message": "",
                }
            )
            contig_frames.append(contigs_df)
            cds_frames.append(cds_df)
            all_records.extend(fasta_records)
        except Exception as exc:
            status_rows.append(
                {
                    "genome_id": str(gbk_path.stem),
                    "source_path": str(gbk_path),
                    "status": "failed",
                    "contigs_n": 0,
                    "cds_n": 0,
                    "skipped_cds_n": 0,
                    "error_message": f"{type(exc).__name__}: {exc}",
                }
            )
            if bool(fail_on_malformed_gbk):
                raise ValueError(
                    f"GBK ingest failed for {gbk_path}: {type(exc).__name__}: {exc}"
                ) from exc

    contigs_df = (
        pd.concat(contig_frames, ignore_index=True)
        if contig_frames
        else _empty_contigs_df()
    )
    cds_df = pd.concat(cds_frames, ignore_index=True) if cds_frames else _empty_cds_df()
    status_df = (
        pd.DataFrame(status_rows).sort_values(["genome_id"], kind="mergesort")
        if status_rows
        else _empty_status_df()
    )
    if not contigs_df.empty:
        contigs_df = contigs_df.sort_values(["contig_id"], kind="mergesort")
        validate_contigs_tsv(contigs_df)
    if not cds_df.empty:
        cds_df = cds_df.sort_values(
            ["contig_id", "strand", "nt_start_cds", "cds_id"], kind="mergesort"
        )
        validate_cds_features_tsv(cds_df)
    validate_genome_ingest_status_tsv(status_df)

    all_records.sort(key=lambda record: record.id)

    contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    cds_tsv.parent.mkdir(parents=True, exist_ok=True)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(all_records, handle, "fasta")
    contigs_df.to_csv(contigs_tsv, sep="\t", index=False)
    cds_df.to_csv(cds_tsv, sep="\t", index=False)

    if ingest_status_tsv is not None:
        ingest_status_tsv.parent.mkdir(parents=True, exist_ok=True)
        status_df.to_csv(ingest_status_tsv, sep="\t", index=False)

    attempted = int(len(status_df))
    successful = (
        int((status_df["status"].astype(str) == "ok").sum()) if attempted else 0
    )
    if attempted > 0 and successful == 0:
        raise ValueError("All GBK ingest attempts failed; no contigs were produced")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    if hasattr(snakemake.input, "gbk"):
        ingest_single_gbk(
            gbk_path=Path(snakemake.input.gbk),
            contigs_fna=Path(snakemake.output.contigs_fna),
            contigs_tsv=Path(snakemake.output.contigs_tsv),
            cds_tsv=Path(snakemake.output.cds_tsv),
            status_json=Path(snakemake.output.status_json),
            fail_on_malformed_gbk=bool(snakemake.params.fail_on_malformed_gbk),
            genome_id_override=getattr(snakemake.params, "genome_id_override", None),
            region_filter=dict(getattr(snakemake.params, "region_filter", {}) or {}),
        )
    elif hasattr(snakemake.input, "gbk_files"):
        ingest_gbk_group(
            gbk_paths=[Path(path) for path in snakemake.input.gbk_files],
            contigs_fna=Path(snakemake.output.contigs_fna),
            contigs_tsv=Path(snakemake.output.contigs_tsv),
            cds_tsv=Path(snakemake.output.cds_tsv),
            status_json=Path(snakemake.output.status_json),
            genome_id_override=str(getattr(snakemake.params, "genome_id_override")),
            fail_on_malformed_gbk=bool(snakemake.params.fail_on_malformed_gbk),
            region_filter=dict(getattr(snakemake.params, "region_filter", {}) or {}),
        )
    else:
        merge_ingest_parts(
            part_contigs_fna=[Path(path) for path in snakemake.input.part_contigs_fna],
            part_contigs_tsv=[Path(path) for path in snakemake.input.part_contigs_tsv],
            part_cds_tsv=[Path(path) for path in snakemake.input.part_cds_tsv],
            part_status_json=[Path(path) for path in snakemake.input.part_status_json],
            out_contigs_fna=Path(snakemake.output.contigs_fna),
            out_contigs_tsv=Path(snakemake.output.contigs_tsv),
            out_cds_tsv=Path(snakemake.output.cds_tsv),
            out_status_tsv=Path(snakemake.output.ingest_status_tsv),
        )
