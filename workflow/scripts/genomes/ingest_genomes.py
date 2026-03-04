import hashlib
import json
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


def _extract_single_gbk(
    gbk_path: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, list[SeqRecord], int]:
    contig_rows: list[dict[str, object]] = []
    cds_rows: list[dict[str, object]] = []
    fasta_records: list[SeqRecord] = []
    skipped_cds_n = 0
    genome_id = gbk_path.stem
    for idx, record in enumerate(SeqIO.parse(str(gbk_path), "genbank"), start=1):
        contig_local = str(record.id or record.name or f"contig_{idx:04d}")
        contig_id = f"{genome_id}::{contig_local}"
        seq = str(record.seq).upper()
        if not seq:
            raise ValueError(
                f"Encountered empty contig sequence for {contig_id} in {gbk_path}"
            )
        fasta_records.append(
            SeqRecord(
                Seq(seq),
                id=contig_id,
                description=f"genome_id={genome_id}|contig_len_nt={len(seq)}",
            )
        )
        contig_rows.append(
            {
                "genome_id": genome_id,
                "contig_id": contig_id,
                "contig_len_nt": len(seq),
                "source_path": str(gbk_path),
                "contig_sha256": _sha256(seq),
            }
        )
        for ordinal, feature in enumerate(record.features, start=1):
            if feature.type == "CDS" and feature.location is not None:
                strand_raw = feature.location.strand
                if strand_raw is None:
                    skipped_cds_n += 1
                else:
                    strand_value = int(strand_raw)
                    if strand_value in {1, -1}:
                        nt_start_cds = int(feature.location.start)
                        nt_end_cds = int(feature.location.end)
                        if nt_end_cds > nt_start_cds:
                            cds_seq = str(feature.extract(record.seq)).upper()
                            if len(cds_seq) >= 3:
                                strand = "+" if strand_value == 1 else "-"
                                frame = (
                                    nt_start_cds % 3
                                    if strand == "+"
                                    else (len(seq) - nt_end_cds) % 3
                                )
                                cds_rows.append(
                                    {
                                        "cds_id": _cds_id(
                                            contig_id,
                                            strand,
                                            nt_start_cds,
                                            nt_end_cds,
                                            ordinal,
                                        ),
                                        "genome_id": genome_id,
                                        "contig_id": contig_id,
                                        "record_id": contig_local,
                                        "strand": strand,
                                        "frame": int(frame),
                                        "nt_start_cds": int(nt_start_cds),
                                        "nt_end_cds": int(nt_end_cds),
                                        "start_codon_triplet": cds_seq[:3],
                                        "stop_codon_triplet": cds_seq[-3:],
                                        "protein_id": str(
                                            feature.qualifiers.get(
                                                "protein_id", [""]
                                            )[0]
                                            or ""
                                        ),
                                        "locus_tag": str(
                                            feature.qualifiers.get("locus_tag", [""])[0]
                                            or ""
                                        ),
                                        "gene": str(
                                            feature.qualifiers.get("gene", [""])[0] or ""
                                        ),
                                        "source_path": str(gbk_path),
                                    }
                                )
                            else:
                                skipped_cds_n += 1
                        else:
                            skipped_cds_n += 1
                    else:
                        skipped_cds_n += 1

    if not contig_rows:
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

def ingest_single_gbk(
    gbk_path: Path,
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    status_json: Path,
    fail_on_malformed_gbk: bool = False,
) -> None:
    status_payload: dict[str, object]
    try:
        contigs_df, cds_df, fasta_records, skipped_cds_n = _extract_single_gbk(gbk_path)
        status_payload = {
            "genome_id": str(gbk_path.stem),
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
            "genome_id": str(gbk_path.stem),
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

    contig_frames = [pd.read_csv(path, sep="\t") for path in sorted(part_contigs_tsv)]
    cds_frames = [pd.read_csv(path, sep="\t") for path in sorted(part_cds_tsv)]
    contigs_df = (
        pd.concat(contig_frames, ignore_index=True)
        if contig_frames
        else _empty_contigs_df()
    )
    cds_df = pd.concat(cds_frames, ignore_index=True) if cds_frames else _empty_cds_df()

    contigs_df = (
        contigs_df.sort_values(["contig_id"], kind="mergesort")
        if not contigs_df.empty
        else _empty_contigs_df()
    )
    cds_df = (
        cds_df.sort_values(["contig_id", "strand", "nt_start_cds", "cds_id"], kind="mergesort")
        if not cds_df.empty
        else _empty_cds_df()
    )

    fasta_records: list[SeqRecord] = []
    for fasta_path in sorted(part_contigs_fna):
        fasta_records.extend(list(SeqIO.parse(str(fasta_path), "fasta")))
    fasta_records.sort(key=lambda record: record.id)

    out_contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    out_contigs_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_cds_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_status_tsv.parent.mkdir(parents=True, exist_ok=True)

    with out_contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(fasta_records, handle, "fasta")
    contigs_df.to_csv(out_contigs_tsv, sep="\t", index=False)
    cds_df.to_csv(out_cds_tsv, sep="\t", index=False)
    status_df.to_csv(out_status_tsv, sep="\t", index=False)

    attempted = int(len(status_df))
    successful = int((status_df["status"].astype(str) == "ok").sum()) if attempted else 0
    if attempted > 0 and successful == 0:
        raise ValueError(
            "All GBK ingest jobs failed; see output/genomes/ingest_status.tsv for error details"
        )
    if not contigs_df.empty:
        validate_contigs_tsv(contigs_df)
    if not cds_df.empty:
        validate_cds_features_tsv(cds_df)


def ingest_genomes(
    gbk_paths: list[Path],
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    ingest_status_tsv: Path | None = None,
    fail_on_malformed_gbk: bool = False,
) -> None:
    all_records: list[SeqRecord] = []
    contig_frames: list[pd.DataFrame] = []
    cds_frames: list[pd.DataFrame] = []
    status_rows: list[dict[str, object]] = []

    for gbk_path in sorted(gbk_paths):
        try:
            contigs_df, cds_df, fasta_records, skipped_cds_n = _extract_single_gbk(
                gbk_path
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
    successful = int((status_df["status"].astype(str) == "ok").sum()) if attempted else 0
    if attempted > 0 and successful == 0:
        raise ValueError(
            "All GBK ingest attempts failed; no contigs were produced"
        )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    gbks = [Path(path) for path in snakemake.input.gbks]
    ingest_genomes(
        gbks,
        Path(snakemake.output.contigs_fna),
        Path(snakemake.output.contigs_tsv),
        Path(snakemake.output.cds_tsv),
        Path(snakemake.output.ingest_status_tsv),
        bool(snakemake.params.fail_on_malformed_gbk),
    )
