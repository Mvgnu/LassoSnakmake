
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.ids import orf_id, peptide_hash
from workflow.contracts.tsv import validate_contigs_tsv, validate_orfs_tsv

try:
    from .orf_extraction import chunk_orfs
    from .translation import translate_bacterial
except ImportError:
    from orf_extraction import chunk_orfs
    from translation import translate_bacterial


def _build_orf_row(
    genome_id: str,
    contig_id: str,
    strand: str,
    frame: int,
    nt_start_orf: int,
    nt_end_orf: int,
    aa_len: int,
    start_codon_triplet: str | None,
    has_start_codon: bool,
    stop_codon_present: bool,
    source: str,
    peptide_seq: str,
) -> dict[str, object]:
    phash = peptide_hash(peptide_seq)
    oid = orf_id(
        genome_id,
        contig_id,
        strand,
        int(frame),
        int(nt_start_orf),
        int(nt_end_orf),
        phash,
    )
    return {
        "orf_id": oid,
        "peptide_hash": phash,
        "genome_id": genome_id,
        "contig_id": contig_id,
        "strand": strand,
        "frame": int(frame),
        "nt_start_orf": int(nt_start_orf),
        "nt_end_orf": int(nt_end_orf),
        "aa_len": int(aa_len),
        "start_codon_triplet": start_codon_triplet,
        "has_start_codon": bool(has_start_codon),
        "stop_codon_present": bool(stop_codon_present),
        "source": source,
        "peptide_seq": peptide_seq,
    }


def _merge_row(row_map: dict[str, dict[str, object]], row: dict[str, object]) -> None:
    oid = str(row["orf_id"])
    existing = row_map.get(oid)
    if existing is None:
        row_map[oid] = row
        return
    if existing["source"] == "six_frame" and row["source"] == "cds":
        existing["source"] = "cds"
    if not existing["start_codon_triplet"] and row["start_codon_triplet"]:
        existing["start_codon_triplet"] = row["start_codon_triplet"]
    existing["has_start_codon"] = bool(existing["has_start_codon"] or row["has_start_codon"])
    existing["stop_codon_present"] = bool(existing["stop_codon_present"] or row["stop_codon_present"])


def _extract_cds_rows(
    gbk_paths: list[Path],
    contig_to_genome: dict[str, str],
    min_aa: int,
    max_aa: int,
    start_codons: set[str],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gbk_path in sorted(gbk_paths):
        genome_id = gbk_path.stem
        for record in SeqIO.parse(str(gbk_path), "genbank"):
            contig_local_id = str(record.id or record.name)
            contig_id = f"{genome_id}::{contig_local_id}"
            if contig_id not in contig_to_genome:
                continue
            contig_seq = record.seq
            contig_len = len(contig_seq)
            for feat in record.features:
                if feat.type != "CDS" or feat.location is None:
                    continue
                if feat.location.strand not in {1, -1}:
                    continue
                nt_start_orf = int(feat.location.start)
                nt_end_orf = int(feat.location.end)
                if nt_end_orf <= nt_start_orf:
                    continue
                strand = "+" if int(feat.location.strand) == 1 else "-"
                # Frame contract is 0/1/2 within strand translation space.
                # For reverse strand, express frame in forward contig coordinates.
                frame = nt_start_orf % 3 if strand == "+" else (contig_len - nt_end_orf) % 3

                dna = str(feat.extract(contig_seq)).upper()
                if len(dna) < 3:
                    continue
                aa_len = len(dna) // 3
                if aa_len < min_aa or aa_len > max_aa:
                    continue

                start_codon = dna[:3]
                peptide = feat.qualifiers.get("translation", [None])[0]
                if peptide is None:
                    peptide = translate_bacterial(dna, start_codon_to_met=True)
                else:
                    peptide = str(peptide).strip().upper()
                if not peptide:
                    continue

                rows.append(
                    _build_orf_row(
                        genome_id=genome_id,
                        contig_id=contig_id,
                        strand=strand,
                        frame=int(frame),
                        nt_start_orf=nt_start_orf,
                        nt_end_orf=nt_end_orf,
                        aa_len=aa_len,
                        start_codon_triplet=start_codon,
                        has_start_codon=start_codon in start_codons,
                        stop_codon_present=True,
                        source="cds",
                        peptide_seq=peptide,
                    )
                )
    return rows


def harvest_orfs(
    contigs_fna: Path,
    contigs_tsv: Path,
    gbk_paths: list[Path],
    out_faa: Path,
    out_tsv: Path,
    min_aa: int,
    max_aa: int,
    include_cds: bool,
    start_codons: set[str],
) -> None:
    contigs_df = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs_df)
    contig_to_genome = dict(zip(contigs_df["contig_id"], contigs_df["genome_id"]))

    row_map: dict[str, dict[str, object]] = {}
    fasta_records: dict[str, SeqRecord] = {}

    for record in SeqIO.parse(str(contigs_fna), "fasta"):
        contig_id = str(record.id)
        genome_id = str(contig_to_genome[contig_id])
        seq = record.seq
        seq_len = len(seq)

        for orf in chunk_orfs(seq, "+", 0, seq_len, min_aa, max_aa, start_codons=start_codons):
            row = _build_orf_row(
                genome_id=genome_id,
                contig_id=contig_id,
                strand=orf.strand,
                frame=int(orf.frame),
                nt_start_orf=int(orf.genomic_start),
                nt_end_orf=int(orf.genomic_end),
                aa_len=int(orf.aa_len),
                start_codon_triplet=orf.start_codon or None,
                has_start_codon=bool(orf.has_start_codon),
                stop_codon_present=bool(orf.stop_codon_present),
                source="six_frame",
                peptide_seq=orf.protein,
            )
            _merge_row(row_map, row)
            fasta_records[str(row["orf_id"])] = SeqRecord(Seq(orf.protein), id=str(row["orf_id"]), description="")

        rc = seq.reverse_complement()
        for orf in chunk_orfs(rc, "-", 0, seq_len, min_aa, max_aa, start_codons=start_codons):
            row = _build_orf_row(
                genome_id=genome_id,
                contig_id=contig_id,
                strand=orf.strand,
                frame=int(orf.frame),
                nt_start_orf=int(orf.genomic_start),
                nt_end_orf=int(orf.genomic_end),
                aa_len=int(orf.aa_len),
                start_codon_triplet=orf.start_codon or None,
                has_start_codon=bool(orf.has_start_codon),
                stop_codon_present=bool(orf.stop_codon_present),
                source="six_frame",
                peptide_seq=orf.protein,
            )
            _merge_row(row_map, row)
            fasta_records[str(row["orf_id"])] = SeqRecord(Seq(orf.protein), id=str(row["orf_id"]), description="")

    if include_cds:
        cds_rows = _extract_cds_rows(gbk_paths, contig_to_genome, min_aa, max_aa, start_codons)
        for row in cds_rows:
            _merge_row(row_map, row)
            fasta_records[str(row["orf_id"])] = SeqRecord(
                Seq(str(row["peptide_seq"])),
                id=str(row["orf_id"]),
                description="",
            )

    df = pd.DataFrame(row_map.values())
    if df.empty:
        df = pd.DataFrame(columns=[
            "orf_id",
            "peptide_hash",
            "genome_id",
            "contig_id",
            "strand",
            "frame",
            "nt_start_orf",
            "nt_end_orf",
            "aa_len",
            "start_codon_triplet",
            "has_start_codon",
            "stop_codon_present",
            "source",
            "peptide_seq",
        ])
    df = df.sort_values(["contig_id", "strand", "frame", "nt_start_orf", "orf_id"], kind="mergesort")
    validate_orfs_tsv(df)

    out_faa.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    with out_faa.open("w", encoding="utf-8") as handle:
        SeqIO.write(sorted(fasta_records.values(), key=lambda rec: rec.id), handle, "fasta")
    df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    harvest_orfs(
        Path(snakemake.input.contigs_fna),
        Path(snakemake.input.contigs_tsv),
        [Path(path) for path in snakemake.input.gbks],
        Path(snakemake.output.orfs_faa),
        Path(snakemake.output.orfs_tsv),
        int(snakemake.params.min_aa),
        int(snakemake.params.max_aa),
        bool(snakemake.params.include_cds),
        {str(codon).upper() for codon in snakemake.params.start_codons},
    )
