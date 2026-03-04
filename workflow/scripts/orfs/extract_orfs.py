import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from workflow.contracts.ids import orf_id, peptide_hash
from workflow.contracts.tsv import (
    validate_cds_features_tsv,
    validate_contigs_tsv,
    validate_orfs_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


from workflow.scripts.orfs.orf_extraction import chunk_orfs
from workflow.scripts.utils.translation import DEFAULT_GENETIC_TABLE, translate_bacterial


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
    # Deterministic precedence for rare duplicate ORF IDs: CDS annotation overrides six-frame.
    if str(existing.get("source")) != "cds" and str(row.get("source")) == "cds":
        row_map[oid] = row


def _extract_cds_rows(
    cds_tsv: Path,
    contig_sequences: dict[str, str],
    min_aa: int,
    max_aa: int,
    start_codons: set[str],
    genetic_table: int,
) -> list[dict[str, object]]:
    cds_df = pd.read_csv(cds_tsv, sep="\t")
    validate_cds_features_tsv(cds_df)

    rows: list[dict[str, object]] = []
    for row in cds_df.itertuples(index=False):
        contig_id = str(row.contig_id)
        contig_seq = contig_sequences.get(contig_id)
        if contig_seq is None:
            raise ValueError(
                f"CDS row references contig_id not present in contigs FASTA: {contig_id}"
            )

        nt_start_orf = int(row.nt_start_cds)
        nt_end_orf = int(row.nt_end_cds)
        strand = str(row.strand)
        dna = contig_seq[nt_start_orf:nt_end_orf]
        if strand == "-":
            dna = str(Seq(dna).reverse_complement())
        dna = str(dna).upper()
        aa_len = len(dna) // 3
        if aa_len < min_aa or aa_len > max_aa:
            continue
        translated_raw = str(
            Seq(dna).translate(table=int(genetic_table), to_stop=False)
        )
        stop_codon_present = bool(translated_raw.endswith("*"))
        start_codon_triplet = (
            str(row.start_codon_triplet).upper()
            if pd.notna(row.start_codon_triplet)
            else None
        )
        peptide = translate_bacterial(
            dna, start_codon_to_met=True, table=int(genetic_table)
        )
        if not peptide:
            raise ValueError(
                f"CDS translation produced empty peptide for cds_id={row.cds_id}"
            )

        rows.append(
            _build_orf_row(
                genome_id=str(row.genome_id),
                contig_id=contig_id,
                strand=strand,
                frame=int(row.frame),
                nt_start_orf=nt_start_orf,
                nt_end_orf=nt_end_orf,
                aa_len=aa_len,
                start_codon_triplet=start_codon_triplet,
                has_start_codon=bool(
                    start_codon_triplet and start_codon_triplet in start_codons
                ),
                stop_codon_present=stop_codon_present,
                source="cds",
                peptide_seq=peptide,
            )
        )
    return rows


def harvest_orfs(
    contigs_fna: Path,
    contigs_tsv: Path,
    cds_tsv: Path,
    out_faa: Path,
    out_tsv: Path,
    min_aa: int,
    max_aa: int,
    include_cds: bool,
    start_codons: set[str],
    genetic_table: int = DEFAULT_GENETIC_TABLE,
) -> None:
    contigs_df = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs_df)
    contig_to_genome = dict(zip(contigs_df["contig_id"], contigs_df["genome_id"]))

    row_map: dict[str, dict[str, object]] = {}
    fasta_records: dict[str, SeqRecord] = {}
    contig_sequences: dict[str, str] = {}

    for record in SeqIO.parse(str(contigs_fna), "fasta"):
        contig_id = str(record.id)
        genome_id = str(contig_to_genome[contig_id])
        seq = record.seq
        contig_sequences[contig_id] = str(seq).upper()
        seq_len = len(seq)

        for orf in chunk_orfs(
            seq,
            "+",
            0,
            seq_len,
            min_aa,
            max_aa,
            start_codons=start_codons,
            genetic_table=int(genetic_table),
        ):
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
            fasta_records[str(row["orf_id"])] = SeqRecord(
                Seq(orf.protein), id=str(row["orf_id"]), description=""
            )

        rc = seq.reverse_complement()
        for orf in chunk_orfs(
            rc,
            "-",
            0,
            seq_len,
            min_aa,
            max_aa,
            start_codons=start_codons,
            genetic_table=int(genetic_table),
        ):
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
            fasta_records[str(row["orf_id"])] = SeqRecord(
                Seq(orf.protein), id=str(row["orf_id"]), description=""
            )

    if include_cds:
        cds_rows = _extract_cds_rows(
            cds_tsv,
            contig_sequences,
            min_aa,
            max_aa,
            start_codons,
            int(genetic_table),
        )
        for row in cds_rows:
            _merge_row(row_map, row)
            fasta_records[str(row["orf_id"])] = SeqRecord(
                Seq(str(row["peptide_seq"])),
                id=str(row["orf_id"]),
                description="",
            )

    df = pd.DataFrame(row_map.values())
    if df.empty:
        df = pd.DataFrame(
            columns=[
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
            ]
        )
    df = df.sort_values(
        ["contig_id", "strand", "frame", "nt_start_orf", "orf_id"], kind="mergesort"
    )
    validate_orfs_tsv(df)

    out_faa.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    with out_faa.open("w", encoding="utf-8") as handle:
        SeqIO.write(
            sorted(fasta_records.values(), key=lambda rec: rec.id), handle, "fasta"
        )
    df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    harvest_orfs(
        Path(snakemake.input.contigs_fna),
        Path(snakemake.input.contigs_tsv),
        Path(snakemake.input.cds_tsv),
        Path(snakemake.output.orfs_faa),
        Path(snakemake.output.orfs_tsv),
        int(snakemake.params.min_aa),
        int(snakemake.params.max_aa),
        bool(snakemake.params.include_cds),
        {str(codon).upper() for codon in snakemake.params.start_codons},
        int(snakemake.params.genetic_table),
    )
