
import sqlite3
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.fasta import validate_fasta_headers
from workflow.contracts.ids import peptide_hash
from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite
from workflow.contracts.tsv import validate_occurrences_tsv, validate_precursor_dataset_tsv


def _iter_match_positions(haystack: str, needle: str) -> list[int]:
    out: list[int] = []
    pos = haystack.find(needle)
    while pos >= 0:
        out.append(pos)
        pos = haystack.find(needle, pos + 1)
    return out


def _core_coords(
    strand: str,
    nt_start_orf: int,
    nt_end_orf: int,
    aa_offset: int,
    peptide_len_aa: int,
) -> tuple[int, int]:
    core_nt_len = int(peptide_len_aa) * 3
    if strand == "+":
        start = int(nt_start_orf) + int(aa_offset) * 3
        end = start + core_nt_len
        return start, end

    end = int(nt_end_orf) - int(aa_offset) * 3
    start = end - core_nt_len
    return start, end


def _orf_type(row: pd.Series, aa_offset: int, peptide_len: int) -> str:
    is_full = aa_offset == 0 and peptide_len == int(row["aa_len"])
    if not is_full:
        return "internal_peptide"
    if not bool(row["has_start_codon"]):
        return "fragment_leader"
    if not bool(row["stop_codon_present"]):
        return "fragment_tail"
    return "full"


def map_peptides(
    peptides_tsv: Path,
    orf_db: Path,
    contigs_fna: Path,
    out_tsv: Path,
    out_fna: Path,
    source: str = "dataset",
) -> None:
    peptides_df = pd.read_csv(peptides_tsv, sep="\t")
    if "peptide_seq" not in peptides_df.columns:
        raise ValueError("peptides input must contain column 'peptide_seq'")

    if str(source) == "dataset":
        validate_precursor_dataset_tsv(peptides_df)
        id_col = "candidate_id"
    elif str(source) == "query":
        if "query_id" not in peptides_df.columns:
            raise ValueError("query mapping source requires 'query_id' column")
        id_col = "query_id"
    elif "candidate_id" in peptides_df.columns:
        id_col = "candidate_id"
    elif "query_id" in peptides_df.columns:
        id_col = "query_id"
    else:
        raise ValueError("peptides input must contain either 'candidate_id' or 'query_id'")
    validate_orf_index_sqlite(orf_db)

    with sqlite3.connect(orf_db) as conn:
        orfs = pd.read_sql_query("SELECT * FROM orfs ORDER BY contig_id, nt_start_orf, orf_id", conn)

    contigs = {record.id: str(record.seq).upper() for record in SeqIO.parse(str(contigs_fna), "fasta")}

    rows: list[dict[str, object]] = []
    headers: list[str] = []
    seq_records: list[SeqRecord] = []

    for peptide_row in peptides_df.itertuples(index=False):
        peptide = str(getattr(peptide_row, "peptide_seq"))
        if not peptide:
            continue
        output_id = str(getattr(peptide_row, id_col))

        for orf in orfs.itertuples(index=False):
            orf_peptide = str(orf.peptide_seq)
            positions = _iter_match_positions(orf_peptide, peptide)
            if not positions:
                continue

            for aa_offset in positions:
                nt_start_core, nt_end_core = _core_coords(
                    str(orf.strand),
                    int(orf.nt_start_orf),
                    int(orf.nt_end_orf),
                    int(aa_offset),
                    len(peptide),
                )

                start_codon_nt_pos: int | None
                if bool(orf.has_start_codon):
                    start_codon_nt_pos = int(orf.nt_start_orf) if str(orf.strand) == "+" else int(orf.nt_end_orf) - 3
                else:
                    start_codon_nt_pos = None

                otype = _orf_type(pd.Series(orf._asdict()), int(aa_offset), len(peptide))

                row = {
                    "candidate_id": output_id,
                    "peptide_seq": peptide,
                    "peptide_hash": peptide_hash(peptide),
                    "genome_id": str(orf.genome_id),
                    "contig_id": str(orf.contig_id),
                    "strand": str(orf.strand),
                    "frame": int(orf.frame),
                    "nt_start_core": int(nt_start_core),
                    "nt_end_core": int(nt_end_core),
                    "nt_start_orf": int(orf.nt_start_orf),
                    "nt_end_orf": int(orf.nt_end_orf),
                    "orf_type": otype,
                    "has_start_codon": bool(orf.has_start_codon),
                    "start_codon_triplet": str(orf.start_codon_triplet) if pd.notna(orf.start_codon_triplet) else None,
                    "start_codon_nt_pos": start_codon_nt_pos,
                    "orf_id": str(orf.orf_id),
                }
                if id_col == "query_id":
                    row["query_id"] = output_id
                rows.append(row)

    if rows:
        out_df = pd.DataFrame(rows)
        out_df = out_df.sort_values(["candidate_id", "contig_id", "nt_start_core", "orf_id"], kind="mergesort")
    else:
        out_df = pd.DataFrame(
            columns=[
                "candidate_id",
                "query_id",
                "peptide_seq",
                "peptide_hash",
                "genome_id",
                "contig_id",
                "strand",
                "frame",
                "nt_start_core",
                "nt_end_core",
                "nt_start_orf",
                "nt_end_orf",
                "orf_type",
                "has_start_codon",
                "start_codon_triplet",
                "start_codon_nt_pos",
                "orf_id",
            ]
        )

    validate_occurrences_tsv(out_df)

    for idx, row in enumerate(out_df.itertuples(index=False), start=1):
        contig_seq = contigs[str(row.contig_id)]
        dna = contig_seq[int(row.nt_start_orf) : int(row.nt_end_orf)]
        if str(row.strand) == "-":
            dna = str(Seq(dna).reverse_complement())

        header = (
            f"candidate_id={row.candidate_id}|contig_id={row.contig_id}|strand={row.strand}|"
            f"frame={row.frame}|nt_start_orf={row.nt_start_orf}|nt_end_orf={row.nt_end_orf}|"
            f"nt_start_core={row.nt_start_core}|nt_end_core={row.nt_end_core}|orf_id={row.orf_id}"
        )
        headers.append(header)
        seq_records.append(SeqRecord(Seq(dna), id=header, description=""))

    validate_fasta_headers(
        headers,
        {
            "candidate_id",
            "contig_id",
            "strand",
            "frame",
            "nt_start_orf",
            "nt_end_orf",
            "nt_start_core",
            "nt_end_core",
        },
    )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_fna.parent.mkdir(parents=True, exist_ok=True)

    out_df.to_csv(out_tsv, sep="\t", index=False)
    with out_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(seq_records, handle, "fasta")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    map_peptides(
        Path(snakemake.input.peptides_tsv),
        Path(snakemake.input.orf_db),
        Path(snakemake.input.contigs_fna),
        Path(snakemake.output.occurrences_tsv),
        Path(snakemake.output.windows_fna),
        source=str(snakemake.params.source),
    )
