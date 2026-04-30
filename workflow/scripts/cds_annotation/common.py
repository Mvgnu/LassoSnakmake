"""
License: MIT
Author: Magnus Ohle
"""

from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from workflow.scripts.genotyping.common import sha256_text

STRUCTURAL_CANDIDATE_COLUMNS = [
    "source_id",
    "source_kind",
    "structure_source",
    "structure_rank",
    "annotation_source",
    "annotation_rank",
    "genome_id",
    "contig_id",
    "record_id",
    "source_cds_id",
    "start0",
    "end0",
    "strand",
    "frame",
    "translation_table",
    "is_partial_5p",
    "is_partial_3p",
    "gene_id",
    "gene_symbol",
    "product",
    "family_id",
    "notes",
]


def build_contig_lookup(contigs_fna: Path) -> tuple[dict[str, str], dict[str, str]]:
    contigs: dict[str, str] = {}
    aliases: dict[str, str] = {}
    for record in SeqIO.parse(str(contigs_fna), "fasta"):
        contig_id = str(record.id)
        contigs[contig_id] = str(record.seq).upper()
        aliases[contig_id] = contig_id
        if "::" in contig_id:
            aliases[contig_id.split("::", 1)[1]] = contig_id
    return contigs, aliases


def text_or_empty(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    return str(value)


def oriented_cds_sequence(contig_seq: str, start0: int, end0: int, strand: str) -> str:
    sequence = contig_seq[start0:end0].upper()
    if strand == "-":
        return str(Seq(sequence).reverse_complement())
    return sequence


def normalize_triplet(value: str, *, from_start: bool) -> str:
    token = str(value).upper()
    if len(token) >= 3:
        return token[:3] if from_start else token[-3:]
    return token.ljust(3, "N")


def translate_cds_sequence(cds_sequence: str, translation_table: int) -> str:
    aa_sequence = str(
        Seq(cds_sequence).translate(table=int(translation_table), to_stop=False)
    )
    if aa_sequence.endswith("*"):
        aa_sequence = aa_sequence[:-1]
    return aa_sequence


def compute_has_internal_stop(cds_sequence: str, translation_table: int) -> bool:
    translated = str(
        Seq(cds_sequence).translate(table=int(translation_table), to_stop=False)
    )
    if not translated:
        return False
    return "*" in translated[:-1]


def compute_sequence_metrics(
    *,
    contig_seq: str,
    start0: int,
    end0: int,
    strand: str,
    translation_table: int,
) -> dict[str, object]:
    cds_sequence = oriented_cds_sequence(
        contig_seq=contig_seq,
        start0=int(start0),
        end0=int(end0),
        strand=strand,
    )
    aa_sequence = translate_cds_sequence(cds_sequence, int(translation_table))
    return {
        "cds_sequence": cds_sequence,
        "start_codon": normalize_triplet(cds_sequence, from_start=True),
        "stop_codon": normalize_triplet(cds_sequence, from_start=False),
        "has_internal_stop": compute_has_internal_stop(
            cds_sequence, int(translation_table)
        ),
        "cds_len_nt": int(len(cds_sequence)),
        "cds_sha256": sha256_text(cds_sequence),
        "aa_sequence": aa_sequence,
        "aa_len": int(len(aa_sequence)),
        "aa_sha256": sha256_text(aa_sequence),
    }


def three_prime_anchor(start0: int, end0: int, strand: str) -> int:
    return int(end0) if strand == "+" else int(start0)


def canonical_frame(start0: int, end0: int, strand: str) -> int:
    """Return the repo-wide 0-based translated frame for a contig-space CDS interval."""
    return int(start0) % 3 if strand == "+" else int(end0) % 3


def translation_frame_bucket(start0: int, end0: int, strand: str) -> int:
    return canonical_frame(start0, end0, strand)
