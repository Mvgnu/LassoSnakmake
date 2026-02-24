"""Data schemas for ORF extraction."""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class TransientORF:
    dna: str
    protein: str
    strand: str
    frame: int
    genomic_start: int
    genomic_end: int
    aa_len: int
    nt_len: int
    start_codon: str
    has_start_codon: bool
    stop_codon_present: bool
