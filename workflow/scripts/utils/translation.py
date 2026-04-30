"""
License: MIT
Author: Magnus Ohle
"""

#!/usr/bin/env python3
"""Bacterial translation helpers backed by Biopython translation."""

from Bio.Seq import Seq

# Default Biopython translation table id.
# Pipeline callers should pass config.genetic_table explicitly to avoid hidden assumptions.
DEFAULT_GENETIC_TABLE = 11


def is_alt_start_codon(codon: str, start_codons: set[str]) -> bool:
    codon_norm = codon.upper()
    return codon_norm in start_codons and codon_norm != "ATG"


def translate_bacterial(
    dna: str | Seq,
    start_codon_to_met: bool = True,
    table: int = DEFAULT_GENETIC_TABLE,
    start_codons: set[str] | None = None,
) -> str:
    """Translate DNA using the requested table and optional configured alt-start semantics."""
    dna_str = str(dna).upper()
    if len(dna_str) < 3:
        return ""

    protein = str(Seq(dna_str).translate(table=table))

    if protein.endswith("*"):
        protein = protein[:-1]

    if start_codon_to_met and protein:
        if start_codons is None:
            raise ValueError(
                "translate_bacterial requires explicit start_codons when start_codon_to_met=True"
            )
        if is_alt_start_codon(dna_str[:3], start_codons):
            protein = "M" + protein[1:]

    return protein
