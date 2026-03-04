"""Shared codon table helpers used by contracts and pipeline scripts."""

from Bio.Data import CodonTable


def codon_maps_for_table(
    genetic_table: int,
    include_stop_codons: bool = True,
) -> tuple[dict[str, str], dict[str, list[str]]]:
    table = CodonTable.unambiguous_dna_by_id[int(genetic_table)]
    codon_to_aa = dict(table.forward_table)
    if include_stop_codons:
        for codon in table.stop_codons:
            codon_to_aa[str(codon)] = "*"

    aa_to_codons: dict[str, list[str]] = {}
    for codon, aa in codon_to_aa.items():
        aa_to_codons.setdefault(str(aa), []).append(str(codon))
    for aa in list(aa_to_codons.keys()):
        aa_to_codons[aa] = sorted(aa_to_codons[aa])

    return codon_to_aa, aa_to_codons
