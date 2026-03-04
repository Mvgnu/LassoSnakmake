"""Stable ID builders used across domains."""


import hashlib
from typing import Iterable


def _digest(parts: Iterable[object], digest_size: int = 16) -> str:
    payload = "|".join(str(part) for part in parts)
    return hashlib.blake2b(payload.encode("utf-8"), digest_size=digest_size).hexdigest()


def peptide_hash(peptide_seq: str) -> str:
    """Stable peptide digest used as identity key across ORF and mapping domains."""
    clean = (peptide_seq or "").strip().upper()
    return _digest([clean])


def orf_id(
    genome_id: str,
    contig_id: str,
    strand: str,
    frame: int,
    nt_start_orf: int,
    nt_end_orf: int,
    peptide_hash_value: str,
) -> str:
    return _digest(
        [genome_id, contig_id, strand, int(frame), int(nt_start_orf), int(nt_end_orf), peptide_hash_value]
    )


def candidate_id(
    genome_id: str,
    contig_id: str,
    strand: str,
    frame: int,
    nt_start_core: int,
    nt_end_core: int,
    peptide_seq: str,
    anchor_id: str,
) -> str:
    return _digest(
        [
            genome_id,
            contig_id,
            strand,
            int(frame),
            int(nt_start_core),
            int(nt_end_core),
            (peptide_seq or "").upper(),
            anchor_id,
        ]
    )
