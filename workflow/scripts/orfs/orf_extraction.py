"""
License: MIT
Author: Magnus Ohle
"""

"""ORF extraction utilities for 6-frame translation."""

from typing import Iterator

from Bio.Seq import Seq
from workflow.contracts.orf_types import TransientORF
from workflow.scripts.utils.translation import (
    DEFAULT_GENETIC_TABLE,
    translate_bacterial,
)


def _to_genomic_coords(
    strand: str,
    frame: int,
    nt_start: int,
    nt_end: int,
    window_start: int,
    window_end: int,
) -> tuple[int, int, int]:
    if strand == "+":
        return window_start + nt_start, window_start + nt_end, frame
    genomic_start = window_end - nt_end
    genomic_end = window_end - nt_start
    return genomic_start, genomic_end, frame


def _emit_orf(
    sequence: Seq,
    strand: str,
    frame: int,
    nt_start: int,
    nt_end: int,
    window_start: int,
    window_end: int,
    min_aa: int,
    max_aa: int,
    has_start_codon: bool,
    stop_codon_present: bool,
    start_codon: str,
    start_codons: set[str],
    genetic_table: int,
) -> TransientORF | None:
    nt_len = nt_end - nt_start
    if nt_len < 3:
        return None
    aa_len = nt_len // 3
    if aa_len < min_aa or aa_len > max_aa:
        return None

    dna_slice = sequence[nt_start:nt_end]
    protein_seq = translate_bacterial(
        str(dna_slice),
        start_codon_to_met=True,
        table=int(genetic_table),
        start_codons=start_codons,
    )

    genomic_start, genomic_end, frame_id = _to_genomic_coords(
        strand, frame, nt_start, nt_end, window_start, window_end
    )

    return TransientORF(
        dna=str(dna_slice),
        protein=protein_seq,
        strand=strand,
        frame=frame_id,
        genomic_start=genomic_start,
        genomic_end=genomic_end,
        aa_len=aa_len,
        nt_len=nt_len,
        start_codon=start_codon,
        has_start_codon=has_start_codon,
        stop_codon_present=stop_codon_present,
    )


def chunk_orfs(
    sequence: Seq,
    strand: str,
    window_start: int,
    window_end: int,
    min_aa: int,
    max_aa: int,
    start_codons: set[str],
    genetic_table: int = DEFAULT_GENETIC_TABLE,
) -> Iterator[TransientORF]:
    seq_str = str(sequence).upper()
    effective_start_codons = set(start_codons)

    # iterate over all 3 frames "shifting" over the string
    for frame in (0, 1, 2):
        # basically just concatenate the "frame" and we got the frame string
        frame_seq = seq_str[frame:]
        # trim to nearest multiple of 3
        frame_len = len(frame_seq) - (len(frame_seq) % 3)
        # skip if less than 3, this likely never happens
        if frame_len < 3:
            continue
        # concatenate end by the multiple of 3 giving us the processable string
        frame_seq = frame_seq[:frame_len]

        # find all start codons by iterating over triplets and storing the offset as their "position" in the sequence
        start_positions = [
            offset
            for offset in range(0, frame_len, 3)
            if frame_seq[offset : offset + 3] in effective_start_codons
        ]

        # translate the full sequence and find "*" which informs the offset of stop codons based the genetic_table
        protein = str(Seq(frame_seq).translate(table=int(genetic_table)))
        stop_positions = [idx * 3 for idx, aa in enumerate(protein) if aa == "*"]

        cursor = 0
        # loop over stops
        for stop_nt in stop_positions:
            # previously "used" start codons get skipped
            prev = cursor
            # iterate over start positions as and increment cursor as long as
            # next start position offset is smaller than currently watched stop offset
            while cursor < len(start_positions) and start_positions[cursor] < stop_nt:
                cursor += 1
            if cursor == prev:
                continue

            nt_end = frame + stop_nt
            # emit all orfs using the range of start positions collected in previous step
            for start_offset in start_positions[prev:cursor]:
                nt_start = frame + start_offset
                emitted = _emit_orf(
                    sequence,
                    strand,
                    frame,
                    nt_start,
                    nt_end,
                    window_start,
                    window_end,
                    min_aa,
                    max_aa,
                    has_start_codon=True,
                    stop_codon_present=True,
                    start_codon=frame_seq[start_offset : start_offset + 3],
                    start_codons=effective_start_codons,
                    genetic_table=int(genetic_table),
                )
                if emitted is not None:
                    yield emitted

        # Start-to-stop ORF policy: no leader/tail fragment emission.
