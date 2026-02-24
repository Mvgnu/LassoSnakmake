"""ORF extraction utilities for 6-frame translation."""

from typing import Iterator

from Bio.Seq import Seq

try:
    from .schemas import TransientORF
    from .translation import BACTERIAL_CODON_TABLE, START_CODONS, translate_bacterial
except ImportError:
    from schemas import TransientORF
    from translation import BACTERIAL_CODON_TABLE, START_CODONS, translate_bacterial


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
) -> TransientORF | None:
    nt_len = nt_end - nt_start
    if nt_len < 3:
        return None
    aa_len = nt_len // 3
    if aa_len < min_aa or aa_len > max_aa:
        return None

    dna_slice = sequence[nt_start:nt_end]
    protein_seq = translate_bacterial(str(dna_slice), start_codon_to_met=True)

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
    start_codons: set[str] | None = None,
) -> Iterator[TransientORF]:
    seq_str = str(sequence).upper()
    effective_start_codons = set(START_CODONS if start_codons is None else start_codons)

    for frame in (0, 1, 2):
        frame_seq = seq_str[frame:]
        frame_len = len(frame_seq) - (len(frame_seq) % 3)
        if frame_len < 3:
            continue
        frame_seq = frame_seq[:frame_len]

        start_positions = [
            offset
            for offset in range(0, frame_len, 3)
            if frame_seq[offset : offset + 3] in effective_start_codons
        ]

        protein = str(Seq(frame_seq).translate(table=BACTERIAL_CODON_TABLE))
        stop_positions = [idx * 3 for idx, aa in enumerate(protein) if aa == "*"]

        # Emit full ORFs ending at stop codons.
        cursor = 0
        for stop_nt in stop_positions:
            prev = cursor
            while cursor < len(start_positions) and start_positions[cursor] < stop_nt:
                cursor += 1
            if cursor == prev:
                continue

            nt_end = frame + stop_nt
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
                )
                if emitted is not None:
                    yield emitted

        # Emit tail fragments: start codon exists but no in-frame stop until contig end.
        if start_positions:
            last_stop = stop_positions[-1] if stop_positions else -3
            trailing_starts = [start for start in start_positions if start > last_stop]
            nt_tail_end = frame + frame_len
            for start_offset in trailing_starts:
                nt_start = frame + start_offset
                emitted = _emit_orf(
                    sequence,
                    strand,
                    frame,
                    nt_start,
                    nt_tail_end,
                    window_start,
                    window_end,
                    min_aa,
                    max_aa,
                    has_start_codon=True,
                    stop_codon_present=False,
                    start_codon=frame_seq[start_offset : start_offset + 3],
                )
                if emitted is not None:
                    yield emitted

        # Emit leader fragment if sequence starts inside a coding run before first stop.
        if stop_positions:
            first_stop = stop_positions[0]
            nt_end = frame + first_stop
            emitted = _emit_orf(
                sequence,
                strand,
                frame,
                frame,
                nt_end,
                window_start,
                window_end,
                min_aa,
                max_aa,
                has_start_codon=False,
                stop_codon_present=True,
                start_codon="",
            )
            if emitted is not None:
                yield emitted
