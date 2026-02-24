"""Coordinate validation helpers (0-based half-open)."""



def validate_interval(nt_start: int, nt_end: int) -> None:
    if int(nt_start) < 0:
        raise ValueError(f"nt_start must be >= 0, got {nt_start}")
    if int(nt_end) < 0:
        raise ValueError(f"nt_end must be >= 0, got {nt_end}")
    if int(nt_end) < int(nt_start):
        raise ValueError(f"nt_end must be >= nt_start, got start={nt_start}, end={nt_end}")


def validate_strand_frame(strand: str, frame: int) -> None:
    if strand not in {"+", "-"}:
        raise ValueError(f"strand must be '+' or '-', got {strand}")
    if int(frame) not in {0, 1, 2}:
        raise ValueError(f"frame must be 0, 1, or 2, got {frame}")
