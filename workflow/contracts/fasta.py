"""FASTA header validation utilities."""


from typing import Iterable


def parse_kv_header(header: str) -> dict[str, str]:
    tokens = [token for token in str(header).split("|") if token]
    parsed: dict[str, str] = {}
    for token in tokens:
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        parsed[key] = value
    return parsed


def validate_fasta_headers(headers: Iterable[str], required_keys: set[str]) -> None:
    for header in headers:
        payload = parse_kv_header(header)
        missing = sorted(required_keys - set(payload.keys()))
        if missing:
            raise ValueError(f"Missing FASTA header keys {missing} in '{header}'")
