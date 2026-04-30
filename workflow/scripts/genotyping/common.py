"""
License: MIT
Author: Magnus Ohle
"""

import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Iterable

import pandas as pd


def require_binary(name_or_path: str) -> str:
    token = str(name_or_path).strip()
    if not token:
        raise RuntimeError("Missing required executable token")
    if "/" in token:
        if not Path(token).exists():
            raise RuntimeError(f"Required executable path not found: {token}")
        return token
    resolved = shutil.which(token)
    if not resolved:
        raise RuntimeError(f"Required executable not found in PATH: {token}")
    return resolved


def run_checked(cmd: list[str], *, stdin=None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd,
        check=True,
        text=True,
        capture_output=True,
        stdin=stdin,
    )


def run_pipe(cmd1: list[str], cmd2: list[str]) -> None:
    with subprocess.Popen(
        cmd1, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=False
    ) as p1:
        with subprocess.Popen(
            cmd2,
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=False,
        ) as p2:
            if p1.stdout is not None:
                p1.stdout.close()
            _, err2 = p2.communicate()
        _, err1 = p1.communicate()
        if p1.returncode != 0:
            raise RuntimeError(
                f"Pipeline command failed ({' '.join(cmd1)}): {(err1 or b'').decode('utf-8', 'ignore')}"
            )
        if p2.returncode != 0:
            raise RuntimeError(
                f"Pipeline command failed ({' '.join(cmd2)}): {(err2 or b'').decode('utf-8', 'ignore')}"
            )


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    ensure_parent(path)
    df.to_csv(path, sep="\t", index=False)


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(payload: dict, path: Path) -> None:
    ensure_parent(path)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


def parse_bed_intervals(path: Path) -> dict[str, list[tuple[int, int]]]:
    out: dict[str, list[tuple[int, int]]] = {}
    if not path.exists():
        raise FileNotFoundError(f"BED file not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                raise ValueError(
                    f"Invalid BED line {line_no} in {path}: expected at least 3 tab-separated fields"
                )
            contig_id = str(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            if end <= start:
                raise ValueError(
                    f"Invalid BED interval at {path}:{line_no} ({start}, {end})"
                )
            out.setdefault(contig_id, []).append((start, end))
    for contig_id in list(out.keys()):
        out[contig_id] = sorted(out[contig_id], key=lambda item: (item[0], item[1]))
    return out


def parse_sample_bed_intervals(
    path: Path,
) -> dict[tuple[str, str], list[tuple[int, int]]]:
    out: dict[tuple[str, str], list[tuple[int, int]]] = {}
    if not path.exists():
        raise FileNotFoundError(f"BED file not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise ValueError(
                    f"Invalid sample BED line {line_no} in {path}: expected at least 4 tab-separated fields"
                )
            sample_id = str(parts[0]).strip()
            contig_id = str(parts[1]).strip()
            if not sample_id or not contig_id:
                raise ValueError(
                    f"Invalid sample BED line {line_no} in {path}: sample_id and contig_id must be non-empty"
                )
            start = int(parts[2])
            end = int(parts[3])
            if end <= start:
                raise ValueError(
                    f"Invalid sample BED interval at {path}:{line_no} ({start}, {end})"
                )
            out.setdefault((sample_id, contig_id), []).append((start, end))
    for key in list(out.keys()):
        out[key] = sorted(out[key], key=lambda item: (item[0], item[1]))
    return out


def interval_overlaps(
    start: int, end: int, intervals: Iterable[tuple[int, int]]
) -> bool:
    for left, right in intervals:
        if right <= start:
            continue
        if left >= end:
            return False
        if left < end and right > start:
            return True
    return False
