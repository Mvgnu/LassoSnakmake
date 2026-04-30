"""
License: MIT
Author: Magnus Ohle
"""

import json
import logging
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.genotyping.common import ensure_parent, require_binary, write_tsv

OUTPUT_COLUMNS = [
    "cds_id",
    "library_id",
    "hmm_id",
    "evalue",
    "bitscore",
    "notes",
]


def _iter_enabled_hmms(raw_hmms: object) -> list[dict[str, object]]:
    enabled: list[dict[str, object]] = []
    for raw in list(raw_hmms or []):
        if not isinstance(raw, dict):
            continue
        path = raw.get("path")
        if path is None or str(path).strip() == "":
            continue
        use_for = {str(value).strip() for value in list(raw.get("use_for", []))}
        if not ({"family", "conservation"} & use_for):
            continue
        engine = str(raw.get("engine", "hmmer")).strip().lower()
        if engine != "hmmer":
            continue
        enabled.append(dict(raw))
    return enabled


def _parse_tblout(tbl_path: Path, library_id: str) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for raw in tbl_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            raise ValueError(f"Malformed hmmsearch --tblout line: {line}")
        rows.append(
            {
                "cds_id": str(fields[0]),
                "library_id": library_id,
                "hmm_id": str(fields[2]),
                "evalue": float(fields[4]),
                "bitscore": float(fields[5]),
                "notes": "",
            }
        )
    return rows


def scan_domains_hmmer(
    proteome_faa: Path,
    out_tsv: Path,
    *,
    hmms: list[dict[str, object]],
    hmmsearch_bin: str,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    active_hmms = _iter_enabled_hmms(hmms)
    if not active_hmms:
        write_tsv(pd.DataFrame(columns=OUTPUT_COLUMNS), out_tsv)
        return

    hmmsearch = require_binary(hmmsearch_bin)
    rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="cds_hmmer_scan_") as tmp_dir_str:
        work_dir = Path(tmp_dir_str)
        for library in active_hmms:
            library_id = str(library.get("id", "hmm_library"))
            hmm_path = Path(str(library["path"])).expanduser().resolve()
            if not hmm_path.exists():
                raise FileNotFoundError(
                    f"Configured HMM library does not exist: {hmm_path}"
                )
            tblout = work_dir / f"{library_id}.tblout"
            logging.info("Running hmmsearch for library %s (%s)", library_id, hmm_path)
            cmd = [
                str(hmmsearch),
                "--noali",
                "--cpu",
                "1",
                "--tblout",
                str(tblout),
                str(hmm_path),
                str(proteome_faa),
            ]
            subprocess.run(cmd, check=True)
            cutoff = float(library.get("evalue", 1e-5))
            for row in _parse_tblout(tblout, library_id):
                if float(row["evalue"]) <= cutoff:
                    rows.append(row)

    out_df = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    if not out_df.empty:
        out_df = out_df.sort_values(
            ["cds_id", "library_id", "evalue", "bitscore", "hmm_id"],
            ascending=[True, True, True, False, True],
            kind="mergesort",
        ).reset_index(drop=True)
    write_tsv(out_df, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    scan_domains_hmmer(
        proteome_faa=Path(snakemake.input.proteome_faa),
        out_tsv=Path(snakemake.output.domain_hits_tsv),
        hmms=[dict(value) for value in json.loads(str(snakemake.params.hmms_json))],
        hmmsearch_bin=str(snakemake.params.hmmsearch_bin),
    )
