"""
License: MIT
Author: Magnus Ohle
"""

import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_hmm_orf_scores_tsv
from workflow.scripts.scoring.common import load_orf_shard, write_orf_fasta

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@dataclass(frozen=True, slots=True)
class HMMHit:
    orf_id: str
    evalue: float
    bitscore: float


def _run_hmmsearch(
    hmm_profile: Path,
    orf_faa: Path,
    out_tbl: Path,
    hmmsearch_bin: str,
) -> None:
    cmd = [
        str(hmmsearch_bin),
        "--noali",
        "--cpu",
        "1",
        "--tblout",
        str(out_tbl),
        str(hmm_profile),
        str(orf_faa),
    ]
    subprocess.run(cmd, check=True)


def _parse_tblout(tbl_path: Path) -> dict[str, HMMHit]:
    hits: dict[str, HMMHit] = {}
    for raw in tbl_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            raise ValueError(f"Malformed hmmsearch --tblout line: {line}")
        orf_id = str(fields[0])
        evalue = float(fields[4])
        bitscore = float(fields[5])
        prev = hits.get(orf_id)
        if (
            prev is None
            or (bitscore > prev.bitscore)
            or (bitscore == prev.bitscore and evalue < prev.evalue)
        ):
            hits[orf_id] = HMMHit(orf_id=orf_id, evalue=evalue, bitscore=bitscore)
    return hits


def score_hmm_orfs(
    orfs_tsv: Path,
    genome_id: str,
    out_tsv: Path,
    hmm_profile: Path,
    evalue_cutoff: float,
    hmmsearch_bin: str = "hmmsearch",
) -> None:
    orfs = load_orf_shard(orfs_tsv=orfs_tsv, genome_id=genome_id)

    work_dir = out_tsv.parent / ".hmm_score"
    orf_faa = work_dir / f"{genome_id}.faa"
    tblout = work_dir / f"{genome_id}.tblout"
    write_orf_fasta(orfs=orfs, out_faa=orf_faa)
    _run_hmmsearch(
        hmm_profile=hmm_profile,
        orf_faa=orf_faa,
        out_tbl=tblout,
        hmmsearch_bin=hmmsearch_bin,
    )
    hits = _parse_tblout(tblout)

    rows: list[dict[str, object]] = []
    for row in orfs.itertuples(index=False):
        hit = hits.get(str(row.orf_id))
        rows.append(
            {
                "orf_id": str(row.orf_id),
                "genome_id": str(row.genome_id),
                "contig_id": str(row.contig_id),
                "strand": str(row.strand),
                "frame": int(row.frame),
                "nt_start_orf": int(row.nt_start_orf),
                "nt_end_orf": int(row.nt_end_orf),
                "peptide_seq": str(row.peptide_seq),
                "hmm_hit": hit is not None
                and float(hit.evalue) <= float(evalue_cutoff),
                "hmm_evalue": "" if hit is None else float(hit.evalue),
                "hmm_bitscore": "" if hit is None else float(hit.bitscore),
            }
        )

    out_df = pd.DataFrame(rows).sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    validate_hmm_orf_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


_snakemake_obj = globals().get("snakemake")
if _snakemake_obj is not None:
    log_entries = getattr(_snakemake_obj, "log", [])
    if log_entries:
        sys.stderr = sys.stdout = open(str(log_entries[0]), "w", encoding="utf-8")
    score_hmm_orfs(
        orfs_tsv=Path(str(getattr(getattr(_snakemake_obj, "input"), "orfs_tsv"))),
        genome_id=str(getattr(getattr(_snakemake_obj, "wildcards"), "genome_id")),
        out_tsv=Path(str(getattr(getattr(_snakemake_obj, "output"), "tsv"))),
        hmm_profile=Path(str(getattr(getattr(_snakemake_obj, "input"), "hmm_profile"))),
        evalue_cutoff=float(
            getattr(getattr(_snakemake_obj, "params"), "evalue_cutoff")
        ),
        hmmsearch_bin=str(getattr(getattr(_snakemake_obj, "params"), "hmmsearch_bin")),
    )
