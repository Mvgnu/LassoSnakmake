"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_orfs_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _summarize_shard(shard_tsv: Path) -> dict[str, object] | None:
    orfs = pd.read_csv(shard_tsv, sep="\t", keep_default_na=False)
    if orfs.empty:
        return None
    validate_orfs_tsv(orfs)
    genome_ids = sorted(orfs["genome_id"].astype(str).unique().tolist())
    if len(genome_ids) != 1:
        raise ValueError(
            f"ORF shard must contain exactly one genome_id, found {genome_ids} in {shard_tsv}"
        )
    genome_id = genome_ids[0]
    aa_len = orfs["aa_len"].astype(int)
    start_codons = orfs["start_codon_triplet"].astype(str).str.upper()
    strand = orfs["strand"].astype(str)
    return {
        "genome_id": genome_id,
        "total_orfs": int(len(orfs)),
        "mean_aa_len": float(aa_len.mean()),
        "median_aa_len": float(aa_len.median()),
        "min_aa_len": int(aa_len.min()),
        "max_aa_len": int(aa_len.max()),
        "fwd_strand": int((strand == "+").sum()),
        "rev_strand": int((strand == "-").sum()),
        "ATG_starts": int((start_codons == "ATG").sum()),
        "GTG_starts": int((start_codons == "GTG").sum()),
        "TTG_starts": int((start_codons == "TTG").sum()),
    }


def summarize_orfs(shard_tsvs: list[Path], out_tsv: Path) -> None:
    rows: list[dict[str, object]] = []
    for shard_tsv in sorted(shard_tsvs, key=str):
        row = _summarize_shard(shard_tsv)
        if row is not None:
            rows.append(row)

    summary = pd.DataFrame(rows)
    if summary.empty:
        summary = pd.DataFrame(
            columns=[
                "genome_id",
                "total_orfs",
                "mean_aa_len",
                "median_aa_len",
                "min_aa_len",
                "max_aa_len",
                "fwd_strand",
                "rev_strand",
                "ATG_starts",
                "GTG_starts",
                "TTG_starts",
            ]
        )
    else:
        summary = summary.sort_values(["genome_id"], kind="mergesort")

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    summarize_orfs(
        [Path(str(path)) for path in snakemake.input.shard_tsvs],
        Path(snakemake.output.tsv),
    )
