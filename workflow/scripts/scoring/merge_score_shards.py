"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import (
    validate_blast_orf_scores_tsv,
    validate_esm_orf_scores_tsv,
    validate_hmm_orf_scores_tsv,
    validate_rules_orf_scores_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


VALIDATORS = {
    "hmm_orf_scores": validate_hmm_orf_scores_tsv,
    "esm_orf_scores": validate_esm_orf_scores_tsv,
    "blast_orf_scores": validate_blast_orf_scores_tsv,
    "rules_orf_scores": validate_rules_orf_scores_tsv,
}


def merge_score_shards(shards: list[Path], out_tsv: Path, table_name: str) -> None:
    validator = VALIDATORS[table_name]
    parts = [
        pd.read_csv(path, sep="\t")
        for path in sorted(shards, key=lambda item: str(item))
    ]
    merged = pd.concat(parts, ignore_index=True)
    merged = merged.sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    validator(merged)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    merge_score_shards(
        shards=[Path(str(path)) for path in snakemake.input.shards],
        out_tsv=Path(str(snakemake.output.tsv)),
        table_name=str(snakemake.params.table_name),
    )
