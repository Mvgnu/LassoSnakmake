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


def merge_orf_shards(
    shard_tsvs: list[Path],
    shard_faas: list[Path],
    out_tsv: Path,
    out_faa: Path,
) -> None:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)

    wrote_header = False
    for shard_tsv in sorted(shard_tsvs, key=str):
        shard = pd.read_csv(shard_tsv, sep="\t", keep_default_na=False)
        if not shard.empty:
            validate_orfs_tsv(shard)
        shard.to_csv(
            out_tsv,
            sep="\t",
            index=False,
            mode="a" if wrote_header else "w",
            header=not wrote_header,
        )
        wrote_header = True

    if not wrote_header:
        pd.DataFrame(
            columns=[
                "orf_id",
                "peptide_hash",
                "genome_id",
                "contig_id",
                "strand",
                "frame",
                "nt_start_orf",
                "nt_end_orf",
                "aa_len",
                "start_codon_triplet",
                "has_start_codon",
                "stop_codon_present",
                "source",
                "peptide_seq",
            ]
        ).to_csv(out_tsv, sep="\t", index=False)

    with out_faa.open("w", encoding="utf-8") as handle:
        for shard_faa in sorted(shard_faas, key=str):
            with shard_faa.open("r", encoding="utf-8") as shard_handle:
                for line in shard_handle:
                    handle.write(line)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    merge_orf_shards(
        shard_tsvs=[Path(str(path)) for path in snakemake.input.shard_tsvs],
        shard_faas=[Path(str(path)) for path in snakemake.input.shard_faas],
        out_tsv=Path(str(snakemake.output.orfs_tsv)),
        out_faa=Path(str(snakemake.output.orfs_faa)),
    )
