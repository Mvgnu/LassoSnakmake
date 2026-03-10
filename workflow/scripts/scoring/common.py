import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_columns

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

ORF_SCORE_COLUMNS = [
    "orf_id",
    "genome_id",
    "contig_id",
    "strand",
    "frame",
    "nt_start_orf",
    "nt_end_orf",
    "peptide_seq",
]


def load_orfs_for_genome(orfs_tsv: Path, genome_id: str) -> pd.DataFrame:
    header = pd.read_csv(orfs_tsv, sep="\t", nrows=0)
    validate_columns(header, "orfs")

    parts: list[pd.DataFrame] = []
    for chunk in pd.read_csv(orfs_tsv, sep="\t", usecols=ORF_SCORE_COLUMNS, chunksize=8192):
        subset = chunk[chunk["genome_id"].astype(str) == str(genome_id)].copy()
        if not subset.empty:
            parts.append(subset)

    if not parts:
        raise ValueError(f"No ORFs found for genome_id={genome_id}")

    return pd.concat(parts, ignore_index=True).sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )


def write_orf_fasta(orfs: pd.DataFrame, out_faa: Path) -> None:
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    with out_faa.open("w", encoding="utf-8") as handle:
        for row in orfs.itertuples(index=False):
            handle.write(f">{str(row.orf_id)}\n{str(row.peptide_seq).strip().upper().replace('*', '')}\n")
