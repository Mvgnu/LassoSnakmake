import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import validate_orfs_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def summarize_orfs(orfs_tsv: Path, out_tsv: Path) -> None:
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    if not orfs.empty:
        validate_orfs_tsv(orfs)

    rows: list[dict[str, object]] = []
    for genome_id, subset in orfs.groupby("genome_id", sort=True):
        aa_len = subset["aa_len"].astype(int)
        start_codons = subset["start_codon_triplet"].astype(str).str.upper()
        strand = subset["strand"].astype(str)
        rows.append(
            {
                "genome_id": str(genome_id),
                "total_orfs": int(len(subset)),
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
        )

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
    summarize_orfs(Path(snakemake.input.orfs_tsv), Path(snakemake.output.tsv))
