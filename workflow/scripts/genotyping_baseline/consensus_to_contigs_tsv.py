"""
License: MIT
Author: Magnus Ohle
"""

import hashlib
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_contigs_tsv
from workflow.scripts.genotyping.common import write_tsv


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_contigs_tsv(consensus_fna: Path, out_contigs_tsv: Path) -> None:
    rows: list[dict[str, object]] = []
    for record in SeqIO.parse(str(consensus_fna), "fasta"):
        contig_id = str(record.id)
        if "::" not in contig_id:
            raise ValueError(
                f"Consensus FASTA id is not namespaced as sample::contig: {contig_id}"
            )
        genome_id = contig_id.split("::", 1)[0]
        sequence = str(record.seq).upper()
        rows.append(
            {
                "genome_id": genome_id,
                "contig_id": contig_id,
                "contig_len_nt": int(len(sequence)),
                "source_path": str(consensus_fna),
                "contig_sha256": _sha256(sequence),
            }
        )
    if not rows:
        raise ValueError(f"Consensus FASTA contains no records: {consensus_fna}")
    df = pd.DataFrame(rows).sort_values(["contig_id"], kind="mergesort")
    validate_contigs_tsv(df)
    write_tsv(df, out_contigs_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    write_contigs_tsv(
        consensus_fna=Path(snakemake.input.consensus_fna),
        out_contigs_tsv=Path(snakemake.output.contigs_tsv),
    )
