"""
License: MIT
Author: Magnus Ohle
"""

import sqlite3
import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def write_recurrence_report(
    db_path: Path, out_tsv: Path, min_genomes: int = 2, min_aa_len: int = 30
) -> None:
    validate_orf_index_sqlite(db_path)

    conn = sqlite3.connect(db_path)
    query = """
        SELECT
            peptide_hash,
            peptide_seq,
            MAX(aa_len) AS aa_len,
            COUNT(DISTINCT genome_id) AS genome_count,
            COUNT(*) AS occurrence_count,
            COUNT(DISTINCT genome_id) * COUNT(*) AS recurrence_score
        FROM orfs
        GROUP BY peptide_hash, peptide_seq
        HAVING COUNT(DISTINCT genome_id) >= ? AND MAX(aa_len) >= ?
        ORDER BY recurrence_score DESC, genome_count DESC, occurrence_count DESC, peptide_hash ASC
    """
    rows = conn.execute(query, (int(min_genomes), int(min_aa_len))).fetchall()
    conn.close()

    report = pd.DataFrame(
        rows,
        columns=[
            "peptide_hash",
            "peptide_seq",
            "aa_len",
            "genome_count",
            "occurrence_count",
            "recurrence_score",
        ],
    )

    if report.empty:
        report = pd.DataFrame(
            columns=[
                "peptide_hash",
                "peptide_seq",
                "aa_len",
                "genome_count",
                "occurrence_count",
                "recurrence_score",
            ]
        )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    report.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    write_recurrence_report(
        db_path=Path(snakemake.input.db),
        out_tsv=Path(snakemake.output.tsv),
        min_genomes=int(snakemake.params.min_reporting_genomes),
        min_aa_len=int(snakemake.params.min_reporting_aa),
    )
