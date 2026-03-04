import sqlite3
import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite
from workflow.contracts.tsv import validate_orfs_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _init_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        PRAGMA journal_mode=WAL;
        CREATE TABLE IF NOT EXISTS metadata (
            schema_version TEXT NOT NULL,
            created_utc TEXT NOT NULL
        );

        CREATE TABLE IF NOT EXISTS orfs (
            orf_id TEXT PRIMARY KEY,
            peptide_hash TEXT NOT NULL,
            peptide_seq TEXT NOT NULL,
            genome_id TEXT NOT NULL,
            contig_id TEXT NOT NULL,
            strand TEXT NOT NULL,
            frame INTEGER NOT NULL,
            nt_start_orf INTEGER NOT NULL,
            nt_end_orf INTEGER NOT NULL,
            aa_len INTEGER NOT NULL,
            start_codon_triplet TEXT,
            has_start_codon INTEGER NOT NULL,
            stop_codon_present INTEGER NOT NULL,
            source TEXT NOT NULL
        );

        CREATE INDEX IF NOT EXISTS idx_orfs_peptide_hash ON orfs(peptide_hash);
        CREATE INDEX IF NOT EXISTS idx_orfs_contig_coords ON orfs(contig_id, nt_start_orf, nt_end_orf);
        """
    )


def build_index(orfs_tsv: Path, db_path: Path, recurrence_tsv: Path) -> None:
    df = pd.read_csv(orfs_tsv, sep="\t")
    if not df.empty:
        validate_orfs_tsv(df)
    db_path.parent.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(db_path)
    _init_schema(conn)
    conn.execute("DELETE FROM metadata")
    conn.execute("DELETE FROM orfs")
    conn.execute(
        "INSERT INTO metadata(schema_version, created_utc) VALUES (?, datetime('now'))",
        ("v2",),
    )

    if not df.empty:
        records = [
            (
                row.orf_id,
                row.peptide_hash,
                row.peptide_seq,
                row.genome_id,
                row.contig_id,
                row.strand,
                int(row.frame),
                int(row.nt_start_orf),
                int(row.nt_end_orf),
                int(row.aa_len),
                row.start_codon_triplet if pd.notna(row.start_codon_triplet) else None,
                int(bool(row.has_start_codon)),
                int(bool(row.stop_codon_present)),
                row.source,
            )
            for row in df.itertuples(index=False)
        ]
        conn.executemany(
            """
            INSERT INTO orfs (
                orf_id, peptide_hash, peptide_seq, genome_id, contig_id, strand, frame,
                nt_start_orf, nt_end_orf, aa_len, start_codon_triplet, has_start_codon,
                stop_codon_present, source
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            records,
        )

    conn.commit()
    conn.close()
    validate_orf_index_sqlite(db_path)

    if df.empty:
        recurrence = pd.DataFrame(
            columns=["peptide_hash", "peptide_seq", "genome_count", "occurrence_count"]
        )
    else:
        recurrence = (
            df.groupby(["peptide_hash", "peptide_seq"], as_index=False)
            .agg(
                genome_count=(
                    "genome_id",
                    lambda values: int(pd.Series(values).nunique()),
                ),
                occurrence_count=("orf_id", "count"),
            )
            .sort_values(
                ["genome_count", "occurrence_count", "peptide_hash"],
                ascending=[False, False, True],
                kind="mergesort",
            )
        )

    recurrence_tsv.parent.mkdir(parents=True, exist_ok=True)
    recurrence.to_csv(recurrence_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_index(
        Path(snakemake.input.orfs_tsv),
        Path(snakemake.output.db),
        Path(snakemake.output.recurrence_tsv),
    )
