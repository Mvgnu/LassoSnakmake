"""SQLite contract validators for pipeline databases."""

import sqlite3
from pathlib import Path


REQUIRED_ORF_TABLES = {"metadata", "orfs"}
REQUIRED_ORF_COLUMNS = {
    "orf_id",
    "peptide_hash",
    "peptide_seq",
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
}


def validate_orf_index_sqlite(db_path: Path) -> None:
    if not Path(db_path).exists():
        raise ValueError(f"orf_index sqlite not found: {db_path}")

    with sqlite3.connect(db_path) as conn:
        tables = {
            row[0]
            for row in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table'"
            ).fetchall()
        }
        missing_tables = sorted(REQUIRED_ORF_TABLES - tables)
        if missing_tables:
            raise ValueError(f"orf_index sqlite missing tables: {missing_tables}")

        columns = {
            row[1]
            for row in conn.execute("PRAGMA table_info(orfs)").fetchall()
        }
        missing_columns = sorted(REQUIRED_ORF_COLUMNS - columns)
        if missing_columns:
            raise ValueError(f"orf_index sqlite missing orfs columns: {missing_columns}")

        metadata = conn.execute("SELECT schema_version FROM metadata LIMIT 1").fetchone()
        if metadata is None:
            raise ValueError("orf_index sqlite metadata table is empty")
        if str(metadata[0]) != "v2":
            raise ValueError(f"orf_index sqlite schema_version must be 'v2', got {metadata[0]}")
