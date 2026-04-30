"""
License: MIT
Author: Magnus Ohle
"""

import os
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
        """
    )


def _configure_build_connection(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        PRAGMA journal_mode=DELETE;
        PRAGMA synchronous=OFF;
        PRAGMA temp_store=MEMORY;
        PRAGMA cache_size=-200000;
        """
    )


def _create_indexes(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        CREATE INDEX IF NOT EXISTS idx_orfs_peptide_lookup ON orfs(peptide_hash, peptide_seq, genome_id);
        CREATE INDEX IF NOT EXISTS idx_orfs_contig_coords ON orfs(contig_id, nt_start_orf, nt_end_orf);
        """
    )


def _insert_shard(conn: sqlite3.Connection, shard_tsv: Path) -> None:
    shard = pd.read_csv(shard_tsv, sep="\t", keep_default_na=False)
    if shard.empty:
        return
    validate_orfs_tsv(shard)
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
        for row in shard.itertuples(index=False)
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


def build_index(shard_tsvs: list[Path], db_path: Path, recurrence_tsv: Path) -> None:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    recurrence_tsv.parent.mkdir(parents=True, exist_ok=True)
    tmp_db_path = db_path.with_name(f".{db_path.name}.tmp")
    tmp_recurrence_tsv = recurrence_tsv.with_name(f".{recurrence_tsv.name}.tmp")
    tmp_wal_path = tmp_db_path.with_name(f"{tmp_db_path.name}-wal")
    tmp_shm_path = tmp_db_path.with_name(f"{tmp_db_path.name}-shm")
    if tmp_db_path.exists():
        tmp_db_path.unlink()
    if tmp_recurrence_tsv.exists():
        tmp_recurrence_tsv.unlink()
    if tmp_wal_path.exists():
        tmp_wal_path.unlink()
    if tmp_shm_path.exists():
        tmp_shm_path.unlink()

    conn = sqlite3.connect(tmp_db_path)
    _configure_build_connection(conn)
    _init_schema(conn)
    conn.execute("DELETE FROM metadata")
    conn.execute("DELETE FROM orfs")
    conn.execute(
        "INSERT INTO metadata(schema_version, created_utc) VALUES (?, datetime('now'))",
        ("v3",),
    )
    for shard_tsv in sorted(shard_tsvs, key=str):
        _insert_shard(conn, shard_tsv)

    _create_indexes(conn)
    conn.commit()
    conn.close()
    validate_orf_index_sqlite(tmp_db_path)

    with sqlite3.connect(tmp_db_path) as recurrence_conn:
        rows = recurrence_conn.execute(
            """
            SELECT
                peptide_hash,
                peptide_seq,
                COUNT(DISTINCT genome_id) AS genome_count,
                COUNT(*) AS occurrence_count
            FROM orfs
            GROUP BY peptide_hash, peptide_seq
            ORDER BY genome_count DESC, occurrence_count DESC, peptide_hash ASC
            """
        ).fetchall()
    recurrence = pd.DataFrame(
        rows,
        columns=["peptide_hash", "peptide_seq", "genome_count", "occurrence_count"],
    )

    recurrence.to_csv(tmp_recurrence_tsv, sep="\t", index=False)
    os.replace(tmp_db_path, db_path)
    os.replace(tmp_recurrence_tsv, recurrence_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_index(
        [Path(str(path)) for path in snakemake.input.shard_tsvs],
        Path(snakemake.output.db),
        Path(snakemake.output.recurrence_tsv),
    )
