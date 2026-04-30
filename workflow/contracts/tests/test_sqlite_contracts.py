
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite
from workflow.scripts.orfs.index_orfs import build_index


def test_validate_orf_index_sqlite_passes_on_built_index(tmp_path: Path) -> None:
    shard_tsv = tmp_path / "g1.tsv"
    db_path = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
            }
        ]
    ).to_csv(shard_tsv, sep="\t", index=False)

    build_index([shard_tsv], db_path, recurrence_tsv)
    validate_orf_index_sqlite(db_path)


def test_build_index_writes_peptide_lookup_index(tmp_path: Path) -> None:
    shard_tsv = tmp_path / "g1.tsv"
    db_path = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
            }
        ]
    ).to_csv(shard_tsv, sep="\t", index=False)

    build_index([shard_tsv], db_path, recurrence_tsv)

    with sqlite3.connect(db_path) as conn:
        indexes = {
            str(row[1]) for row in conn.execute("PRAGMA index_list(orfs)").fetchall()
        }
    assert "idx_orfs_peptide_lookup" in indexes


def test_build_index_uses_non_wal_final_database(tmp_path: Path) -> None:
    shard_tsv = tmp_path / "g1.tsv"
    db_path = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
            }
        ]
    ).to_csv(shard_tsv, sep="\t", index=False)

    build_index([shard_tsv], db_path, recurrence_tsv)

    with sqlite3.connect(db_path) as conn:
        journal_mode = str(conn.execute("PRAGMA journal_mode").fetchone()[0]).lower()
    assert journal_mode == "delete"


def test_validate_orf_index_sqlite_rejects_missing_tables(tmp_path: Path) -> None:
    db_path = tmp_path / "broken.sqlite"
    with sqlite3.connect(db_path) as conn:
        conn.execute("CREATE TABLE x (id INTEGER)")
        conn.commit()

    with pytest.raises(ValueError):
        validate_orf_index_sqlite(db_path)


def test_build_index_rejects_invalid_orf_rows(tmp_path: Path) -> None:
    shard_tsv = tmp_path / "g1.tsv"
    db_path = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"

    # Missing required ORF contract columns.
    pd.DataFrame([{"orf_id": "o1", "genome_id": "g1"}]).to_csv(shard_tsv, sep="\t", index=False)

    with pytest.raises(ValueError):
        build_index([shard_tsv], db_path, recurrence_tsv)


def test_build_index_replaces_empty_stale_db_atomically(tmp_path: Path) -> None:
    shard_tsv = tmp_path / "g1.tsv"
    db_path = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
            }
        ]
    ).to_csv(shard_tsv, sep="\t", index=False)

    with sqlite3.connect(db_path) as conn:
        conn.execute("CREATE TABLE metadata (schema_version TEXT NOT NULL, created_utc TEXT NOT NULL)")
        conn.execute("CREATE TABLE orfs (orf_id TEXT PRIMARY KEY)")
        conn.commit()

    build_index([shard_tsv], db_path, recurrence_tsv)
    validate_orf_index_sqlite(db_path)
