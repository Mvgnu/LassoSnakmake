
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from workflow.scripts.mapping.map_peptides_to_orfs import map_peptides


def _write_fasta(path: Path, entries: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(f">{name}\n{seq}\n")


def _init_orf_db(path: Path) -> None:
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE metadata (
            schema_version TEXT NOT NULL,
            created_utc TEXT NOT NULL
        );
        CREATE TABLE orfs (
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
    conn.execute(
        "INSERT INTO metadata(schema_version, created_utc) VALUES (?, datetime('now'))",
        ("v2",),
    )
    conn.execute(
        """
        INSERT INTO orfs (
            orf_id, peptide_hash, peptide_seq, genome_id, contig_id, strand, frame,
            nt_start_orf, nt_end_orf, aa_len, start_codon_triplet, has_start_codon,
            stop_codon_present, source
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        ("o1", "h1", "MKT", "g1", "g1::c1", "+", 0, 0, 9, 3, "ATG", 1, 1, "six_frame"),
    )
    conn.commit()
    conn.close()


def test_peptide_mapping_query_mode_emits_query_id(tmp_path: Path) -> None:
    query_tsv = tmp_path / "queries.tsv"
    db_path = tmp_path / "orfs.sqlite"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "occurrences.tsv"
    out_fna = tmp_path / "windows.fna"

    pd.DataFrame([{"query_id": "q1", "peptide_seq": "MKT"}]).to_csv(query_tsv, sep="\t", index=False)
    _init_orf_db(db_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATG" * 10)])

    map_peptides(query_tsv, db_path, contigs_fna, out_tsv, out_fna, source="query")

    out = pd.read_csv(out_tsv, sep="\t")
    assert "query_id" in out.columns
    assert set(out["query_id"].astype(str)) == {"q1"}
    assert set(out["candidate_id"].astype(str)) == {"q1"}


def test_peptide_mapping_query_mode_requires_query_id(tmp_path: Path) -> None:
    query_tsv = tmp_path / "queries.tsv"
    db_path = tmp_path / "orfs.sqlite"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "occurrences.tsv"
    out_fna = tmp_path / "windows.fna"

    pd.DataFrame([{"peptide_seq": "MKT"}]).to_csv(query_tsv, sep="\t", index=False)
    _init_orf_db(db_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATG" * 10)])

    with pytest.raises(ValueError):
        map_peptides(query_tsv, db_path, contigs_fna, out_tsv, out_fna, source="query")


def test_peptide_mapping_query_mode_rejects_empty_peptide_seq(tmp_path: Path) -> None:
    query_tsv = tmp_path / "queries.tsv"
    db_path = tmp_path / "orfs.sqlite"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "occurrences.tsv"
    out_fna = tmp_path / "windows.fna"

    pd.DataFrame([{"query_id": "q1", "peptide_seq": ""}]).to_csv(
        query_tsv, sep="\t", index=False
    )
    _init_orf_db(db_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATG" * 10)])

    with pytest.raises(ValueError, match="peptide_seq must be non-empty"):
        map_peptides(query_tsv, db_path, contigs_fna, out_tsv, out_fna, source="query")


def test_peptide_mapping_rejects_unsupported_source(tmp_path: Path) -> None:
    query_tsv = tmp_path / "queries.tsv"
    db_path = tmp_path / "orfs.sqlite"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "occurrences.tsv"
    out_fna = tmp_path / "windows.fna"

    pd.DataFrame([{"query_id": "q1", "peptide_seq": "MKT"}]).to_csv(
        query_tsv, sep="\t", index=False
    )
    _init_orf_db(db_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATG" * 10)])

    with pytest.raises(ValueError, match="Unsupported peptide_mapping source"):
        map_peptides(
            query_tsv,
            db_path,
            contigs_fna,
            out_tsv,
            out_fna,
            source="auto",
        )
