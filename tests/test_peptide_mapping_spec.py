
import sqlite3
from pathlib import Path

import pandas as pd

from workflow.scripts.map_peptides_to_orfs import map_peptides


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
    rows = [
        ("o_full", "h1", "MKT", "g1", "g1::c1", "+", 0, 0, 9, 3, "ATG", 1, 1, "six_frame"),
        ("o_leader", "h2", "MKT", "g1", "g1::c1", "+", 0, 9, 18, 3, None, 0, 1, "six_frame"),
        ("o_tail", "h3", "MKT", "g1", "g1::c1", "+", 0, 18, 27, 3, "ATG", 1, 0, "six_frame"),
        ("o_internal", "h4", "AMKTA", "g1", "g1::c1", "+", 0, 27, 42, 5, "ATG", 1, 1, "six_frame"),
    ]
    conn.executemany(
        """
        INSERT INTO orfs (
            orf_id, peptide_hash, peptide_seq, genome_id, contig_id, strand, frame,
            nt_start_orf, nt_end_orf, aa_len, start_codon_triplet, has_start_codon,
            stop_codon_present, source
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        rows,
    )
    conn.commit()
    conn.close()


def test_peptide_mapping_orf_type_classification(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    db_path = tmp_path / "orfs.sqlite"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "occurrences.tsv"
    out_fna = tmp_path / "windows.fna"

    dataset = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 20,
                "source_locus_id": "o_full",
            }
        ]
    )
    dataset.to_csv(dataset_tsv, sep="\t", index=False)

    _init_orf_db(db_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATG" * 20)])

    map_peptides(dataset_tsv, db_path, contigs_fna, out_tsv, out_fna)

    occurrences = pd.read_csv(out_tsv, sep="\t")
    assert set(occurrences["orf_type"]) == {"full", "fragment_leader", "fragment_tail", "internal_peptide"}
