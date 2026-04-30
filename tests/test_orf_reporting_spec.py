from pathlib import Path
import sqlite3

import pandas as pd
import pytest

from workflow.scripts.orfs.index_orfs import build_index
from workflow.scripts.orfs.blast_recurrence_peptides import (
    blast_recurrence_peptides,
    select_blast_representatives,
)
from workflow.scripts.orfs.report_orfs import write_recurrence_report
from workflow.scripts.orfs.summarize_orfs import summarize_orfs


def _orfs_fixture() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h_shared",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKTG",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h_shared",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "-",
                "frame": 1,
                "nt_start_orf": 30,
                "nt_end_orf": 42,
                "aa_len": 4,
                "start_codon_triplet": "GTG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKTG",
            },
            {
                "orf_id": "o3",
                "peptide_hash": "h_unique",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 60,
                "nt_end_orf": 75,
                "aa_len": 5,
                "start_codon_triplet": "TTG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "ABCDE",
            },
        ]
    ).sort_values(["contig_id", "strand", "frame", "nt_start_orf", "orf_id"], kind="mergesort")


def _write_shards(tmp_path: Path) -> list[Path]:
    shards: list[Path] = []
    fixture = _orfs_fixture()
    for genome_id, subset in fixture.groupby("genome_id", sort=True):
        shard_path = tmp_path / f"{genome_id}.tsv"
        subset.to_csv(shard_path, sep="\t", index=False)
        shards.append(shard_path)
    return shards


def test_summarize_orfs_from_orf_shards(tmp_path: Path) -> None:
    out_tsv = tmp_path / "orf_summary.tsv"
    shard_tsvs = _write_shards(tmp_path)

    summarize_orfs(shard_tsvs, out_tsv)
    summary = pd.read_csv(out_tsv, sep="\t")

    assert summary["genome_id"].tolist() == ["g1", "g2"]
    row_g1 = summary[summary["genome_id"] == "g1"].iloc[0]
    row_g2 = summary[summary["genome_id"] == "g2"].iloc[0]
    assert int(row_g1["total_orfs"]) == 1
    assert int(row_g2["total_orfs"]) == 2
    assert int(row_g1["ATG_starts"]) == 1
    assert int(row_g2["GTG_starts"]) == 1
    assert int(row_g2["TTG_starts"]) == 1


def test_report_orfs_from_index_sqlite(tmp_path: Path) -> None:
    db_path = tmp_path / "orf_index.sqlite"
    recurrence_tsv = tmp_path / "peptide_recurrence.tsv"
    interesting_tsv = tmp_path / "interesting_orfs.tsv"
    shard_tsvs = _write_shards(tmp_path)

    build_index(shard_tsvs, db_path, recurrence_tsv)
    write_recurrence_report(
        db_path=db_path,
        out_tsv=interesting_tsv,
        min_genomes=2,
        min_aa_len=4,
    )
    interesting = pd.read_csv(interesting_tsv, sep="\t")
    assert len(interesting) == 1
    row = interesting.iloc[0]
    assert str(row["peptide_hash"]) == "h_shared"
    assert int(row["genome_count"]) == 2
    assert int(row["occurrence_count"]) == 2


def test_report_orfs_requires_completed_index_boundary(tmp_path: Path) -> None:
    db_path = tmp_path / "orf_index.sqlite"
    with sqlite3.connect(db_path) as conn:
        conn.execute("CREATE TABLE metadata (schema_version TEXT NOT NULL, created_utc TEXT NOT NULL)")
        conn.execute(
            """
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
            )
            """
        )
        conn.commit()

    with pytest.raises(ValueError, match="metadata table is empty"):
        write_recurrence_report(
            db_path=db_path,
            out_tsv=tmp_path / "interesting.tsv",
            min_genomes=2,
            min_aa_len=4,
        )


def test_select_blast_representatives_prefers_longest_containing_peptide() -> None:
    recurrence = pd.DataFrame(
        [
            {
                "peptide_hash": "h_long",
                "peptide_seq": "MABCDEFGHIJ",
                "aa_len": 11,
                "genome_count": 5,
                "occurrence_count": 30,
                "recurrence_score": 150,
            },
            {
                "peptide_hash": "h_short",
                "peptide_seq": "BCDEFGHI",
                "aa_len": 8,
                "genome_count": 4,
                "occurrence_count": 25,
                "recurrence_score": 100,
            },
            {
                "peptide_hash": "h_other",
                "peptide_seq": "TTTTTTTT",
                "aa_len": 8,
                "genome_count": 3,
                "occurrence_count": 22,
                "recurrence_score": 66,
            },
        ]
    )

    queries = select_blast_representatives(
        recurrence, min_occurrence_count=20, containment_identity_fraction=0.8
    )

    selected = queries[queries["blast_query_selected"]]
    assert selected["peptide_hash"].tolist() == ["h_long", "h_other"]
    short_row = queries.loc[queries["peptide_hash"] == "h_short"].iloc[0]
    assert bool(short_row["blast_query_selected"]) is False
    assert str(short_row["blast_representative_peptide_hash"]) == "h_long"


def test_blast_recurrence_peptides_writes_query_and_hit_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recurrence_tsv = tmp_path / "interesting_orfs.tsv"
    queries_tsv = tmp_path / "peptide_recurrence_blast_queries.tsv"
    hits_tsv = tmp_path / "peptide_recurrence_blast_hits.tsv"
    pd.DataFrame(
        [
            {
                "peptide_hash": "h_long",
                "peptide_seq": "MABCDEFGHIJ",
                "aa_len": 11,
                "genome_count": 5,
                "occurrence_count": 30,
                "recurrence_score": 150,
            },
            {
                "peptide_hash": "h_short",
                "peptide_seq": "BCDEFGHI",
                "aa_len": 8,
                "genome_count": 4,
                "occurrence_count": 25,
                "recurrence_score": 100,
            },
        ]
    ).to_csv(recurrence_tsv, sep="\t", index=False)

    monkeypatch.setattr(
        "workflow.scripts.orfs.blast_recurrence_peptides._submit_blast_batch",
        lambda **_: ("RID123", 0),
    )
    monkeypatch.setattr(
        "workflow.scripts.orfs.blast_recurrence_peptides._poll_search_ready",
        lambda *args, **kwargs: ("READY", True),
    )
    monkeypatch.setattr(
        "workflow.scripts.orfs.blast_recurrence_peptides._fetch_blast_xml",
        lambda *args, **kwargs: "<xml/>",
    )
    monkeypatch.setattr(
        "workflow.scripts.orfs.blast_recurrence_peptides._parse_blast_xml",
        lambda *args, **kwargs: [
            {
                "query_peptide_hash": "h_long",
                "query_peptide_seq": "MABCDEFGHIJ",
                "query_aa_len": 11,
                "hit_rank": 1,
                "subject_id": "ref|WP_000001.1|",
                "subject_accession": "WP_000001",
                "subject_description": "protein one",
                "evalue": 1e-12,
                "bitscore": 42.0,
                "identities": 10,
                "positives": 11,
                "gaps": 0,
                "align_len": 11,
                "query_start": 1,
                "query_end": 11,
                "subject_start": 4,
                "subject_end": 14,
            }
        ],
    )
    monkeypatch.setattr(
        "workflow.scripts.orfs.blast_recurrence_peptides.time.sleep",
        lambda *_args, **_kwargs: None,
    )

    blast_recurrence_peptides(
        recurrence_tsv=recurrence_tsv,
        queries_tsv=queries_tsv,
        hits_tsv=hits_tsv,
        min_occurrence_count=20,
        containment_identity_fraction=0.8,
        batch_size=5,
        top_hits=5,
        email="lab@example.org",
        tool="LabRotation2026",
    )

    queries = pd.read_csv(queries_tsv, sep="\t")
    hits = pd.read_csv(hits_tsv, sep="\t")

    assert queries["blast_query_selected"].tolist() == [True, False]
    assert queries["blast_representative_peptide_hash"].tolist() == ["h_long", "h_long"]
    assert len(hits) == 1
    row = hits.iloc[0]
    assert str(row["query_peptide_hash"]) == "h_long"
    assert str(row["subject_accession"]) == "WP_000001"
    assert int(row["hit_rank"]) == 1
