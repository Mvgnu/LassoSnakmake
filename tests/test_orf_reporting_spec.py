from pathlib import Path

import pandas as pd

from workflow.scripts.orfs.index_orfs import build_index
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


def test_summarize_orfs_from_orfs_tsv(tmp_path: Path) -> None:
    orfs_tsv = tmp_path / "orfs.tsv"
    out_tsv = tmp_path / "orf_summary.tsv"
    _orfs_fixture().to_csv(orfs_tsv, sep="\t", index=False)

    summarize_orfs(orfs_tsv, out_tsv)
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
    orfs_tsv = tmp_path / "orfs.tsv"
    db_path = tmp_path / "orf_index.sqlite"
    recurrence_tsv = tmp_path / "peptide_recurrence.tsv"
    interesting_tsv = tmp_path / "interesting_orfs.tsv"
    _orfs_fixture().to_csv(orfs_tsv, sep="\t", index=False)

    build_index(orfs_tsv, db_path, recurrence_tsv)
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
