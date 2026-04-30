from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from workflow.scripts.orfs.index_orfs import build_index
from workflow.scripts.dataset.generate_dataset import build_dataset


def _build_orf_index(orfs_tsv: Path) -> Path:
    orf_db = orfs_tsv.with_suffix(".sqlite")
    build_index([orfs_tsv], orf_db, orfs_tsv.with_suffix(".recurrence.tsv"))
    return orf_db


def test_dataset_candidate_ids_are_stable_and_fasta_matches(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa_1 = tmp_path / "dataset1.faa"
    out_tsv_1 = tmp_path / "dataset1.tsv"
    out_faa_2 = tmp_path / "dataset2.faa"
    out_tsv_2 = tmp_path / "dataset2.tsv"

    pd.DataFrame(
        [
            {"anchor_id": "anchor_a", "core_peptide": "MKT"},
            {"anchor_id": "anchor_b", "core_peptide": "GGG"},
        ]
    ).to_csv(lab_csv, index=False)

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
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
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 24,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AGGG",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)

    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATGAAAACCGGG" * 10), id="g1::c1", description="")], handle, "fasta")

    build_dataset(lab_csv, orf_db, contigs_fna, out_faa_1, out_tsv_1, 3, 0, 1000, 0, 1000)
    build_dataset(lab_csv, orf_db, contigs_fna, out_faa_2, out_tsv_2, 3, 0, 1000, 0, 1000)

    ds1 = pd.read_csv(out_tsv_1, sep="\t")
    ds2 = pd.read_csv(out_tsv_2, sep="\t")
    assert len(ds1) == 2
    assert ds1["candidate_id"].tolist() == ds2["candidate_id"].tolist()

    fasta_ids = [record.id for record in SeqIO.parse(str(out_faa_1), "fasta")]
    assert fasta_ids == ds1["candidate_id"].astype(str).tolist()


def test_dataset_rejects_orf_contig_not_present_in_fasta(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a1", "core_peptide": "MKT"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::missing",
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
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATGAAAACCGGG" * 2), id="g1::c1", description="")], handle, "fasta")

    with pytest.raises(ValueError):
        build_dataset(lab_csv, orf_db, contigs_fna, out_faa, out_tsv, 3, 0, 1000, 0, 1000)


def test_dataset_extension_ranges_allow_zero_or_in_configured_bounds(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a1", "core_peptide": "ABC"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o_zero",
                "peptide_hash": "h1",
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
                "peptide_seq": "ABC",
            },
            {
                "orf_id": "o_in",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 30,
                "aa_len": 7,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "XXABCYY",
            },
            {
                "orf_id": "o_bad_n",
                "peptide_hash": "h3",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 30,
                "nt_end_orf": 48,
                "aa_len": 6,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "XABCYY",
            },
            {
                "orf_id": "o_bad_c",
                "peptide_hash": "h4",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 48,
                "nt_end_orf": 66,
                "aa_len": 6,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "XXABCY",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)

    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 50), id="g1::c1", description="")], handle, "fasta")

    build_dataset(
        lab_csv,
        orf_db,
        contigs_fna,
        out_faa,
        out_tsv,
        3,
        2,
        2,
        2,
        2,
    )
    dataset = pd.read_csv(out_tsv, sep="\t")

    assert set(dataset["source_locus_id"]) == {"o_zero", "o_in"}
    assert {
        (int(row.nterm_extension_aa), int(row.cterm_extension_aa))
        for row in dataset.itertuples(index=False)
    } == {(0, 0), (2, 2)}


def test_dataset_does_not_collapse_isoleucine_and_leucine(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a1", "core_peptide": "MII"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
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
                "peptide_seq": "MLLK",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 20), id="g1::c1", description="")], handle, "fasta")

    build_dataset(lab_csv, orf_db, contigs_fna, out_faa, out_tsv, 3, 0, 1000, 0, 1000)
    dataset = pd.read_csv(out_tsv, sep="\t")
    assert dataset.empty


def test_dataset_aho_matcher_preserves_overlaps_and_duplicate_core_labels(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame(
        [
            {"anchor_id": "anchor_a", "core_peptide": "ABA"},
            {"anchor_id": "anchor_b", "core_peptide": "BA"},
            {"anchor_id": "anchor_c", "core_peptide": "ABA"},
        ]
    ).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 15,
                "aa_len": 5,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "ABABA",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 20), id="g1::c1", description="")], handle, "fasta")

    build_dataset(lab_csv, orf_db, contigs_fna, out_faa, out_tsv, 2, 0, 1000, 0, 1000)
    dataset = pd.read_csv(out_tsv, sep="\t")

    observed = {
        (str(row.anchor_id), int(row.nt_start_core), int(row.nt_end_core))
        for row in dataset.itertuples(index=False)
    }
    assert observed == {
        ("anchor_a", 0, 9),
        ("anchor_a", 6, 15),
        ("anchor_b", 3, 9),
        ("anchor_b", 9, 15),
        ("anchor_c", 0, 9),
        ("anchor_c", 6, 15),
    }


def test_dataset_windows_match_full_candidate_peptide_interval(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a1", "core_peptide": "ABC"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o_plus",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 30,
                "aa_len": 7,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "XXABCYY",
            },
            {
                "orf_id": "o_minus",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "-",
                "frame": 0,
                "nt_start_orf": 30,
                "nt_end_orf": 51,
                "aa_len": 7,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "XXABCYY",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 60), id="g1::c1", description="")], handle, "fasta")

    build_dataset(
        lab_csv,
        orf_db,
        contigs_fna,
        out_faa,
        out_tsv,
        3,
        2,
        2,
        2,
        2,
    )
    dataset = pd.read_csv(out_tsv, sep="\t")
    by_source = {str(row.source_locus_id): row for row in dataset.itertuples(index=False)}

    plus = by_source["o_plus"]
    assert int(plus.nt_start_window) == 9
    assert int(plus.nt_end_window) == 30

    minus = by_source["o_minus"]
    assert int(minus.nt_start_window) == 30
    assert int(minus.nt_end_window) == 51


def test_dataset_rejects_missing_lab_core_values(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame(
        [
            {"anchor_id": None, "core_peptide": "MKT"},
            {"anchor_id": "a2", "core_peptide": None},
        ]
    ).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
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
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 20), id="g1::c1", description="")], handle, "fasta")

    with pytest.raises(ValueError, match="missing anchor_id values"):
        build_dataset(lab_csv, orfs_tsv, contigs_fna, out_faa, out_tsv, 3, 0, 1000, 0, 1000)


def test_dataset_requires_anchor_id_column(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"core_peptide": "MKT"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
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
                "peptide_seq": "MKT",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 10), id="g1::c1", description="")], handle, "fasta")

    with pytest.raises(ValueError, match="anchor identifier column"):
        build_dataset(lab_csv, orfs_tsv, contigs_fna, out_faa, out_tsv, 3, 0, 1000, 0, 1000)


def test_dataset_rejects_invalid_core_peptide_characters(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a1", "core_peptide": "MK*"}]).to_csv(lab_csv, index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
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
                "peptide_seq": "MKT",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write([SeqRecord(Seq("ATG" * 10), id="g1::c1", description="")], handle, "fasta")

    orf_db = _build_orf_index(orfs_tsv)
    with pytest.raises(ValueError, match="unsupported characters"):
        build_dataset(lab_csv, orf_db, contigs_fna, out_faa, out_tsv, 3, 0, 1000, 0, 1000)


def test_dataset_is_orf_driven_per_genome_for_core_matching(tmp_path: Path) -> None:
    lab_csv = tmp_path / "lab_core.csv"
    orfs_tsv = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_faa = tmp_path / "dataset.faa"
    out_tsv = tmp_path / "dataset.tsv"

    pd.DataFrame([{"anchor_id": "a_core", "core_peptide": "MKT"}]).to_csv(
        lab_csv, index=False
    )
    pd.DataFrame(
        [
            {
                "orf_id": "g1_orf",
                "peptide_hash": "h1",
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
                "orf_id": "g2_orf",
                "peptide_hash": "h2",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 3,
                "nt_end_orf": 15,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AMKT",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    orf_db = _build_orf_index(orfs_tsv)
    with contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(
            [
                SeqRecord(Seq("ATGAAAACCGGG" * 4), id="g1::c1", description=""),
                SeqRecord(Seq("GCCATGAAAACC" * 4), id="g2::c1", description=""),
            ],
            handle,
            "fasta",
        )

    build_dataset(
        lab_csv,
        orf_db,
        contigs_fna,
        out_faa,
        out_tsv,
        3,
        0,
        1000,
        0,
        1000,
    )
    dataset = pd.read_csv(out_tsv, sep="\t")
    assert set(dataset["genome_id"]) == {"g1", "g2"}
    assert set(dataset["source_locus_id"]) == {"g1_orf", "g2_orf"}
    assert set(dataset["anchor_id"]) == {"a_core"}
