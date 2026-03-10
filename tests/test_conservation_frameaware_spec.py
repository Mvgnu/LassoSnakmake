from pathlib import Path
import random

import pandas as pd
import pytest

from workflow.contracts.ids import peptide_hash
from workflow.scripts.conservation.check_conservation_frameaware import (
    _shuffled_orf_dna_for_null,
    _translate_frameaware,
    run_conservation_frameaware,
)
from workflow.contracts.codons import codon_maps_for_table


def _write_fasta(path: Path, entries: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(f">{name}\n{seq}\n")


def _orf_row(
    orf_id: str,
    genome_id: str,
    contig_id: str,
    start: int,
    end: int,
    peptide_seq: str,
) -> dict[str, object]:
    return {
        "orf_id": orf_id,
        "peptide_hash": peptide_hash(peptide_seq),
        "genome_id": genome_id,
        "contig_id": contig_id,
        "strand": "+",
        "frame": 0,
        "nt_start_orf": start,
        "nt_end_orf": end,
        "aa_len": len(peptide_seq),
        "start_codon_triplet": "ATG",
        "has_start_codon": True,
        "stop_codon_present": True,
        "source": "six_frame",
        "peptide_seq": peptide_seq,
    }


def _write_orfs(path: Path) -> None:
    pd.DataFrame(
        [
            _orf_row("o1", "g1", "g1::c1", 0, 9, "MAE"),
            _orf_row("o2", "g1", "g1::c1", 9, 18, "MKT"),
            _orf_row("o3", "g2", "g2::c1", 0, 9, "MAE"),
        ]
    ).sort_values(
        ["contig_id", "strand", "frame", "nt_start_orf", "orf_id"],
        kind="mergesort",
    ).to_csv(path, sep="\t", index=False)


def _write_retrieved_orfs(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "peptide_seq": "MAE",
                "orf_retrieval_rank_within_genome": 1,
                "retrieval_score": 0.95,
            },
            {
                "orf_id": "o2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 18,
                "peptide_seq": "MKT",
                "orf_retrieval_rank_within_genome": 2,
                "retrieval_score": 0.65,
            },
            {
                "orf_id": "o3",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "peptide_seq": "MAE",
                "orf_retrieval_rank_within_genome": 1,
                "retrieval_score": 0.92,
            },
        ]
    ).sort_values(
        ["genome_id", "orf_retrieval_rank_within_genome", "orf_id"],
        kind="mergesort",
    ).to_csv(path, sep="\t", index=False)


def _write_esm_orf_scores(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "peptide_seq": "MAE",
                "esm_similarity_score": 0.65,
                "esm_best_match_id": "ref1",
                "esm_top_n_mean_similarity": 0.75,
            },
            {
                "orf_id": "o2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 18,
                "peptide_seq": "MKT",
                "esm_similarity_score": 0.95,
                "esm_best_match_id": "ref2",
                "esm_top_n_mean_similarity": 0.60,
            },
            {
                "orf_id": "o3",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "peptide_seq": "MAE",
                "esm_similarity_score": 0.80,
                "esm_best_match_id": "ref1",
                "esm_top_n_mean_similarity": 0.90,
            },
        ]
    ).sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    ).to_csv(path, sep="\t", index=False)


def test_frameaware_conservation_is_deterministic_for_retrieved_orfs(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out1 = tmp_path / "frame1.tsv"
    out2 = tmp_path / "frame2.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAG")])

    run_conservation_frameaware(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orfs_tsv=orfs_path,
        contigs_fna=contigs_fna,
        out_tsv=out1,
        shuffle_iterations=20,
        top_n=1,
        seed=42,
        selection_source="ranking",
    )
    run_conservation_frameaware(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orfs_tsv=orfs_path,
        contigs_fna=contigs_fna,
        out_tsv=out2,
        shuffle_iterations=20,
        top_n=1,
        seed=42,
        selection_source="ranking",
    )

    df1 = pd.read_csv(out1, sep="\t")
    df2 = pd.read_csv(out2, sep="\t")
    assert df1.equals(df2)
    assert df1["orf_id"].tolist() == ["o1"]
    assert "selected_frame=orf_local_0" in str(df1.iloc[0]["notes"])
    assert "null_basis=frame_agnostic_other_frames" in str(df1.iloc[0]["notes"])


def test_translated_frame_synonymous_preserves_local_frame_translation() -> None:
    dna = "ATGGCTGAA"
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    shuffled = _shuffled_orf_dna_for_null(
        orf_dna=dna,
        rng=random.Random(7),
        iteration=0,
        shuffle_mode="synonymous_replacement",
        null_basis="translated_frame_synonymous",
        other_frame_selection="cycle",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    assert _translate_frameaware(shuffled, 0) == _translate_frameaware(dna, 0)


def test_frameaware_can_select_from_esm_orf_scores(tmp_path: Path) -> None:
    esm_path = tmp_path / "esm.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "frame.tsv"

    _write_esm_orf_scores(esm_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAG")])

    run_conservation_frameaware(
        ranked_tsv=None,
        esm_orf_scores_tsv=esm_path,
        orfs_tsv=orfs_path,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        shuffle_iterations=10,
        top_n=1,
        seed=42,
        selection_source="esm_orf_scores",
        esm_score_mode="top_n_mean",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert out["orf_id"].tolist() == ["o3"]
    assert "selection_source=esm_orf_scores" in str(out.iloc[0]["notes"])


def test_frameaware_selects_top_n_per_genome(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "frame.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAG")])

    run_conservation_frameaware(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orfs_tsv=orfs_path,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        shuffle_iterations=10,
        top_n=1,
        seed=42,
        selection_source="ranking",
        selection_scope="per_genome",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert out["orf_id"].tolist() == ["o1", "o3"]


def test_translate_frameaware_rejects_invalid_frame_offset() -> None:
    with pytest.raises(ValueError, match="frame_offset must be 0/1/2"):
        _translate_frameaware("ATGGCTGAA", 3)
