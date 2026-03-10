from pathlib import Path
import random
import json

import pandas as pd
import pytest

from workflow.contracts.codons import codon_maps_for_table
from workflow.scripts.conservation.check_conservation_frameaware import (
    _shuffled_core_dna_for_null,
    _translate_frameaware,
    run_conservation_frameaware,
)


def _write_fasta(path: Path, entries: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(f">{name}\n{seq}\n")


def _build_ranked(path: Path) -> None:
    pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0},
        ]
    ).to_csv(path, sep="\t", index=False)


def _build_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {"candidate_id": "c1", "peptide_seq": "MAE", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a1", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o1"},
            {"candidate_id": "c2", "peptide_seq": "MAE", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a1", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o2"},
            {"candidate_id": "c3", "peptide_seq": "MAE", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a2", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o3"},
            {"candidate_id": "c4", "peptide_seq": "MAE", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a2", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o4"},
        ]
    ).to_csv(path, sep="\t", index=False)


def _build_occurrences(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MAE",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o1",
            },
            {
                "candidate_id": "c1",
                "peptide_seq": "MAE",
                "peptide_hash": "h1",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o2",
            },
        ]
    ).to_csv(path, sep="\t", index=False)


def test_frameaware_conservation_deterministic(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out1 = tmp_path / "frameaware1.tsv"
    out2 = tmp_path / "frameaware2.tsv"

    _build_ranked(ranked_path)
    _build_occurrences(occurrences_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCCGAA")])

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out1,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
        shuffle_mode="within_aa_permutation",
    )
    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out2,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
        shuffle_mode="within_aa_permutation",
    )

    df1 = pd.read_csv(out1, sep="\t")
    df2 = pd.read_csv(out2, sep="\t")
    assert df1.equals(df2)
    assert int(df1.iloc[0]["null_N"]) == 20
    notes = str(df1.iloc[0]["notes"])
    assert "frameaware_translation_table11:within_aa_permutation" in notes
    assert "frame_offset_0based" in notes
    assert "stop_handling=trim_terminal_stop" in notes
    assert "null_basis=frame_agnostic_other_frames" in notes
    assert "other_frame_selection=cycle" in notes
    assert 0.0 <= float(df1.iloc[0]["p_survival"]) <= 1.0
    assert 0.0 <= float(df1.iloc[0]["p_identity"]) <= 1.0


def test_frameaware_terminal_stop_is_trimmed(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_path = tmp_path / "frameaware.tsv"

    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0}]
    ).to_csv(ranked_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MA",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o1",
            }
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    # ATG GCT TAA -> MA* in frame 0
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTTAA")])

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_path,
        shuffle_iterations=5,
        top_n=10,
        seed=42,
        shuffle_mode="within_aa_permutation",
    )

    df = pd.read_csv(out_path, sep="\t")
    assert float(df.iloc[0]["observed_survival"]) == 1.0


def test_translated_frame_synonymous_null_basis_preserves_translated_frame_peptide() -> None:
    dna = "AGCTGAAGTT"
    frame = 1
    original = _translate_frameaware(dna, frame)
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    shuffled = _shuffled_core_dna_for_null(
        core_dna=dna,
        frame=frame,
        rng=random.Random(7),
        iteration=0,
        shuffle_mode="synonymous_replacement",
        null_basis="translated_frame_synonymous",
        other_frame_selection="cycle",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    assert shuffled[:frame] == dna[:frame]
    assert _translate_frameaware(shuffled, frame) == original


def test_frameaware_null_basis_is_reflected_in_notes(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_path = tmp_path / "frameaware.tsv"

    _build_ranked(ranked_path)
    _build_occurrences(occurrences_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCCGAA")])

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_path,
        shuffle_iterations=10,
        top_n=10,
        seed=42,
        shuffle_mode="synonymous_replacement",
        null_basis="translated_frame_synonymous",
    )

    frameaware = pd.read_csv(out_path, sep="\t")
    assert "null_basis=translated_frame_synonymous" in str(frameaware.iloc[0]["notes"])


def test_translated_frame_null_basis_rejects_invalid_value() -> None:
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    with pytest.raises(ValueError):
        _shuffled_core_dna_for_null(
            core_dna="ATGGCTGAA",
            frame=0,
            rng=random.Random(1),
            iteration=0,
            shuffle_mode="within_aa_permutation",
            null_basis="bad_basis",
            other_frame_selection="cycle",
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )


def test_frame_agnostic_other_frames_cycle_alternates_target_frame() -> None:
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    dna = "AGCTGAAGTT"

    shuffled_0 = _shuffled_core_dna_for_null(
        core_dna=dna,
        frame=0,
        rng=random.Random(3),
        iteration=0,
        shuffle_mode="synonymous_replacement",
        null_basis="frame_agnostic_other_frames",
        other_frame_selection="cycle",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    shuffled_1 = _shuffled_core_dna_for_null(
        core_dna=dna,
        frame=0,
        rng=random.Random(3),
        iteration=1,
        shuffle_mode="synonymous_replacement",
        null_basis="frame_agnostic_other_frames",
        other_frame_selection="cycle",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    # cycle mode for frame=0 alternates g=1 then g=2 by iteration index.
    assert shuffled_0[:1] == dna[:1]
    assert shuffled_1[:2] == dna[:2]


def test_frameaware_weighted_mode_uses_codon_usage_profiles(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    codon_usage_json = tmp_path / "codon_usage.json"
    out_path = tmp_path / "frameaware_weighted.tsv"

    _build_ranked(ranked_path)
    _build_occurrences(occurrences_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCCGAA")])
    codon_usage_payload = {
        "schema_version": 1,
        "genetic_table": 11,
        "basis": "cds",
        "scope": "per_genome",
        "pseudocount": 1.0,
        "profiles": {
            "g1": {
                "total_codons": 3,
                "aa": {
                    "A": {"GCA": 0.0, "GCC": 0.0, "GCG": 0.0, "GCT": 1.0},
                    "E": {"GAA": 1.0, "GAG": 0.0},
                    "G": {"GGA": 0.0, "GGC": 1.0, "GGG": 0.0, "GGT": 0.0},
                    "L": {
                        "CTA": 0.0,
                        "CTC": 0.0,
                        "CTG": 1.0,
                        "CTT": 0.0,
                        "TTA": 0.0,
                        "TTG": 0.0,
                    },
                    "M": {"ATG": 1.0},
                    "P": {"CCA": 0.0, "CCC": 0.0, "CCG": 1.0, "CCT": 0.0},
                    "R": {
                        "AGA": 0.0,
                        "AGG": 0.0,
                        "CGA": 1.0,
                        "CGC": 0.0,
                        "CGG": 0.0,
                        "CGT": 0.0,
                    },
                    "W": {"TGG": 1.0},
                    "*": {"TAA": 0.0, "TAG": 0.0, "TGA": 1.0},
                },
            },
            "g2": {
                "total_codons": 3,
                "aa": {
                    "A": {"GCA": 0.0, "GCC": 1.0, "GCG": 0.0, "GCT": 0.0},
                    "E": {"GAA": 1.0, "GAG": 0.0},
                    "G": {"GGA": 0.0, "GGC": 1.0, "GGG": 0.0, "GGT": 0.0},
                    "L": {
                        "CTA": 0.0,
                        "CTC": 0.0,
                        "CTG": 1.0,
                        "CTT": 0.0,
                        "TTA": 0.0,
                        "TTG": 0.0,
                    },
                    "M": {"ATG": 1.0},
                    "P": {"CCA": 0.0, "CCC": 0.0, "CCG": 1.0, "CCT": 0.0},
                    "R": {
                        "AGA": 0.0,
                        "AGG": 0.0,
                        "CGA": 1.0,
                        "CGC": 0.0,
                        "CGG": 0.0,
                        "CGT": 0.0,
                    },
                    "W": {"TGG": 1.0},
                    "*": {"TAA": 0.0, "TAG": 0.0, "TGA": 1.0},
                },
            },
        },
    }
    codon_usage_json.write_text(json.dumps(codon_usage_payload, sort_keys=True), encoding="utf-8")

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_path,
        shuffle_iterations=10,
        top_n=10,
        seed=42,
        shuffle_mode="weighted_synonymous_replacement",
        codon_usage_json=codon_usage_json,
        codon_usage_scope="per_genome",
        null_basis="frame_agnostic_other_frames",
        other_frame_selection="cycle",
    )

    frameaware = pd.read_csv(out_path, sep="\t")
    notes = str(frameaware.iloc[0]["notes"])
    assert "weighted_synonymous_replacement" in notes
    assert "null_basis=frame_agnostic_other_frames" in notes
    assert "other_frame_selection=cycle" in notes
    assert "scope=per_genome" in notes
    assert "basis=cds" in notes


def test_frameaware_can_select_candidates_from_esm_scores(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    esm_scores_path = tmp_path / "esm_scores.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_path = tmp_path / "frameaware.tsv"

    pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 0.99},
            {"candidate_id": "c2", "candidate_rank": 2, "composite_score": 0.98},
        ]
    ).to_csv(ranked_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {"candidate_id": "c1", "esm_similarity_score": 0.1},
            {"candidate_id": "c2", "esm_similarity_score": 0.9},
        ]
    ).to_csv(esm_scores_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MAE",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "MAE",
                "peptide_hash": "h2",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "orf_type": "full",
                "has_start_codon": True,
                "start_codon_triplet": "ATG",
                "start_codon_nt_pos": 0,
                "orf_id": "o2",
            },
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCTGAA")])

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_path,
        shuffle_iterations=5,
        top_n=1,
        seed=42,
        candidate_source="esm_scores",
        esm_scores_tsv=esm_scores_path,
    )

    out = pd.read_csv(out_path, sep="\t")
    assert out["candidate_id"].tolist() == ["c2"]
    assert "candidate_source=esm_scores" in str(out.iloc[0]["notes"])
    assert "selection_scope=global" in str(out.iloc[0]["notes"])


def test_frameaware_can_select_top_n_per_genome(tmp_path: Path) -> None:
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_path = tmp_path / "frameaware.tsv"

    _build_dataset(dataset_path)
    pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 0.95},
            {"candidate_id": "c3", "candidate_rank": 2, "composite_score": 0.94},
            {"candidate_id": "c2", "candidate_rank": 3, "composite_score": 0.93},
            {"candidate_id": "c4", "candidate_rank": 4, "composite_score": 0.92},
        ]
    ).to_csv(ranked_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {"candidate_id": "c1", "peptide_seq": "MAE", "peptide_hash": "h1", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o1"},
            {"candidate_id": "c2", "peptide_seq": "MAE", "peptide_hash": "h2", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o2"},
            {"candidate_id": "c3", "peptide_seq": "MAE", "peptide_hash": "h3", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o3"},
            {"candidate_id": "c4", "peptide_seq": "MAE", "peptide_hash": "h4", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o4"},
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCTGAA")])

    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_path,
        shuffle_iterations=5,
        top_n=1,
        seed=42,
        dataset_tsv=dataset_path,
        selection_scope="per_genome",
    )

    out = pd.read_csv(out_path, sep="\t")
    assert out["candidate_id"].tolist() == ["c1", "c3"]
