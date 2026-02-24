from pathlib import Path
import random
import json

import pandas as pd
import pytest

from workflow.scripts.check_conservation_frameaware import (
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
    assert "stop_policy=strict_no_stop" in notes
    assert "null_basis=core_frame0" in notes
    assert 0.0 <= float(df1.iloc[0]["p_survival"]) <= 1.0
    assert 0.0 <= float(df1.iloc[0]["p_identity"]) <= 1.0


def test_frameaware_stop_policy_allows_terminal_stop_when_configured(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    strict_out = tmp_path / "strict.tsv"
    terminal_out = tmp_path / "terminal.tsv"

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
        strict_out,
        shuffle_iterations=5,
        top_n=10,
        seed=42,
        shuffle_mode="within_aa_permutation",
        stop_policy="strict_no_stop",
    )
    run_conservation_frameaware(
        ranked_path,
        occurrences_path,
        contigs_fna,
        terminal_out,
        shuffle_iterations=5,
        top_n=10,
        seed=42,
        shuffle_mode="within_aa_permutation",
        stop_policy="allow_terminal_stop",
    )

    strict_df = pd.read_csv(strict_out, sep="\t")
    terminal_df = pd.read_csv(terminal_out, sep="\t")
    assert float(strict_df.iloc[0]["observed_survival"]) == 0.0
    assert float(terminal_df.iloc[0]["observed_survival"]) == 1.0


def test_translated_frame_synonymous_null_basis_preserves_translated_frame_peptide() -> None:
    dna = "AGCTGAAGTT"
    frame = 1
    original = _translate_frameaware(dna, frame)
    shuffled = _shuffled_core_dna_for_null(
        core_dna=dna,
        frame=frame,
        rng=random.Random(7),
        shuffle_mode="synonymous_replacement",
        null_basis="translated_frame_synonymous",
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
        stop_policy="strict_no_stop",
        null_basis="translated_frame_synonymous",
    )

    frameaware = pd.read_csv(out_path, sep="\t")
    assert "null_basis=translated_frame_synonymous" in str(frameaware.iloc[0]["notes"])


def test_translated_frame_null_basis_rejects_invalid_value() -> None:
    with pytest.raises(ValueError):
        _shuffled_core_dna_for_null(
            core_dna="ATGGCTGAA",
            frame=0,
            rng=random.Random(1),
            shuffle_mode="within_aa_permutation",
            null_basis="bad_basis",
        )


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
                    "M": {"ATG": 1.0},
                },
            },
            "g2": {
                "total_codons": 3,
                "aa": {
                    "A": {"GCA": 0.0, "GCC": 1.0, "GCG": 0.0, "GCT": 0.0},
                    "E": {"GAA": 1.0, "GAG": 0.0},
                    "M": {"ATG": 1.0},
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
        stop_policy="strict_no_stop",
        null_basis="core_frame0",
    )

    frameaware = pd.read_csv(out_path, sep="\t")
    notes = str(frameaware.iloc[0]["notes"])
    assert "weighted_synonymous_replacement" in notes
    assert "scope=per_genome" in notes
    assert "basis=cds" in notes
