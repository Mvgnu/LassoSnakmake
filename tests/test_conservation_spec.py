import json
from pathlib import Path

import pandas as pd
import pytest
from Bio.Seq import Seq
from workflow.contracts.codons import codon_maps_for_table
from workflow.scripts.conservation.check_conservation import (
    _synonymous_shuffle_mode,
    run_conservation,
)


def _write_fasta(path: Path, entries: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(f">{name}\n{seq}\n")


def _write_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {"candidate_id": "c1", "peptide_seq": "MAE", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a1", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o1"},
            {"candidate_id": "c2", "peptide_seq": "MAE", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a1", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o2"},
            {"candidate_id": "c3", "peptide_seq": "MAE", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a2", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o3"},
            {"candidate_id": "c4", "peptide_seq": "MAE", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nterm_extension_aa": 0, "cterm_extension_aa": 0, "anchor_id": "a2", "nt_start_window": 0, "nt_end_window": 9, "source_locus_id": "o4"},
        ]
    ).to_csv(path, sep="\t", index=False)


def test_synonymous_shuffle_preserves_translation() -> None:
    dna = "ATGGCTGAA"  # M A E
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    shuffled = _synonymous_shuffle_mode(
        dna=dna,
        rng=__import__("random").Random(7),
        mode="within_aa_permutation",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    assert len(shuffled) == len(dna)
    assert str(Seq(dna).translate(table=11)) == str(Seq(shuffled).translate(table=11))


def test_within_aa_permutation_preserves_start_and_codon_multiset() -> None:
    rng = __import__("random").Random(3)
    dna = "GTGCTGCTTTTAAG"  # GTG + CTG/CTT/TAA + trailing G remainder
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    shuffled = _synonymous_shuffle_mode(
        dna,
        rng,
        mode="within_aa_permutation",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )

    assert shuffled[:3] == "GTG"
    assert len(shuffled) == len(dna)
    original_codons = [dna[i : i + 3] for i in range(3, 12, 3)]
    shuffled_codons = [shuffled[i : i + 3] for i in range(3, 12, 3)]
    assert sorted(original_codons) == sorted(shuffled_codons)
    assert shuffled[12:] == "AG"


def test_within_aa_permutation_rejects_unknown_codon_outside_start() -> None:
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    with pytest.raises(ValueError, match="not present in provided codon map"):
        _synonymous_shuffle_mode(
            dna="ATGNNNGAA",
            rng=__import__("random").Random(1),
            mode="within_aa_permutation",
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )


def test_weighted_synonymous_replacement_rejects_missing_aa_probabilities() -> None:
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    with pytest.raises(KeyError):
        _synonymous_shuffle_mode(
            dna="ATGGCTGAA",
            rng=__import__("random").Random(1),
            mode="weighted_synonymous_replacement",
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
            codon_probabilities={
                "M": {"ATG": 1.0},
                "E": {"GAA": 1.0, "GAG": 0.0},
                # Missing 'A' probabilities intentionally.
            },
        )


def test_synonymous_shuffle_rejects_subcodon_inputs() -> None:
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    with pytest.raises(ValueError, match="at least one full codon"):
        _synonymous_shuffle_mode(
            dna="AT",
            rng=__import__("random").Random(1),
            mode="within_aa_permutation",
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )


def test_conservation_deterministic_with_seed(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out1 = tmp_path / "cons1.tsv"
    out2 = tmp_path / "cons2.tsv"

    ranked = pd.DataFrame(
        [
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0},
        ]
    )
    ranked.to_csv(ranked_path, sep="\t", index=False)

    occurrences = pd.DataFrame(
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
    )
    occurrences.to_csv(occurrences_path, sep="\t", index=False)

    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCCGAA")])

    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out1,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
    )
    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out2,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
    )

    df1 = pd.read_csv(out1, sep="\t")
    df2 = pd.read_csv(out2, sep="\t")

    assert df1.equals(df2)
    assert int(df1.iloc[0]["null_N"]) == 20
    assert (
        df1.iloc[0]["notes"]
        == "synonymous_codon_shuffle_table11:within_aa_permutation:candidate_source=ranking:selection_scope=global"
    )


def test_conservation_rejects_unknown_contig_id(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0}]
    ).to_csv(ranked_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MAE",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "missing::contig",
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
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA")])

    import pytest

    with pytest.raises(KeyError):
        run_conservation(
            ranked_path,
            occurrences_path,
            contigs_fna,
            out_tsv,
            shuffle_iterations=5,
            top_n=5,
            seed=42,
        )


def test_conservation_rejects_unknown_shuffle_mode(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0}]
    ).to_csv(ranked_path, sep="\t", index=False)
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
            }
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA")])

    import pytest

    with pytest.raises(ValueError):
        run_conservation(
            ranked_path,
            occurrences_path,
            contigs_fna,
            out_tsv,
            shuffle_iterations=5,
            top_n=5,
            seed=42,
            shuffle_mode="bad_mode",
        )


def test_weighted_conservation_uses_per_genome_profiles(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    codon_usage_json = tmp_path / "codon_usage.json"
    out1 = tmp_path / "weighted1.tsv"
    out2 = tmp_path / "weighted2.tsv"

    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0}]
    ).to_csv(ranked_path, sep="\t", index=False)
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
    ).to_csv(occurrences_path, sep="\t", index=False)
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
    codon_usage_json.write_text(
        json.dumps(codon_usage_payload, sort_keys=True), encoding="utf-8"
    )

    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out1,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
        shuffle_mode="weighted_synonymous_replacement",
        codon_usage_json=codon_usage_json,
        codon_usage_scope="per_genome",
    )
    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out2,
        shuffle_iterations=20,
        top_n=10,
        seed=42,
        shuffle_mode="weighted_synonymous_replacement",
        codon_usage_json=codon_usage_json,
        codon_usage_scope="per_genome",
    )

    df1 = pd.read_csv(out1, sep="\t")
    df2 = pd.read_csv(out2, sep="\t")
    assert df1.equals(df2)
    assert "scope=per_genome" in str(df1.iloc[0]["notes"])
    assert "basis=cds" in str(df1.iloc[0]["notes"])


def test_weighted_conservation_requires_codon_usage_artifact(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "weighted.tsv"

    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0}]
    ).to_csv(ranked_path, sep="\t", index=False)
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
            }
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA")])

    import pytest

    with pytest.raises(ValueError):
        run_conservation(
            ranked_path,
            occurrences_path,
            contigs_fna,
            out_tsv,
            shuffle_iterations=5,
            top_n=5,
            seed=42,
            shuffle_mode="weighted_synonymous_replacement",
            codon_usage_json=None,
            codon_usage_scope="per_genome",
        )


def test_conservation_can_select_candidates_from_esm_scores(tmp_path: Path) -> None:
    ranked_path = tmp_path / "ranked.tsv"
    esm_scores_path = tmp_path / "esm_scores.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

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

    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_tsv,
        shuffle_iterations=5,
        top_n=1,
        seed=42,
        candidate_source="esm_scores",
        esm_scores_tsv=esm_scores_path,
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert out["candidate_id"].tolist() == ["c2"]
    assert "candidate_source=esm_scores" in str(out.iloc[0]["notes"])
    assert "selection_scope=global" in str(out.iloc[0]["notes"])


def test_conservation_can_select_top_n_per_genome_from_ranking(tmp_path: Path) -> None:
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    _write_dataset(dataset_path)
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

    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_tsv,
        shuffle_iterations=5,
        top_n=1,
        seed=42,
        dataset_tsv=dataset_path,
        selection_scope="per_genome",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert out["candidate_id"].tolist() == ["c1", "c3"]
    assert all("selection_scope=per_genome" in str(note) for note in out["notes"].tolist())


def test_conservation_can_select_top_n_per_genome_from_esm_scores(tmp_path: Path) -> None:
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    esm_scores_path = tmp_path / "esm_scores.tsv"
    occurrences_path = tmp_path / "occurrences.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    _write_dataset(dataset_path)
    pd.DataFrame(
        [{"candidate_id": "c1", "candidate_rank": 1, "composite_score": 0.99}]
    ).to_csv(ranked_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {"candidate_id": "c1", "esm_similarity_score": 0.8},
            {"candidate_id": "c2", "esm_similarity_score": 0.7},
            {"candidate_id": "c3", "esm_similarity_score": 0.9},
            {"candidate_id": "c4", "esm_similarity_score": 0.1},
        ]
    ).to_csv(esm_scores_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {"candidate_id": "c1", "peptide_seq": "MAE", "peptide_hash": "h1", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o1"},
            {"candidate_id": "c2", "peptide_seq": "MAE", "peptide_hash": "h2", "genome_id": "g1", "contig_id": "g1::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o2"},
            {"candidate_id": "c3", "peptide_seq": "MAE", "peptide_hash": "h3", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o3"},
            {"candidate_id": "c4", "peptide_seq": "MAE", "peptide_hash": "h4", "genome_id": "g2", "contig_id": "g2::c1", "strand": "+", "frame": 0, "nt_start_core": 0, "nt_end_core": 9, "nt_start_orf": 0, "nt_end_orf": 9, "orf_type": "full", "has_start_codon": True, "start_codon_triplet": "ATG", "start_codon_nt_pos": 0, "orf_id": "o4"},
        ]
    ).to_csv(occurrences_path, sep="\t", index=False)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAA"), ("g2::c1", "ATGGCTGAA")])

    run_conservation(
        ranked_path,
        occurrences_path,
        contigs_fna,
        out_tsv,
        shuffle_iterations=5,
        top_n=1,
        seed=42,
        candidate_source="esm_scores",
        esm_scores_tsv=esm_scores_path,
        dataset_tsv=dataset_path,
        selection_scope="per_genome",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert out["candidate_id"].tolist() == ["c1", "c3"]
