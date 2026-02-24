
from pathlib import Path
import json

import pandas as pd
from Bio.Seq import Seq

from workflow.scripts.check_conservation import _synonymous_shuffle, _synonymous_shuffle_mode, run_conservation


def _write_fasta(path: Path, entries: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in entries:
            handle.write(f">{name}\n{seq}\n")


def test_synonymous_shuffle_preserves_translation() -> None:
    dna = "ATGGCTGAA"  # M A E
    shuffled = _synonymous_shuffle(dna, __import__("random").Random(7))
    assert len(shuffled) == len(dna)
    assert str(Seq(dna).translate(table=11)) == str(Seq(shuffled).translate(table=11))


def test_within_aa_permutation_preserves_start_and_codon_multiset() -> None:
    rng = __import__("random").Random(3)
    dna = "GTGCTGCTTTTAAG"  # GTG + CTG/CTT/TAA + trailing G remainder
    shuffled = _synonymous_shuffle_mode(dna, rng, mode="within_aa_permutation")

    assert shuffled[:3] == "GTG"
    assert len(shuffled) == len(dna)
    original_codons = [dna[i : i + 3] for i in range(3, 12, 3)]
    shuffled_codons = [shuffled[i : i + 3] for i in range(3, 12, 3)]
    assert sorted(original_codons) == sorted(shuffled_codons)
    assert shuffled[12:] == "AG"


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

    run_conservation(ranked_path, occurrences_path, contigs_fna, out1, shuffle_iterations=20, top_n=10, seed=42)
    run_conservation(ranked_path, occurrences_path, contigs_fna, out2, shuffle_iterations=20, top_n=10, seed=42)

    df1 = pd.read_csv(out1, sep="\t")
    df2 = pd.read_csv(out2, sep="\t")

    assert df1.equals(df2)
    assert int(df1.iloc[0]["null_N"]) == 20
    assert df1.iloc[0]["notes"] == "synonymous_codon_shuffle_table11:within_aa_permutation"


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

    with pytest.raises(ValueError):
        run_conservation(ranked_path, occurrences_path, contigs_fna, out_tsv, shuffle_iterations=5, top_n=5, seed=42)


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
    codon_usage_json.write_text(json.dumps(codon_usage_payload, sort_keys=True), encoding="utf-8")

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
