import json
from pathlib import Path
import random

import pandas as pd
import pytest
from Bio.Seq import Seq

from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.ids import peptide_hash
from workflow.scripts.orfs.index_orfs import build_index
from workflow.scripts.conservation.check_conservation import (
    _synonymous_shuffle_mode,
    run_conservation,
)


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
    rows = [
        _orf_row("o1", "g1", "g1::c1", 0, 9, "MAE"),
        _orf_row("o2", "g1", "g1::c1", 9, 18, "MKT"),
        _orf_row("o3", "g2", "g2::c1", 0, 9, "MAE"),
        _orf_row("o4", "g2", "g2::c1", 9, 18, "MNN"),
    ]
    pd.DataFrame(rows).sort_values(
        ["contig_id", "strand", "frame", "nt_start_orf", "orf_id"],
        kind="mergesort",
    ).to_csv(path, sep="\t", index=False)
    build_index(
        [path],
        path.with_suffix(".sqlite"),
        path.with_suffix(".recurrence.tsv"),
    )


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
                "retrieval_score": 0.60,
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
                "retrieval_score": 0.93,
            },
            {
                "orf_id": "o4",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 18,
                "peptide_seq": "MNN",
                "orf_retrieval_rank_within_genome": 2,
                "retrieval_score": 0.55,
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
                "esm_similarity_score": 0.70,
                "esm_best_match_id": "ref1",
                "esm_top_n_mean_similarity": 0.72,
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


def _write_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MAE",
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
                "nt_end_window": 9,
                "source_locus_id": "o1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 9,
                "nt_end_core": 18,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 9,
                "nt_end_window": 18,
                "source_locus_id": "o2",
            },
            {
                "candidate_id": "c3",
                "peptide_seq": "MNN",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 9,
                "nt_end_core": 18,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a3",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 9,
                "nt_end_window": 18,
                "source_locus_id": "o4",
            },
        ]
    ).sort_values(["candidate_id"], kind="mergesort").to_csv(path, sep="\t", index=False)


def _write_codon_usage(path: Path, genome_ids: list[str]) -> None:
    _, aa_to_codons = codon_maps_for_table(11, include_stop_codons=True)
    aa_profiles = {
        aa: {codon: 1.0 / len(codons) for codon in codons}
        for aa, codons in aa_to_codons.items()
    }
    payload = {
        "schema_version": 1,
        "genetic_table": 11,
        "basis": "cds",
        "scope": "per_genome",
        "pseudocount": 1.0,
        "profiles": {
            genome_id: {"total_codons": 100, "aa": aa_profiles}
            for genome_id in genome_ids
        },
    }
    path.write_text(json.dumps(payload), encoding="utf-8")


def test_synonymous_shuffle_preserves_translation() -> None:
    dna = "ATGGCTGAA"
    codon_to_aa, aa_to_codons = codon_maps_for_table(11)
    shuffled = _synonymous_shuffle_mode(
        dna=dna,
        rng=random.Random(7),
        mode="within_aa_permutation",
        codon_to_aa=codon_to_aa,
        aa_to_codons=aa_to_codons,
    )
    assert str(Seq(dna).translate(table=11)) == str(Seq(shuffled).translate(table=11))


def test_conservation_is_deterministic_for_retrieved_orfs(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out1 = tmp_path / "cons1.tsv"
    out2 = tmp_path / "cons2.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")])

    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
        contigs_fna=contigs_fna,
        out_tsv=out1,
        shuffle_iterations=20,
        top_n=1,
        seed=42,
        selection_source="ranking",
    )
    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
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
    assert int(df1.iloc[0]["observed_recurrence"]) == 2
    assert "selection_source=ranking" in str(df1.iloc[0]["notes"])


def test_conservation_can_select_from_esm_orf_scores_using_top_n_mean(tmp_path: Path) -> None:
    esm_path = tmp_path / "esm.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    _write_esm_orf_scores(esm_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")])

    run_conservation(
        ranked_tsv=None,
        esm_orf_scores_tsv=esm_path,
        orf_db=orfs_path.with_suffix(".sqlite"),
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


def test_conservation_selects_top_n_per_genome_from_retrieval_ranking(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")])

    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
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


def test_conservation_weighted_mode_uses_codon_usage_profiles(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    codon_usage_json = tmp_path / "codon_usage.json"
    out_tsv = tmp_path / "cons.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_codon_usage(codon_usage_json, ["g1", "g2"])
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")])

    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        shuffle_iterations=10,
        top_n=1,
        seed=42,
        shuffle_mode="weighted_synonymous_replacement",
        codon_usage_json=codon_usage_json,
        codon_usage_scope="per_genome",
        selection_source="ranking",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert "scope=per_genome:basis=cds" in str(out.iloc[0]["notes"])


def test_conservation_can_emit_reference_family_baseline_from_dataset(
    tmp_path: Path,
) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    dataset_tsv = tmp_path / "dataset.tsv"
    out_tsv = tmp_path / "cons.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_dataset(dataset_tsv)
    _write_fasta(
        contigs_fna,
        [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")],
    )

    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        shuffle_iterations=10,
        top_n=1,
        seed=42,
        dataset_tsv=dataset_tsv,
        reference_family_baseline_enabled=True,
        reference_family_source="dataset",
        reference_family_metric="top_n_mean_identity",
        reference_family_top_n=2,
        selection_source="ranking",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert "reference_family_identity_score" in out.columns
    assert "reference_family_identity_z" in out.columns
    assert "reference_family_source=dataset" in str(out.iloc[0]["notes"])
    assert "reference_family_metric=top_n_mean_identity" in str(out.iloc[0]["notes"])


def test_conservation_can_emit_reference_family_null_baseline_from_dataset(
    tmp_path: Path,
) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    dataset_tsv = tmp_path / "dataset.tsv"
    out_tsv = tmp_path / "cons.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_dataset(dataset_tsv)
    _write_fasta(
        contigs_fna,
        [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")],
    )

    run_conservation(
        ranked_tsv=retrieved_path,
        esm_orf_scores_tsv=None,
        orf_db=orfs_path.with_suffix(".sqlite"),
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        shuffle_iterations=10,
        top_n=1,
        seed=42,
        dataset_tsv=dataset_tsv,
        family_orf_db=orfs_path.with_suffix(".sqlite"),
        family_contigs_fna=contigs_fna,
        reference_family_null_baseline_enabled=True,
        reference_family_source="dataset",
        selection_source="ranking",
    )

    out = pd.read_csv(out_tsv, sep="\t")
    assert "reference_family_null_z_baseline_mean" in out.columns
    assert "reference_family_null_z_baseline_std" in out.columns
    assert "reference_family_null_z_relative" in out.columns
    assert "reference_family_null_baseline=dataset" in str(out.iloc[0]["notes"])


def test_conservation_rejects_unknown_shuffle_mode(tmp_path: Path) -> None:
    retrieved_path = tmp_path / "retrieved.tsv"
    orfs_path = tmp_path / "orfs.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "cons.tsv"

    _write_retrieved_orfs(retrieved_path)
    _write_orfs(orfs_path)
    _write_fasta(contigs_fna, [("g1::c1", "ATGGCTGAAATGAAAACC"), ("g2::c1", "ATGGCCGAGATGAATAAT")])

    with pytest.raises(ValueError, match="Unsupported conservation.shuffle_mode"):
        run_conservation(
            ranked_tsv=retrieved_path,
            esm_orf_scores_tsv=None,
            orf_db=orfs_path.with_suffix(".sqlite"),
            contigs_fna=contigs_fna,
            out_tsv=out_tsv,
            shuffle_iterations=10,
            top_n=1,
            seed=42,
            shuffle_mode="bad_mode",
            selection_source="ranking",
        )
