from pathlib import Path

import pandas as pd
import pytest

torch = pytest.importorskip("torch")
from workflow.scripts.scoring.build_hmm import build_hmm_profile
from workflow.scripts.scoring.score_esm import score_esm
from workflow.scripts.scoring.score_hmm import score_hmm
from workflow.scripts.scoring.score_rules import score_rules


def _write_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "GGGGCC",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 9,
                "nt_end_core": 27,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 36,
                "source_locus_id": "o1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 18,
                "source_locus_id": "o2",
            },
        ]
    ).to_csv(path, sep="\t", index=False)


def test_hmm_and_rules_scores_cover_all_candidates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    hmm_profile = tmp_path / "classifier.hmm"
    hmm_out = tmp_path / "hmm_scores.tsv"
    rules_out = tmp_path / "rules_scores.tsv"
    _write_dataset(dataset_tsv)
    hmm_profile.write_text("HMMER3/f", encoding="utf-8")

    def _fake_hmmsearch(
        hmm_profile: Path,
        candidate_faa: Path,
        out_tbl: Path,
        hmmsearch_bin: str,
    ) -> None:
        _ = (hmm_profile, candidate_faa, hmmsearch_bin)
        out_tbl.write_text(
            "\n".join(
                [
                    "# hmmer tblout",
                    "c1 - model - 1e-25 48.5 0.0",
                    "c2 - model - 0.5 11.0 0.0",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    monkeypatch.setattr("workflow.scripts.scoring.score_hmm._run_hmmsearch", _fake_hmmsearch)

    score_hmm(dataset_tsv, hmm_out, hmm_profile, evalue_cutoff=1e-2)
    score_rules(dataset_tsv, rules_out)

    hmm = pd.read_csv(hmm_out, sep="\t")
    rules = pd.read_csv(rules_out, sep="\t")

    assert hmm["candidate_id"].tolist() == ["c1", "c2"]
    assert hmm["hmm_hit"].tolist() == [True, False]
    assert rules["candidate_id"].tolist() == ["c1", "c2"]
    assert set(hmm.columns) == {"candidate_id", "hmm_hit", "hmm_evalue", "hmm_bitscore"}
    assert set(rules.columns) == {"candidate_id", "rule_score", "rule_failed_constraints", "rule_pass"}


def test_rules_scores_support_profile_constraints(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    rules_out = tmp_path / "rules_scores.tsv"
    _write_dataset(dataset_tsv)

    score_rules(
        dataset_tsv,
        rules_out,
        rules_profile={
            "pass_threshold": 2.0,
            "required_residues": ["C"],
            "forbidden_motifs": ["KK"],
            "motif_bonus": {"GGG": 1.0},
        },
    )
    rules = pd.read_csv(rules_out, sep="\t")
    by_id = {row["candidate_id"]: row for _, row in rules.iterrows()}

    assert bool(by_id["c1"]["rule_pass"]) is True
    assert bool(by_id["c2"]["rule_pass"]) is False
    assert "missing_residue:C" in str(by_id["c2"]["rule_failed_constraints"])
    assert "score_below_threshold" in str(by_id["c2"]["rule_failed_constraints"])


def test_esm_scores_cover_all_candidates(tmp_path: Path) -> None:
    query_pt = tmp_path / "query.pt"
    query_ids = tmp_path / "query_ids.txt"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "esm.tsv"
    out_hits = tmp_path / "esm_hits.tsv"

    torch.save(torch.tensor([[1.0, 0.0], [0.0, 1.0]], dtype=torch.float32), query_pt)
    query_ids.write_text("c2\nc1\n", encoding="utf-8")
    torch.save(torch.tensor([[1.0, 0.0]], dtype=torch.float32), ref_pt)
    ref_ids.write_text("refA|locus=L1\n", encoding="utf-8")

    score_esm(
        query_pt=query_pt,
        query_ids=query_ids,
        out_tsv=out_tsv,
        out_hits_tsv=out_hits,
        top_n=1,
        reference_mode="external",
        reference_pt=ref_pt,
        reference_ids=ref_ids,
    )
    esm = pd.read_csv(out_tsv, sep="\t")

    assert esm["candidate_id"].tolist() == ["c1", "c2"]
    assert len(esm) == 2
    assert "esm_similarity_score" in esm.columns
    assert "esm_best_match_id" in esm.columns
    assert "esm_top_n_mean_similarity" in esm.columns


def test_esm_top_n_grouped_scoring_uses_locus_groups(tmp_path: Path) -> None:
    query_pt = tmp_path / "query.pt"
    query_ids = tmp_path / "query_ids.txt"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "esm.tsv"
    out_hits = tmp_path / "esm_hits.tsv"

    # One candidate matches ref1/ref2 strongly (same locus) and ref3 weakly (different locus).
    torch.save(torch.tensor([[1.0, 0.0]], dtype=torch.float32), query_pt)
    query_ids.write_text("c1\n", encoding="utf-8")
    torch.save(
        torch.tensor(
            [
                [1.0, 0.0],   # locus L1 variant A
                [0.9, 0.1],   # locus L1 variant B
                [0.0, 1.0],   # locus L2
            ],
            dtype=torch.float32,
        ),
        ref_pt,
    )
    ref_ids.write_text("r1|locus=L1\nr2|locus=L1\nr3|locus=L2\n", encoding="utf-8")

    score_esm(
        query_pt=query_pt,
        query_ids=query_ids,
        out_tsv=out_tsv,
        out_hits_tsv=out_hits,
        top_n=2,
        reference_mode="external",
        reference_pt=ref_pt,
        reference_ids=ref_ids,
    )
    esm = pd.read_csv(out_tsv, sep="\t")

    row = esm.iloc[0]
    assert row["esm_best_match_id"] == "r1|locus=L1"
    assert float(row["esm_similarity_score"]) > 0.99
    # top-2 grouped: mean(best L1, best L2) = mean(1.0, 0.0)
    assert abs(float(row["esm_top_n_mean_similarity"]) - 0.5) < 1e-6


def test_esm_scoring_raises_when_reference_artifacts_are_missing(tmp_path: Path) -> None:
    query_pt = tmp_path / "query.pt"
    query_ids = tmp_path / "query_ids.txt"
    out_tsv = tmp_path / "esm.tsv"
    out_hits = tmp_path / "esm_hits.tsv"

    torch.save(torch.tensor([[1.0, 0.0]], dtype=torch.float32), query_pt)
    query_ids.write_text("c1\n", encoding="utf-8")

    with pytest.raises(FileNotFoundError):
        score_esm(
            query_pt=query_pt,
            query_ids=query_ids,
            out_tsv=out_tsv,
            out_hits_tsv=out_hits,
            top_n=1,
            reference_mode="external",
            reference_pt=tmp_path / "missing_ref.pt",
            reference_ids=tmp_path / "missing_ref_ids.txt",
        )


def test_esm_scores_dataset_reference_excludes_self(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    query_pt = tmp_path / "query.pt"
    query_ids = tmp_path / "query_ids.txt"
    out_tsv = tmp_path / "esm.tsv"
    out_hits = tmp_path / "esm_hits.tsv"

    _write_dataset(dataset_tsv)
    torch.save(
        torch.tensor(
            [
                [1.0, 0.0],  # c1
                [0.0, 1.0],  # c2
            ],
            dtype=torch.float32,
        ),
        query_pt,
    )
    query_ids.write_text("c1\nc2\n", encoding="utf-8")

    score_esm(
        query_pt=query_pt,
        query_ids=query_ids,
        out_tsv=out_tsv,
        out_hits_tsv=out_hits,
        top_n=1,
        reference_mode="dataset_reference",
        dataset_tsv=dataset_tsv,
    )
    esm = pd.read_csv(out_tsv, sep="\t").sort_values("candidate_id", kind="mergesort")
    assert esm["candidate_id"].tolist() == ["c1", "c2"]
    # Self-match excluded, so each row matches the other candidate.
    assert esm["esm_best_match_id"].tolist() == ["c2", "c1"]
    assert (esm["esm_similarity_score"].astype(float) < 1.0).all()


def test_esm_orf_retrieval_emits_top_hits(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    query_pt = tmp_path / "query.pt"
    query_ids = tmp_path / "query_ids.txt"
    orfs_tsv = tmp_path / "orfs.tsv"
    out_tsv = tmp_path / "esm.tsv"
    out_hits = tmp_path / "esm_hits.tsv"

    _write_dataset(dataset_tsv)
    torch.save(
        torch.tensor(
            [
                [1.0, 0.0],  # c1
                [0.0, 1.0],  # c2
            ],
            dtype=torch.float32,
        ),
        query_pt,
    )
    query_ids.write_text("c1\nc2\n", encoding="utf-8")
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
                "peptide_seq": "AAA",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 9,
                "nt_end_orf": 18,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "BBB",
            },
            {
                "orf_id": "o3",
                "peptide_hash": "h3",
                "genome_id": "g2",
                "contig_id": "g2::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "CCC",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    class _FakeEmbedder:
        def __init__(self, _cfg: object) -> None:
            pass

        def embed_batch(self, sequences: list[str]) -> object:
            mapping = {
                "AAA": torch.tensor([1.0, 0.0], dtype=torch.float32),
                "BBB": torch.tensor([0.0, 1.0], dtype=torch.float32),
                "CCC": torch.tensor([0.5, 0.5], dtype=torch.float32),
            }
            return torch.stack([mapping[str(seq)] for seq in sequences], dim=0)

    monkeypatch.setattr("workflow.scripts.scoring.score_esm.ESM2LongEmbedder", _FakeEmbedder)

    score_esm(
        query_pt=query_pt,
        query_ids=query_ids,
        out_tsv=out_tsv,
        out_hits_tsv=out_hits,
        top_n=2,
        similarity_mode="orf_retrieval",
        dataset_tsv=dataset_tsv,
        orfs_tsv=orfs_tsv,
        retrieval_scope="same_genome",
        retrieval_top_k=2,
    )

    esm = pd.read_csv(out_tsv, sep="\t").sort_values("candidate_id", kind="mergesort")
    hits = pd.read_csv(out_hits, sep="\t")

    assert esm["candidate_id"].tolist() == ["c1", "c2"]
    assert esm["esm_best_match_id"].tolist() == ["o1", "o2"]
    assert hits["candidate_id"].astype(str).tolist() == ["c1", "c1", "c2", "c2"]


def test_build_hmm_profile_from_dataset_uses_dataset_candidates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    out_hmm = tmp_path / "profile.hmm"
    _write_dataset(dataset_tsv)

    commands: list[list[str]] = []

    def _fake_run(cmd: list[str], stdout_path: Path | None = None) -> None:
        commands.append(cmd)
        if stdout_path is not None:
            stdout_path.write_text(">aligned\nMKT-\n", encoding="utf-8")
            return
        out_hmm.write_text("HMMER3/f\n", encoding="utf-8")

    monkeypatch.setattr("workflow.scripts.scoring.build_hmm._run_checked", _fake_run)

    build_hmm_profile(
        mode="build_from_dataset",
        out_hmm=out_hmm,
        dataset_tsv=dataset_tsv,
        hmmbuild_bin="hmmbuild_tool",
        mafft_bin="mafft_tool",
    )

    raw_faa = tmp_path / ".hmm_build/candidates.raw.faa"
    assert raw_faa.exists()
    raw_text = raw_faa.read_text(encoding="utf-8")
    assert ">c1" in raw_text
    assert ">c2" in raw_text
    assert out_hmm.exists()
    assert commands[0][0] == "mafft_tool"
    assert commands[1][0] == "hmmbuild_tool"


def test_build_hmm_profile_from_fasta_uses_source_faa(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source_faa = tmp_path / "source.faa"
    out_hmm = tmp_path / "profile.hmm"
    source_faa.write_text(">x2\nMKT\n>x1\nGGGGCC\n", encoding="utf-8")

    def _fake_run(cmd: list[str], stdout_path: Path | None = None) -> None:
        if stdout_path is not None:
            stdout_path.write_text(">aligned\nMKT-\n", encoding="utf-8")
            return
        out_hmm.write_text("HMMER3/f\n", encoding="utf-8")

    monkeypatch.setattr("workflow.scripts.scoring.build_hmm._run_checked", _fake_run)

    build_hmm_profile(
        mode="build_from_fasta",
        out_hmm=out_hmm,
        source_faa=source_faa,
        hmmbuild_bin="hmmbuild_tool",
        mafft_bin="mafft_tool",
    )

    raw_faa = tmp_path / ".hmm_build/candidates.raw.faa"
    assert raw_faa.exists()
    raw_text = raw_faa.read_text(encoding="utf-8")
    assert raw_text.index(">x1") < raw_text.index(">x2")
    assert out_hmm.exists()


def test_build_hmm_profile_rejects_empty_peptide_sequence(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    out_hmm = tmp_path / "profile.hmm"
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "",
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
                "nt_end_window": 18,
                "source_locus_id": "o1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    with pytest.raises(
        ValueError, match="peptide_seq must be non-empty in precursor dataset"
    ):
        build_hmm_profile(
            mode="build_from_dataset",
            out_hmm=out_hmm,
            dataset_tsv=dataset_tsv,
            hmmbuild_bin="hmmbuild",
            mafft_bin="mafft",
        )


def test_score_hmm_rejects_empty_peptide_sequence(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    hmm_profile = tmp_path / "classifier.hmm"
    out_tsv = tmp_path / "hmm_scores.tsv"
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "",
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
                "nt_end_window": 18,
                "source_locus_id": "o1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)
    hmm_profile.write_text("HMMER3/f", encoding="utf-8")

    with pytest.raises(
        ValueError, match="peptide_seq must be non-empty in precursor dataset"
    ):
        score_hmm(dataset_tsv, out_tsv, hmm_profile, evalue_cutoff=1e-2)
