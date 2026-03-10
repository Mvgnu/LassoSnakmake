from pathlib import Path

import pandas as pd
import pytest


torch = pytest.importorskip("torch")

from workflow.scripts.scoring.score_esm import score_esm_orfs
from workflow.scripts.scoring.score_hmm import score_hmm_orfs


ORF_COLUMNS = [
    "orf_id",
    "peptide_hash",
    "genome_id",
    "contig_id",
    "strand",
    "frame",
    "nt_start_orf",
    "nt_end_orf",
    "aa_len",
    "start_codon_triplet",
    "has_start_codon",
    "stop_codon_present",
    "source",
    "peptide_seq",
]


def _write_orfs(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "p1",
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
                "peptide_hash": "p2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "BBB",
            },
            {
                "orf_id": "o3",
                "peptide_hash": "p3",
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
        ],
        columns=ORF_COLUMNS,
    ).to_csv(path, sep="\t", index=False)


def _write_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "AAA",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "nt_start_window": 0,
                "nt_end_window": 9,
                "source_locus_id": "L1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "AAB",
                "genome_id": "g9",
                "contig_id": "g9::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "nt_start_window": 0,
                "nt_end_window": 9,
                "source_locus_id": "L1",
            },
            {
                "candidate_id": "c3",
                "peptide_seq": "ZZZ",
                "genome_id": "g9",
                "contig_id": "g9::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "nt_start_window": 0,
                "nt_end_window": 9,
                "source_locus_id": "L2",
            },
        ]
    ).to_csv(path, sep="\t", index=False)


def test_score_hmm_orfs_is_genome_scoped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    orfs_tsv = tmp_path / "orfs.tsv"
    hmm_profile = tmp_path / "family.hmm"
    out_tsv = tmp_path / "g1.tsv"
    _write_orfs(orfs_tsv)
    hmm_profile.write_text("HMMER3/f\n", encoding="utf-8")

    def _fake_hmmsearch(
        hmm_profile: Path,
        orf_faa: Path,
        out_tbl: Path,
        hmmsearch_bin: str,
    ) -> None:
        _ = (hmm_profile, orf_faa, hmmsearch_bin)
        out_tbl.write_text(
            "\n".join(
                [
                    "# hmmer tblout",
                    "o1 - model - 1e-20 50.0 0.0",
                    "o2 - model - 0.5 10.0 0.0",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    monkeypatch.setattr("workflow.scripts.scoring.score_hmm._run_hmmsearch", _fake_hmmsearch)
    score_hmm_orfs(orfs_tsv, "g1", out_tsv, hmm_profile, evalue_cutoff=1e-2)

    scored = pd.read_csv(out_tsv, sep="\t")
    assert scored["orf_id"].tolist() == ["o1", "o2"]
    assert scored["genome_id"].tolist() == ["g1", "g1"]
    assert scored["hmm_hit"].tolist() == [True, False]


def test_score_esm_orfs_uses_dataset_locus_groups(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "g1.tsv"

    _write_dataset(dataset_tsv)
    _write_orfs(orfs_tsv)
    torch.save(
        torch.tensor(
            [
                [1.0, 0.0],
                [0.9, 0.1],
                [0.0, 1.0],
            ],
            dtype=torch.float32,
        ),
        ref_pt,
    )
    ref_ids.write_text("c1\nc2\nc3\n", encoding="utf-8")

    class _FakeEmbedder:
        def __init__(self, *_args, **_kwargs) -> None:
            pass

        def embed_batch(self, sequences: list[str]):
            assert sequences == ["AAA", "BBB"]
            return torch.tensor([[1.0, 0.0], [0.0, 1.0]], dtype=torch.float32)

    monkeypatch.setattr("workflow.scripts.scoring.score_esm.ESM2LongEmbedder", _FakeEmbedder)

    score_esm_orfs(
        reference_pt=ref_pt,
        reference_ids=ref_ids,
        reference_source="dataset",
        dataset_tsv=dataset_tsv,
        orfs_tsv=orfs_tsv,
        genome_id="g1",
        out_tsv=out_tsv,
        top_n=2,
        score_batch_size=8,
    )

    scored = pd.read_csv(out_tsv, sep="\t")
    assert scored["orf_id"].tolist() == ["o1", "o2"]
    assert scored["esm_best_match_id"].tolist() == ["c1", "c3"]
    assert float(scored.iloc[0]["esm_similarity_score"]) > 0.99
    assert abs(float(scored.iloc[0]["esm_top_n_mean_similarity"]) - 0.5) < 1e-6


def test_score_esm_orfs_uses_external_locus_tokens(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    orfs_tsv = tmp_path / "orfs.tsv"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "g2.tsv"
    _write_orfs(orfs_tsv)
    torch.save(torch.tensor([[1.0, 0.0]], dtype=torch.float32), ref_pt)
    ref_ids.write_text("ref1|locus=L1\n", encoding="utf-8")

    class _FakeEmbedder:
        def __init__(self, *_args, **_kwargs) -> None:
            pass

        def embed_batch(self, sequences: list[str]):
            assert sequences == ["CCC"]
            return torch.tensor([[1.0, 0.0]], dtype=torch.float32)

    monkeypatch.setattr("workflow.scripts.scoring.score_esm.ESM2LongEmbedder", _FakeEmbedder)

    score_esm_orfs(
        reference_pt=ref_pt,
        reference_ids=ref_ids,
        reference_source="validated_faa",
        orfs_tsv=orfs_tsv,
        genome_id="g2",
        out_tsv=out_tsv,
        top_n=1,
        score_batch_size=8,
    )

    scored = pd.read_csv(out_tsv, sep="\t")
    assert scored["orf_id"].tolist() == ["o3"]
    assert scored["esm_best_match_id"].tolist() == ["ref1|locus=L1"]
