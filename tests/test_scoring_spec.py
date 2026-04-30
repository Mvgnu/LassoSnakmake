from pathlib import Path

import pandas as pd
import pytest


torch = pytest.importorskip("torch")

from workflow.scripts.scoring.score_esm import score_esm_orfs
from workflow.scripts.scoring.score_blast import score_blast_orfs
from workflow.scripts.scoring.score_hmm import score_hmm_orfs
from workflow.scripts.scoring.score_rules import score_rules_orfs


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


def _write_orf_shard(path: Path, genome_id: str) -> None:
    full = path.parent / f"{genome_id}.source.tsv"
    _write_orfs(full)
    df = pd.read_csv(full, sep="\t")
    df[df["genome_id"].astype(str) == genome_id].to_csv(path, sep="\t", index=False)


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


def _write_rules_json(path: Path) -> None:
    path.write_text(
        """
{
  "version": "1.0",
  "rules": {
    "core_start_residue": {
      "name": "core_start_residue",
      "enabled": true,
      "weight": 1.0,
      "parameters": {
        "scores": {"A": 1.0},
        "penalty_other": -1.0,
        "hard_forbidden": ["P"],
        "penalty_forbidden": -5.0
      }
    },
    "ring_closure_residue": {
      "name": "ring_closure_residue",
      "enabled": true,
      "weight": 4.0,
      "parameters": {
        "allowed_positions": [7, 8, 9],
        "residues": ["D", "E"],
        "position_weights": {"7": 1.0, "8": 0.9, "9": 0.8},
        "penalty_if_missing_in_allowed_window": -4.0
      }
    },
    "core_length": {
      "name": "core_length",
      "enabled": true,
      "weight": 1.0,
      "parameters": {
        "min": 8,
        "max": 20,
        "optimal_min": 10,
        "optimal_max": 14,
        "score_optimal": 1.0,
        "score_acceptable": 0.5,
        "penalty_outside": -1.0
      }
    }
  }
}
        """.strip()
        + "\n",
        encoding="utf-8",
    )


def test_score_hmm_orfs_is_genome_scoped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    orfs_tsv = tmp_path / "g1.tsv"
    hmm_profile = tmp_path / "family.hmm"
    out_tsv = tmp_path / "g1.tsv"
    _write_orf_shard(orfs_tsv, "g1")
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


def test_score_rules_orfs_emits_best_prediction_per_orf(tmp_path: Path) -> None:
    orfs_tsv = tmp_path / "orfs.tsv"
    rules_json = tmp_path / "rules.json"
    out_tsv = tmp_path / "g1.tsv"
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
                "nt_end_orf": 45,
                "aa_len": 15,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKTAAAGAADEFLIV",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "p2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 48,
                "nt_end_orf": 81,
                "aa_len": 11,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "PPPPPPPPPPP",
            },
        ],
        columns=ORF_COLUMNS,
    ).to_csv(orfs_tsv, sep="\t", index=False)
    _write_rules_json(rules_json)

    score_rules_orfs(
        orfs_tsv=orfs_tsv,
        genome_id="g1",
        out_tsv=out_tsv,
        rules_json=rules_json,
        top_n_predictions=3,
        allow_inverted=False,
        min_leader_aa=3,
    )

    scored = pd.read_csv(out_tsv, sep="\t")
    assert scored["orf_id"].tolist() == ["o1", "o2"]
    assert int(scored.iloc[0]["predicted_cleavage_position"]) == 3
    assert scored.iloc[0]["predicted_core_seq"] == "AAAGAADEFLIV"
    assert float(scored.iloc[0]["rule_score"]) > 0.0
    assert scored.iloc[1]["predicted_core_seq"] == "PPPPPPPP"
    assert float(scored.iloc[1]["rule_score"]) < 0.0


def test_score_esm_orfs_uses_dataset_locus_groups(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    orfs_tsv = tmp_path / "g1.tsv"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "g1.tsv"

    _write_dataset(dataset_tsv)
    _write_orf_shard(orfs_tsv, "g1")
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
    orfs_tsv = tmp_path / "g2.tsv"
    ref_pt = tmp_path / "ref.pt"
    ref_ids = tmp_path / "ref_ids.txt"
    out_tsv = tmp_path / "g2.tsv"
    _write_orf_shard(orfs_tsv, "g2")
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


def test_score_blast_orfs_uses_grouped_top_n_bitscore(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    orfs_tsv = tmp_path / "g1.tsv"
    out_tsv = tmp_path / "g1.blast.tsv"

    _write_dataset(dataset_tsv)
    _write_orf_shard(orfs_tsv, "g1")

    def _fake_blast(
        query_faa: Path,
        subject_faa: Path,
        out_tsv: Path,
        blastp_bin: str,
        max_target_seqs: int,
    ) -> None:
        _ = (query_faa, subject_faa, blastp_bin, max_target_seqs)
        out_tsv.write_text(
            "\n".join(
                [
                    "o1\tc1\t60\t1e-20",
                    "o1\tc2\t30\t1e-10",
                    "o1\tc3\t15\t1e-4",
                    "o2\tc2\t45\t1e-8",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    monkeypatch.setattr("workflow.scripts.scoring.score_blast._run_blastp", _fake_blast)

    score_blast_orfs(
        orfs_tsv=orfs_tsv,
        genome_id="g1",
        out_tsv=out_tsv,
        reference_source="dataset",
        blast_top_n=2,
        dataset_tsv=dataset_tsv,
    )

    scored = pd.read_csv(out_tsv, sep="\t")
    assert scored["orf_id"].tolist() == ["o1", "o2"]
    assert scored["blast_best_match_id"].tolist() == ["c1", "c2"]
    assert scored["blast_bitscore"].tolist() == [60.0, 45.0]
    assert scored["blast_top_n_mean_similarity"].tolist() == [37.5, 45.0]
