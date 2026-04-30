import json
from pathlib import Path

import pandas as pd

from workflow.scripts.evaluation.stochastic_probe_decoys import run_probe


def _write_orfs(path: Path) -> None:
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
                "nt_end_orf": 30,
                "aa_len": 10,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAAAAAAAA",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 30,
                "nt_end_orf": 60,
                "aa_len": 10,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "CCCCCCCCCC",
            },
            {
                "orf_id": "o3",
                "peptide_hash": "h3",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 60,
                "nt_end_orf": 90,
                "aa_len": 10,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "GGGGGGGGGG",
            },
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_dataset(path: Path) -> None:
    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKTAA",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 15,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 15,
                "source_locus_id": "o1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "VVVVV",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 15,
                "nt_end_core": 30,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 15,
                "nt_end_window": 30,
                "source_locus_id": "o2",
            },
        ]
    ).to_csv(path, sep="\t", index=False)


def test_stochastic_probe_dataset_source_aa_composition(tmp_path: Path) -> None:
    orf_tsv = tmp_path / "orfs.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    out_scores = tmp_path / "probe_scores.tsv"
    out_summary = tmp_path / "probe_summary.json"

    _write_orfs(orf_tsv)
    _write_dataset(dataset_tsv)

    run_probe(
        orf_tsv=orf_tsv,
        dataset_tsv=dataset_tsv,
        positive_faa=None,
        positive_source="dataset",
        out_scores_tsv=out_scores,
        out_summary_json=out_summary,
        seed=42,
        n_decoys=2,
        min_aa=5,
        max_aa=20,
        top_n=2,
        backend="aa_composition",
        model="facebook/esm2_t6_8M_UR50D",
        layer=-1,
        device="cpu",
        batch_size=8,
        max_residues=1022,
        chunk_stride=0,
        max_batch_residues=12000,
    )

    scores = pd.read_csv(out_scores, sep="\t")
    summary = json.loads(out_summary.read_text(encoding="utf-8"))

    assert set(scores["type"]) == {"positive", "decoy"}
    assert summary["positive_count"] == 2
    assert summary["decoy_count"] == 2
    assert summary["backend"] == "aa_composition"
