
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.ranking.rank_candidates import rank_candidates


def _run_rank(
    base_tsv: Path,
    out_tsv: Path,
    min_rule_score: float | None = None,
    top_n: int = 0,
    hmm_tsv: Path | None = None,
    rules_tsv: Path | None = None,
    esm_tsv: Path | None = None,
) -> None:
    snakemake = SimpleNamespace(
        input=SimpleNamespace(
            base_tsv=str(base_tsv),
            hmm_tsv=[] if hmm_tsv is None else str(hmm_tsv),
            rules_tsv=[] if rules_tsv is None else str(rules_tsv),
            esm_tsv=[] if esm_tsv is None else str(esm_tsv),
        ),
        output=SimpleNamespace(tsv=str(out_tsv)),
        params={
            "min_rule_score": min_rule_score,
            "top_n": top_n,
            "weights": {
                "hmm_hit": 1.0,
                "rule_score": 1.0,
                "esm_similarity_score": 1.0,
            },
        },
        log=[],
    )
    rank_candidates(snakemake)


def test_ranking_tie_break_is_candidate_id(tmp_path: Path) -> None:
    base = pd.DataFrame(
        [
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
            {
                "candidate_id": "c1",
                "peptide_seq": "MEE",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 9,
                "nt_end_core": 18,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 27,
                "source_locus_id": "o1",
            },
        ]
    )

    base_tsv = tmp_path / "base.tsv"
    out_tsv = tmp_path / "ranked.tsv"
    base.to_csv(base_tsv, sep="\t", index=False)

    _run_rank(base_tsv, out_tsv)

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["candidate_id"].tolist() == ["c1", "c2"]
    assert ranked["candidate_rank"].tolist() == [1, 2]


def test_ranking_applies_min_rule_score_filter(tmp_path: Path) -> None:
    base = pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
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
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "MEE",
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
                "nt_start_window": 0,
                "nt_end_window": 27,
                "source_locus_id": "o2",
            },
        ]
    )
    rules = pd.DataFrame(
        [
            {"candidate_id": "c1", "rule_score": 2.0, "rule_failed_constraints": "", "rule_pass": True},
            {"candidate_id": "c2", "rule_score": 0.5, "rule_failed_constraints": "x", "rule_pass": False},
        ]
    )

    base_tsv = tmp_path / "base.tsv"
    rules_tsv = tmp_path / "rules.tsv"
    out_tsv = tmp_path / "ranked.tsv"
    base.to_csv(base_tsv, sep="\t", index=False)
    rules.to_csv(rules_tsv, sep="\t", index=False)

    _run_rank(base_tsv, out_tsv, min_rule_score=1.0, rules_tsv=rules_tsv)

    ranked = pd.read_csv(out_tsv, sep="\t")
    assert ranked["candidate_id"].tolist() == ["c1"]
    assert ranked["candidate_rank"].tolist() == [1]
