import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.qc.qc_validate import qc_validate


def test_qc_fails_on_duplicate_candidate_ids(tmp_path: Path) -> None:
    dataset = pd.DataFrame(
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
                "nt_end_window": 12,
                "source_locus_id": "o1",
            },
            {
                "candidate_id": "c1",
                "peptide_seq": "MEE",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 3,
                "nt_end_core": 12,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 15,
                "source_locus_id": "o2",
            },
        ]
    )
    ranked = pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 9,
                "peptide_seq": "MKT",
                "orf_retrieval_rank_within_genome": 1,
                "retrieval_score": 1.0,
            },
        ]
    )

    manifest_path = tmp_path / "manifest.json"
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    report_path = tmp_path / "qc.json"

    manifest_payload = {
        "run_id": "run_x",
        "timestamp_utc": "2026-03-01T00:00:00Z",
        "git_commit": "unknown",
        "config_sha256": "a" * 64,
        "config_normalized_path": "output/provenance/config.normalized.yaml",
        "config_normalized": {"conservation": {"shuffle_mode": "within_aa_permutation"}},
        "enabled_domains": {"qc_validation": True},
        "input_checksums": {},
        "software_versions": {"python": "3.11.0", "snakemake": "9.0.0"},
    }
    manifest_path.write_text(json.dumps(manifest_payload), encoding="utf-8")
    dataset.to_csv(dataset_path, sep="\t", index=False)
    ranked.to_csv(ranked_path, sep="\t", index=False)

    snakemake = SimpleNamespace(
        input=SimpleNamespace(manifest=str(manifest_path), dataset_tsv=str(dataset_path), ranked_tsv=str(ranked_path)),
        output=SimpleNamespace(report=str(report_path)),
        params={"top_n": 10, "conservation_selection_source": "ranking"},
        log=[],
    )

    qc_validate(snakemake)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["ok"] is False
    assert any("dataset candidate_id values are not unique" in failure for failure in report["failures"])
