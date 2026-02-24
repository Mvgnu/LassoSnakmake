import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.qc_validate import qc_validate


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
            {"candidate_id": "c1", "candidate_rank": 1, "composite_score": 1.0},
        ]
    )

    manifest_path = tmp_path / "manifest.json"
    dataset_path = tmp_path / "dataset.tsv"
    ranked_path = tmp_path / "ranked.tsv"
    report_path = tmp_path / "qc.json"

    manifest_path.write_text(json.dumps({"config_sha256": "abc", "run_id": "run_x"}), encoding="utf-8")
    dataset.to_csv(dataset_path, sep="\t", index=False)
    ranked.to_csv(ranked_path, sep="\t", index=False)

    snakemake = SimpleNamespace(
        input=SimpleNamespace(manifest=str(manifest_path), dataset_tsv=str(dataset_path), ranked_tsv=str(ranked_path)),
        output=SimpleNamespace(report=str(report_path)),
        params={"top_n": 10},
        log=[],
    )

    qc_validate(snakemake)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["ok"] is False
    assert any("dataset candidate_id values are not unique" in failure for failure in report["failures"])
