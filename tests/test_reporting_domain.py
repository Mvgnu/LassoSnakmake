
import json
from pathlib import Path

import pandas as pd

from workflow.scripts.reporting.generate_report import build_report


def test_reporting_bundle_contains_qc_status(tmp_path: Path) -> None:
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
                "retrieval_score": 2.0,
            },
            {
                "orf_id": "o2",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "peptide_seq": "MEE",
                "orf_retrieval_rank_within_genome": 2,
                "retrieval_score": 1.5,
            },
        ]
    )
    conservation = pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "p1",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "observed_recurrence": 2,
                "observed_identity": 0.9,
                "null_N": 20,
                "null_mean": 0.4,
                "null_std": 0.1,
                "p_value": 0.01,
                "z_score": 5.0,
                "reference_family_identity_score": 0.85,
                "reference_family_identity_baseline_mean": 0.62,
                "reference_family_identity_baseline_std": 0.1,
                "reference_family_identity_z": 2.3,
                "reference_family_null_z_baseline_mean": 1.1,
                "reference_family_null_z_baseline_std": 0.4,
                "reference_family_null_z_relative": 0.8,
            }
        ]
    )
    qc = {
        "ok": True,
        "failures": [],
        "summary": {"dataset_n": 2, "ranked_n": 2, "occurrences_n": 2, "conservation_n": 1},
        "config_hash": "abc",
        "run_id": "run_1",
    }

    ranked_path = tmp_path / "ranked.tsv"
    conservation_path = tmp_path / "conservation.tsv"
    qc_path = tmp_path / "qc.json"
    out_tsv = tmp_path / "report_summary.tsv"
    out_html = tmp_path / "report.html"

    ranked.to_csv(ranked_path, sep="\t", index=False)
    conservation.to_csv(conservation_path, sep="\t", index=False)
    qc_path.write_text(json.dumps(qc), encoding="utf-8")

    build_report(ranked_path, out_tsv, out_html, top_n=10, conservation_tsv=conservation_path, qc_json=qc_path)

    summary = pd.read_csv(out_tsv, sep="\t")
    html = out_html.read_text(encoding="utf-8")

    assert len(summary) == 2
    assert "observed_recurrence" in summary.columns
    assert "reference_family_identity_z" in summary.columns
    assert "reference_family_null_z_relative" in summary.columns
    assert "QC Status: PASS" in html
    assert "run_1" in html
