from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
SMOKE_CONFIG = REPO_ROOT / "tests/config.smoke.yaml"
SMOKE_OUTPUT = REPO_ROOT / "tests/tmp/smoke_output"
VENV_PYTHON = REPO_ROOT / ".venv/bin/python"


def _run_snakemake(target: str) -> None:
    if not VENV_PYTHON.exists():
        pytest.skip("venv python is not available")
    if SMOKE_OUTPUT.exists():
        for path in SMOKE_OUTPUT.rglob("*"):
            if path.exists():
                path.chmod(0o644 if path.is_file() else 0o755)

    subprocess.run(
        [
            str(VENV_PYTHON),
            "-m",
            "snakemake",
            "--cores",
            "1",
            "--configfile",
            str(SMOKE_CONFIG),
            "--",
            target,
        ],
        cwd=REPO_ROOT,
        check=True,
    )


@pytest.fixture(scope="session")
def smoke_run() -> Path:
    if SMOKE_OUTPUT.exists():
        shutil.rmtree(SMOKE_OUTPUT)

    _run_snakemake("tests/tmp/smoke_output/qc/qc_report.json")
    return SMOKE_OUTPUT


def test_smoke_pipeline_reports_ok(smoke_run: Path) -> None:
    manifest_path = smoke_run / "provenance/run_manifest.json"
    qc_path = smoke_run / "qc/qc_report.json"

    assert manifest_path.exists(), "run_manifest.json must exist"
    assert qc_path.exists(), "qc_report.json must exist"

    qc_report = json.loads(qc_path.read_text(encoding="utf-8"))
    assert qc_report["ok"] is True

    dataset = pd.read_csv(smoke_run / "candidates/precursor_dataset.tsv", sep="\t")
    ranked = pd.read_csv(smoke_run / "scoring/ranked_candidates.tsv", sep="\t")

    assert len(dataset) > 0
    assert set(ranked["candidate_id"]).issubset(set(dataset["candidate_id"]))


def test_smoke_deterministic_candidate_order(smoke_run: Path) -> None:
    ranked_first = pd.read_csv(smoke_run / "scoring/ranked_candidates.tsv", sep="\t")

    _run_snakemake("tests/tmp/smoke_output/scoring/ranked_candidates.tsv")
    ranked_second = pd.read_csv(smoke_run / "scoring/ranked_candidates.tsv", sep="\t")

    assert ranked_first["candidate_id"].tolist() == ranked_second["candidate_id"].tolist()


def test_mapping_contract_behavior(smoke_run: Path) -> None:
    occurrences = pd.read_csv(smoke_run / "mapping/candidate_occurrences.tsv", sep="\t")

    assert len(occurrences) > 0
    assert set(["full", "internal_peptide"]).issubset(set(occurrences["orf_type"]))
    assert (occurrences["frame"].isin([0, 1, 2])).all()
