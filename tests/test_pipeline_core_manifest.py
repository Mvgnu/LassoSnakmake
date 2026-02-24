
import json
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
VENV_PYTHON = REPO_ROOT / ".venv/bin/python"


def _run_manifest(config_path: Path, target: str) -> None:
    if not VENV_PYTHON.exists():
        pytest.skip("venv python missing")
    subprocess.run(
        [
            str(VENV_PYTHON),
            "-m",
            "snakemake",
            "--cores",
            "1",
            "--configfile",
            str(config_path),
            "--",
            target,
        ],
        cwd=REPO_ROOT,
        check=True,
    )


def test_manifest_includes_query_tsv_checksum_and_domain_gates() -> None:
    config_path = REPO_ROOT / "tests/config.query.yaml"
    manifest_path = REPO_ROOT / "tests/tmp/query_output/provenance/run_manifest.json"

    _run_manifest(config_path, "tests/tmp/query_output/provenance/run_manifest.json")

    payload = json.loads(manifest_path.read_text(encoding="utf-8"))
    checksums = payload.get("input_checksums", {})

    assert "tests/fixtures/queries.tsv" in checksums
    assert payload.get("enabled_domains", {}).get("dataset") is False
    assert payload.get("enabled_domains", {}).get("peptide_mapping") is True
    assert isinstance(payload.get("config_normalized"), dict)
    assert payload["config_normalized"]["peptide_mapping"]["source"] == "query"
    assert "python" in payload.get("software_versions", {})
    assert "snakemake" in payload.get("software_versions", {})


def test_partial_target_still_materializes_manifest() -> None:
    config_path = REPO_ROOT / "tests/config.query.yaml"
    manifest_path = REPO_ROOT / "tests/tmp/query_output/provenance/run_manifest.json"

    _run_manifest(config_path, "tests/tmp/query_output/mapping/candidate_occurrences.tsv")
    assert manifest_path.exists()
