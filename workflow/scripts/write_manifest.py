
import datetime as dt
import glob
import hashlib
import json
import platform
import subprocess
import sys
import uuid
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import validate_run_manifest


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_yaml(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def _git_commit() -> str | None:
    try:
        output = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
        return output or None
    except Exception:
        return None


def _snakemake_version() -> str | None:
    try:
        import snakemake as smk

        version = getattr(smk, "__version__", "")
        if version:
            return str(version)
    except Exception:
        pass
    try:
        output = subprocess.check_output(["snakemake", "--version"], text=True).strip()
        if output:
            return output
    except Exception:
        pass
    return None


def _software_versions(config: dict[str, Any]) -> dict[str, str]:
    versions = {
        "python": platform.python_version(),
    }
    snakemake_version = _snakemake_version()
    versions["snakemake"] = snakemake_version or "unavailable"

    embeddings_cfg = config.get("embeddings", {})
    if isinstance(embeddings_cfg, dict) and embeddings_cfg.get("enabled"):
        try:
            import torch

            versions["torch"] = torch.__version__
        except Exception:
            versions["torch"] = "unavailable"
        try:
            import esm

            versions["esm"] = getattr(esm, "__version__", "unknown")
        except Exception:
            versions["esm"] = "unavailable"

    return versions


def _enabled_domains(config: dict[str, Any]) -> dict[str, bool]:
    enabled: dict[str, bool] = {}
    for key, value in config.items():
        if isinstance(value, dict) and "enabled" in value:
            enabled[key] = bool(value.get("enabled"))
    return enabled


def _expand_inputs(globs_or_paths: list[str]) -> list[str]:
    files: list[str] = []
    for token in globs_or_paths:
        matched = sorted(glob.glob(token))
        if matched:
            files.extend(matched)
        elif Path(token).exists():
            files.append(token)
    return sorted(set(files))


def main(snakemake: Any) -> None:
    normalized_path = Path(snakemake.input.normalized)
    manifest_path = Path(snakemake.output.manifest)

    config = _load_yaml(normalized_path)
    normalized_text = normalized_path.read_text(encoding="utf-8")
    config_sha256 = hashlib.sha256(normalized_text.encode("utf-8")).hexdigest()

    run_id = f"run_{dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')}_{uuid.uuid4().hex[:8]}"

    input_tokens = list(snakemake.params.get("input_globs", []))
    inputs = _expand_inputs(input_tokens)
    input_checksums = {path: sha256_file(Path(path)) for path in inputs}

    manifest = {
        "run_id": run_id,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "git_commit": _git_commit(),
        "config_sha256": config_sha256,
        "config_normalized_path": str(normalized_path),
        "config_normalized": config,
        "enabled_domains": _enabled_domains(config),
        "input_checksums": input_checksums,
        "software_versions": _software_versions(config),
    }
    validate_run_manifest(manifest)

    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)


if "snakemake" in globals():
    main(snakemake)
