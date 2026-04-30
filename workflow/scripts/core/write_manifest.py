"""
License: MIT
Author: Magnus Ohle
"""

import datetime as dt
import glob
import hashlib
import importlib.metadata
import json
import platform
import subprocess
import sys
import uuid
from pathlib import Path
from typing import Any

import yaml
from workflow.contracts.json_contracts import validate_run_manifest

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
        output = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip()
        return output or None
    except Exception:
        return None


def _snakemake_version() -> str | None:
    try:
        import snakemake as smk

        version = getattr(smk, "__version__", "")
        if version:
            return str(version)
    except ModuleNotFoundError:
        pass
    except Exception as exc:
        return f"error:{type(exc).__name__}"
    try:
        output = subprocess.check_output(["snakemake", "--version"], text=True).strip()
        if output:
            return output
    except FileNotFoundError:
        return "missing"
    except Exception as exc:
        return f"error:{type(exc).__name__}"
    return "unknown"


def _package_version(distribution: str, module_name: str) -> str:
    try:
        return str(importlib.metadata.version(str(distribution)))
    except importlib.metadata.PackageNotFoundError:
        pass
    except Exception as exc:
        return f"error:{type(exc).__name__}"

    try:
        module = __import__(str(module_name))
    except ModuleNotFoundError:
        return "missing"
    except Exception as exc:
        return f"error:{type(exc).__name__}"
    return str(getattr(module, "__version__", "unknown"))


def _software_versions(config: dict[str, Any]) -> dict[str, str]:
    versions = {
        "python": platform.python_version(),
    }
    snakemake_version = _snakemake_version()
    versions["snakemake"] = snakemake_version or "unknown"

    embeddings_cfg = config.get("embeddings", {})
    if isinstance(embeddings_cfg, dict) and embeddings_cfg.get("enabled"):
        versions["torch"] = _package_version("torch", "torch")
        versions["transformers"] = _package_version("transformers", "transformers")
        versions["huggingface_hub"] = _package_version(
            "huggingface-hub",
            "huggingface_hub",
        )
        for dep in ["torch", "transformers", "huggingface_hub"]:
            value = str(versions[dep])
            if value == "missing" or value.startswith("error:"):
                raise ValueError(
                    "Embeddings are enabled but dependency version could not be resolved: "
                    f"{dep}={value}"
                )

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
