import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import yaml
from workflow.contracts.tsv import (
    validate_precursor_dataset_tsv,
    validate_rules_scores_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _rule_score(seq: str, profile: dict[str, Any]) -> float:
    clean = (seq or "").upper()
    if not clean:
        return 0.0
    cys_bonus = clean.count("C") * float(profile["cys_weight"])
    gly_bonus = clean.count("G") * float(profile["gly_weight"])
    len_bonus = min(len(clean), int(profile["length_cap_aa"])) / float(
        profile["length_divisor"]
    )
    motif_bonus = 0.0
    for motif, bonus in dict(profile.get("motif_bonus", {})).items():
        if str(motif).upper() in clean:
            motif_bonus += float(bonus)
    return round(cys_bonus + gly_bonus + len_bonus + motif_bonus, 6)


def _default_rules_profile() -> dict[str, Any]:
    return {
        "cys_weight": 0.5,
        "gly_weight": 0.2,
        "length_cap_aa": 120,
        "length_divisor": 60.0,
        "pass_threshold": 1.0,
        "min_len_aa": 0,
        "max_len_aa": None,
        "required_residues": [],
        "forbidden_motifs": [],
        "motif_bonus": {},
    }


def _read_rules_profile(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Rules profile path does not exist: {path}")
    payload = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".json":
        parsed = json.loads(payload)
    else:
        parsed = yaml.safe_load(payload)
    if parsed is None:
        return {}
    if not isinstance(parsed, dict):
        raise ValueError(f"Rules profile at {path} must be a mapping/dict")
    return parsed


def _merge_rules_profile(inline_profile: Any, profile_path: Any) -> dict[str, Any]:
    profile = _default_rules_profile()
    if profile_path is not None and str(profile_path).strip():
        disk_profile = _read_rules_profile(Path(str(profile_path)))
        profile.update(disk_profile)
    if isinstance(inline_profile, dict):
        profile.update(inline_profile)
    return profile


def _rule_failures(seq: str, profile: dict[str, Any]) -> list[str]:
    clean = (seq or "").upper()
    failures: list[str] = []
    min_len = int(profile.get("min_len_aa", 0))
    max_len_obj = profile.get("max_len_aa")
    max_len = int(max_len_obj) if max_len_obj is not None else None
    if len(clean) < min_len:
        failures.append("len_below_min")
    if max_len is not None and len(clean) > max_len:
        failures.append("len_above_max")

    for residue in [
        str(item).upper() for item in list(profile.get("required_residues", []))
    ]:
        if residue and residue not in clean:
            failures.append(f"missing_residue:{residue}")

    for motif in [
        str(item).upper() for item in list(profile.get("forbidden_motifs", []))
    ]:
        if motif and motif in clean:
            failures.append(f"forbidden_motif:{motif}")

    return failures


def score_rules(
    dataset_tsv: Path,
    out_tsv: Path,
    rules_profile: dict[str, Any] | None = None,
    rules_profile_path: str | None = None,
) -> None:
    dataset = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(dataset)
    profile = _merge_rules_profile(rules_profile, rules_profile_path)

    rows = []
    for row in dataset.sort_values(["candidate_id"], kind="mergesort").itertuples(
        index=False
    ):
        sequence = str(row.peptide_seq)
        score = _rule_score(sequence, profile)
        failures = _rule_failures(sequence, profile)
        pass_threshold = float(profile.get("pass_threshold", 1.0))
        if score < pass_threshold:
            failures.append("score_below_threshold")
        passed = bool(score >= pass_threshold and not failures)
        rows.append(
            {
                "candidate_id": str(row.candidate_id),
                "rule_score": score,
                "rule_failed_constraints": ";".join(sorted(failures))
                if failures
                else "",
                "rule_pass": passed,
            }
        )

    if rows:
        out_df = pd.DataFrame(rows).sort_values(["candidate_id"], kind="mergesort")
    else:
        out_df = pd.DataFrame(
            columns=[
                "candidate_id",
                "rule_score",
                "rule_failed_constraints",
                "rule_pass",
            ]
        )
    validate_rules_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    score_rules(
        Path(snakemake.input.dataset_tsv),
        Path(snakemake.output.tsv),
        rules_profile=dict(getattr(snakemake.params, "rules_profile", {}) or {}),
        rules_profile_path=getattr(snakemake.params, "rules_profile_path", None),
    )
