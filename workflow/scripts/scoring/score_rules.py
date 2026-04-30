"""
License: MIT
Author: Magnus Ohle
"""

import json
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import pandas as pd
from Bio.SeqUtils import ProtParamData
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from workflow.contracts.tsv import validate_rules_orf_scores_tsv
from workflow.scripts.scoring.common import load_orf_shard

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_KYTE_DOOLITTLE = ProtParamData.kd
_ORIENTATION_ORDER = {"leader_core": 0, "core_leader": 1}


@dataclass(frozen=True, slots=True)
class RuleSpec:
    name: str
    enabled: bool
    weight: float
    parameters: Mapping[str, object]


@dataclass(frozen=True, slots=True)
class RulePrediction:
    cleavage_position: int
    leader: str
    core: str
    score: float
    confidence: str
    reasons: tuple[str, ...]
    orientation: str


@dataclass(frozen=True, slots=True)
class RuleSet:
    rules: Mapping[str, RuleSpec]


class RuleEngine:
    def __init__(self, ruleset: RuleSet):
        self.ruleset = ruleset

    def _get_rule(self, name: str) -> RuleSpec | None:
        return self.ruleset.rules.get(name)

    def _best_acceptor(
        self, core: str, params: Mapping[str, object]
    ) -> tuple[int, float] | None:
        best_position: int | None = None
        best_weight: float | None = None
        allowed_positions = _get_int_list(params, "allowed_positions")
        residues = set(_get_str_list(params, "residues"))
        position_weights = _get_str_float_map(
            params, "position_weights", required=False
        )
        for pos in allowed_positions:
            idx = pos - 1
            if idx < len(core) and core[idx] in residues:
                weight = position_weights.get(str(pos), 1.0)
                if best_weight is None or weight > best_weight:
                    best_position = idx
                    best_weight = weight
        if best_position is None or best_weight is None:
            return None
        return best_position, best_weight

    def score_cleavage_site(
        self, sequence: str, position: int, orientation: str
    ) -> tuple[float, dict[str, float]]:
        if orientation == "leader_core":
            leader = sequence[:position]
            core = sequence[position:]
        else:
            core = sequence[:position]
            leader = sequence[position:]

        scores: dict[str, float] = {}

        rule = self._get_rule("core_start_residue")
        if rule is not None and rule.enabled and core:
            params = rule.parameters
            aa = core[0]
            hard_forbidden = set(
                _get_str_list(params, "hard_forbidden", required=False)
            )
            if aa in hard_forbidden:
                scores["core_start"] = rule.weight * _get_float(
                    params, "penalty_forbidden"
                )
            else:
                aa_scores = _get_str_float_map(params, "scores")
                if aa in aa_scores:
                    scores["core_start"] = rule.weight * aa_scores[aa]
                else:
                    scores["core_start"] = rule.weight * _get_float(
                        params, "penalty_other"
                    )

        rule = self._get_rule("ring_closure_residue")
        if rule is not None and rule.enabled:
            params = rule.parameters
            best = self._best_acceptor(core, params)
            if best is None:
                scores["ring_closure"] = rule.weight * _get_float(
                    params, "penalty_if_missing_in_allowed_window"
                )
            else:
                _, best_weight = best
                scores["ring_closure"] = rule.weight * best_weight

        rule = self._get_rule("core_length")
        if rule is not None and rule.enabled:
            params = rule.parameters
            core_len = len(core)
            if (
                _get_int(params, "optimal_min")
                <= core_len
                <= _get_int(params, "optimal_max")
            ):
                scores["core_length"] = rule.weight * _get_float(
                    params, "score_optimal"
                )
            elif _get_int(params, "min") <= core_len <= _get_int(params, "max"):
                scores["core_length"] = rule.weight * _get_float(
                    params, "score_acceptable"
                )
            else:
                scores["core_length"] = rule.weight * _get_float(
                    params, "penalty_outside"
                )

        rule = self._get_rule("leader_length")
        if rule is not None and rule.enabled:
            params = rule.parameters
            if _get_int(params, "min") <= len(leader) <= _get_int(params, "max"):
                scores["leader_length"] = rule.weight
            else:
                scores["leader_length"] = -rule.weight

        rule = self._get_rule("cleavage_motif")
        if rule is not None and rule.enabled and leader and core:
            params = rule.parameters
            motif = (
                leader[-1] + core[0]
                if orientation == "leader_core"
                else core[-1] + leader[0]
            )
            motifs = _get_str_float_map(params, "motifs")
            if motif in motifs:
                scores["cleavage_motif"] = rule.weight * motifs[motif] / 2.0

        rule = self._get_rule("leader_motifs")
        if (
            rule is not None
            and rule.enabled
            and len(leader) >= 3
            and orientation == "leader_core"
        ):
            motifs = _get_str_list(rule.parameters, "motifs")
            suffix = leader[-6:]
            if any(motif in suffix for motif in motifs):
                scores["leader_motif"] = rule.weight

        rule = self._get_rule("leader_penultimate_residue")
        if (
            rule is not None
            and rule.enabled
            and len(leader) >= 2
            and orientation == "leader_core"
        ):
            params = rule.parameters
            penultimate = leader[-2]
            preferred = _get_str_float_map(params, "preferred")
            allowed_rare = _get_str_float_map(params, "allowed_rare")
            if penultimate in preferred:
                scores["leader_penultimate"] = rule.weight * preferred[penultimate]
            elif penultimate in allowed_rare:
                scores["leader_penultimate"] = rule.weight * allowed_rare[penultimate]
            else:
                scores["leader_penultimate"] = rule.weight * _get_float(
                    params, "penalty_other"
                )

        rule = self._get_rule("leader_signature_motifs")
        if rule is not None and rule.enabled and leader:
            params = rule.parameters
            patterns = _get_str_float_map(params, "patterns")
            allow_regex = _get_bool(params, "allow_regex", default=False)
            best_match: float | None = None
            for pattern, weight in patterns.items():
                matched = (
                    bool(re.search(pattern, leader))
                    if allow_regex
                    else pattern in leader
                )
                if matched and (best_match is None or weight > best_match):
                    best_match = weight
            if best_match is not None:
                scores["leader_signature"] = rule.weight * best_match

        rule = self._get_rule("glycine_rich_core")
        if rule is not None and rule.enabled and core:
            min_ratio = _get_float(rule.parameters, "min_ratio")
            if core.count("G") / len(core) >= min_ratio:
                scores["glycine_rich"] = rule.weight

        rule = self._get_rule("hydrophobicity_transition")
        if rule is not None and rule.enabled:
            params = rule.parameters
            window_size = _get_int(
                params, "window_size", default=min(len(leader), len(core))
            )
            if orientation == "leader_core":
                leader_window = leader[-window_size:] if window_size else leader
                core_window = core[:window_size] if window_size else core
            else:
                leader_window = leader[:window_size] if window_size else leader
                core_window = core[-window_size:] if window_size else core
            if leader_window and core_window:
                leader_hydro = sum(
                    _KYTE_DOOLITTLE.get(aa, 0.0) for aa in leader_window
                ) / len(leader_window)
                core_hydro = sum(
                    _KYTE_DOOLITTLE.get(aa, 0.0) for aa in core_window
                ) / len(core_window)
                diff = core_hydro - leader_hydro
                if diff >= _get_float(params, "min_difference"):
                    scores["hydrophobicity"] = rule.weight * min(diff / 2.0, 1.5)

        rule = self._get_rule("charge_transition")
        if rule is not None and rule.enabled and leader and core:
            params = rule.parameters
            leader_charge = ProteinAnalysis(leader).charge_at_pH(7.0)
            core_charge = ProteinAnalysis(core).charge_at_pH(7.0)
            if _get_bool(params, "leader_more_charged", default=True):
                diff = leader_charge - core_charge
            else:
                diff = core_charge - leader_charge
            if diff >= _get_float(params, "min_difference"):
                scores["charge_transition"] = rule.weight * min(diff * 2.0, 1.0)

        rule = self._get_rule("tail_lock_residue")
        if rule is not None and rule.enabled:
            params = rule.parameters
            region_start = _get_int(params, "region_start")
            if len(core) > region_start:
                tail = core[region_start:]
                residues = set(_get_str_list(params, "residues"))
                required = _get_int(params, "require_at_least")
                if sum(aa in residues for aa in tail) >= required:
                    scores["tail_lock"] = rule.weight

        rule = self._get_rule("steric_lock_region")
        if rule is not None and rule.enabled and core:
            params = rule.parameters
            ring_rule = self._get_rule("ring_closure_residue")
            acceptor_position: int | None = None
            if ring_rule is not None and ring_rule.enabled:
                best = self._best_acceptor(core, ring_rule.parameters)
                if best is not None:
                    acceptor_position = best[0]
            if acceptor_position is not None:
                offsets = _get_mapping(params, "relative_to_acceptor")
                start = max(0, acceptor_position + _get_int(offsets, "start_offset"))
                end = min(
                    len(core) - 1, acceptor_position + _get_int(offsets, "end_offset")
                )
                if end >= start:
                    region = core[start : end + 1]
                    bulky = set(_get_str_list(params, "bulky_residues"))
                    if sum(aa in bulky for aa in region) >= _get_int(
                        params, "require_at_least"
                    ):
                        scores["steric_lock"] = rule.weight

        rule = self._get_rule("forbidden_core_patterns")
        if rule is not None and rule.enabled and core:
            params = rule.parameters
            penalty = rule.weight * _get_float(params, "penalty_per_match")
            patterns = _get_str_list(params, "patterns")
            if any(pattern in core for pattern in patterns):
                scores["forbidden_pattern"] = penalty

        return float(sum(scores.values())), scores


class CorePredictor:
    def __init__(self, engine: RuleEngine):
        self.engine = engine

    def predict(
        self,
        sequence: str,
        top_n: int,
        min_leader: int,
        allow_inverted: bool,
    ) -> RulePrediction:
        clean = sequence.strip().upper()
        min_core = _min_core_len(self.engine.ruleset)
        predictions: list[RulePrediction] = []
        orientations = ["leader_core"]
        if allow_inverted:
            orientations.append("core_leader")

        for orientation in orientations:
            for cleavage_position in _cleavage_positions(
                sequence_len=len(clean),
                orientation=orientation,
                min_leader=min_leader,
                min_core=min_core,
            ):
                score, breakdown = self.engine.score_cleavage_site(
                    clean,
                    cleavage_position,
                    orientation,
                )
                if orientation == "leader_core":
                    leader = clean[:cleavage_position]
                    core = clean[cleavage_position:]
                else:
                    core = clean[:cleavage_position]
                    leader = clean[cleavage_position:]
                predictions.append(
                    RulePrediction(
                        cleavage_position=cleavage_position,
                        leader=leader,
                        core=core,
                        score=score,
                        confidence=_confidence_label(score),
                        reasons=tuple(
                            f"{name}:{value:+.2f}"
                            for name, value in sorted(
                                breakdown.items(),
                                key=lambda item: (-abs(item[1]), item[0]),
                            )
                            if value != 0.0
                        ),
                        orientation=orientation,
                    )
                )

        if not predictions:
            return RulePrediction(
                cleavage_position=len(clean),
                leader=clean,
                core="",
                score=float("-inf"),
                confidence="low",
                reasons=("no_valid_cleavage_site",),
                orientation="leader_core",
            )

        ranked = sorted(
            predictions,
            key=lambda item: (
                -item.score,
                item.cleavage_position,
                _ORIENTATION_ORDER[item.orientation],
                item.core,
                item.leader,
            ),
        )
        return ranked[:top_n][0]


def _mapping_root(payload: object) -> Mapping[str, object]:
    if not isinstance(payload, dict):
        raise ValueError("Rules JSON payload must be an object")
    return payload


def _get_mapping(
    mapping: Mapping[str, object], key: str, required: bool = True
) -> Mapping[str, object]:
    value = mapping.get(key)
    if value is None:
        if required:
            raise ValueError(f"Rules JSON is missing object '{key}'")
        return {}
    if not isinstance(value, dict):
        raise ValueError(f"Rules JSON key '{key}' must be an object")
    return value


def _get_str(mapping: Mapping[str, object], key: str) -> str:
    value = mapping.get(key)
    if not isinstance(value, str):
        raise ValueError(f"Rules JSON key '{key}' must be a string")
    return value


def _get_bool(
    mapping: Mapping[str, object], key: str, default: bool | None = None
) -> bool:
    value = mapping.get(key)
    if value is None:
        if default is None:
            raise ValueError(f"Rules JSON key '{key}' must be a boolean")
        return default
    if not isinstance(value, bool):
        raise ValueError(f"Rules JSON key '{key}' must be a boolean")
    return value


def _get_int(
    mapping: Mapping[str, object], key: str, default: int | None = None
) -> int:
    value = mapping.get(key)
    if value is None:
        if default is None:
            raise ValueError(f"Rules JSON key '{key}' must be an integer")
        return default
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"Rules JSON key '{key}' must be an integer")
    return value


def _get_float(
    mapping: Mapping[str, object], key: str, default: float | None = None
) -> float:
    value = mapping.get(key)
    if value is None:
        if default is None:
            raise ValueError(f"Rules JSON key '{key}' must be numeric")
        return default
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"Rules JSON key '{key}' must be numeric")
    return float(value)


def _get_str_list(
    mapping: Mapping[str, object], key: str, required: bool = True
) -> list[str]:
    value = mapping.get(key)
    if value is None:
        if required:
            raise ValueError(f"Rules JSON key '{key}' must be a list of strings")
        return []
    if not isinstance(value, list) or any(not isinstance(item, str) for item in value):
        raise ValueError(f"Rules JSON key '{key}' must be a list of strings")
    return value


def _get_int_list(
    mapping: Mapping[str, object], key: str, required: bool = True
) -> list[int]:
    value = mapping.get(key)
    if value is None:
        if required:
            raise ValueError(f"Rules JSON key '{key}' must be a list of integers")
        return []
    if not isinstance(value, list) or any(
        isinstance(item, bool) or not isinstance(item, int) for item in value
    ):
        raise ValueError(f"Rules JSON key '{key}' must be a list of integers")
    return value


def _get_str_float_map(
    mapping: Mapping[str, object], key: str, required: bool = True
) -> dict[str, float]:
    value = mapping.get(key)
    if value is None:
        if required:
            raise ValueError(
                f"Rules JSON key '{key}' must be an object of numeric values"
            )
        return {}
    if not isinstance(value, dict):
        raise ValueError(f"Rules JSON key '{key}' must be an object of numeric values")
    output: dict[str, float] = {}
    for item_key, item_value in value.items():
        if not isinstance(item_key, str):
            raise ValueError(f"Rules JSON key '{key}' must use string keys")
        if isinstance(item_value, bool) or not isinstance(item_value, (int, float)):
            raise ValueError(f"Rules JSON key '{key}' values must be numeric")
        output[item_key] = float(item_value)
    return output


def _min_core_len(ruleset: RuleSet) -> int:
    rule = ruleset.rules.get("core_length")
    if rule is None or not rule.enabled:
        return 10
    return _get_int(rule.parameters, "min")


def _cleavage_positions(
    sequence_len: int,
    orientation: str,
    min_leader: int,
    min_core: int,
) -> range:
    if orientation == "leader_core":
        start = min_leader
        end = sequence_len - min_core
    else:
        start = min_core
        end = sequence_len - min_leader
    if end < start:
        return range(0)
    return range(start, end + 1)


def _confidence_label(score: float) -> str:
    if score >= 8.0:
        return "high"
    if score >= 5.0:
        return "medium"
    return "low"


def _load_ruleset(rules_json: Path) -> RuleSet:
    payload = _mapping_root(json.loads(rules_json.read_text(encoding="utf-8")))
    raw_rules = _get_mapping(payload, "rules")
    rules: dict[str, RuleSpec] = {}
    for name in sorted(raw_rules):
        raw_rule = _get_mapping(raw_rules, name)
        rules[name] = RuleSpec(
            name=_get_str(raw_rule, "name"),
            enabled=_get_bool(raw_rule, "enabled"),
            weight=_get_float(raw_rule, "weight"),
            parameters=_get_mapping(raw_rule, "parameters"),
        )
    return RuleSet(rules=rules)


def score_rules_orfs(
    orfs_tsv: Path,
    genome_id: str,
    out_tsv: Path,
    rules_json: Path,
    top_n_predictions: int,
    allow_inverted: bool,
    min_leader_aa: int,
) -> None:
    if top_n_predictions < 1:
        raise ValueError("top_n_predictions must be >= 1")
    predictor = CorePredictor(RuleEngine(_load_ruleset(rules_json)))
    orfs = load_orf_shard(orfs_tsv=orfs_tsv, genome_id=genome_id)

    rows: list[dict[str, object]] = []
    for row in orfs.itertuples(index=False):
        peptide_seq = str(row.peptide_seq)
        prediction = predictor.predict(
            sequence=peptide_seq,
            top_n=top_n_predictions,
            min_leader=int(min_leader_aa),
            allow_inverted=bool(allow_inverted),
        )
        rows.append(
            {
                "orf_id": str(row.orf_id),
                "genome_id": str(row.genome_id),
                "contig_id": str(row.contig_id),
                "strand": str(row.strand),
                "frame": int(row.frame),
                "nt_start_orf": int(row.nt_start_orf),
                "nt_end_orf": int(row.nt_end_orf),
                "peptide_seq": peptide_seq,
                "rule_score": float(prediction.score),
                "predicted_core_seq": prediction.core,
                "predicted_leader_seq": prediction.leader,
                "predicted_core_len": len(prediction.core),
                "predicted_leader_len": len(prediction.leader),
                "predicted_cleavage_position": int(prediction.cleavage_position),
                "predicted_orientation": prediction.orientation,
                "rule_confidence": prediction.confidence,
                "rule_reasons": ";".join(prediction.reasons),
            }
        )

    out_df = pd.DataFrame(rows).sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    validate_rules_orf_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


_snakemake_obj = globals().get("snakemake")
if _snakemake_obj is not None:
    log_entries = getattr(_snakemake_obj, "log", [])
    if log_entries:
        sys.stderr = sys.stdout = open(str(log_entries[0]), "w", encoding="utf-8")
    score_rules_orfs(
        orfs_tsv=Path(str(getattr(getattr(_snakemake_obj, "input"), "orfs_tsv"))),
        genome_id=str(getattr(getattr(_snakemake_obj, "wildcards"), "genome_id")),
        out_tsv=Path(str(getattr(getattr(_snakemake_obj, "output"), "tsv"))),
        rules_json=Path(str(getattr(getattr(_snakemake_obj, "input"), "rules_json"))),
        top_n_predictions=int(
            getattr(getattr(_snakemake_obj, "params"), "top_n_predictions")
        ),
        allow_inverted=bool(
            getattr(getattr(_snakemake_obj, "params"), "allow_inverted")
        ),
        min_leader_aa=int(getattr(getattr(_snakemake_obj, "params"), "min_leader_aa")),
    )
