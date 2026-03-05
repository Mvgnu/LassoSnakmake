
import argparse
import copy
from pathlib import Path
from typing import Any

from Bio.Data import CodonTable
import yaml


TYPE_MAP = {
    "dict": dict,
    "list": list,
    "str": str,
    "int": int,
    "float": float,
    "bool": bool,
    "null": type(None),
}


def _type_error(path: str, expected: Any, got: Any) -> ValueError:
    return ValueError(f"Config key '{path}' expects {expected}, got {type(got).__name__}")


def _validate(value: Any, schema: dict[str, Any], path: str) -> Any:
    if value is None and "default" in schema:
        value = copy.deepcopy(schema["default"])

    schema_type = schema.get("type")
    if isinstance(schema_type, list):
        allowed = tuple(TYPE_MAP[name] for name in schema_type)
        if not isinstance(value, allowed):
            raise _type_error(path, schema_type, value)
    elif isinstance(schema_type, str):
        if schema_type not in TYPE_MAP:
            raise ValueError(f"Unsupported schema type '{schema_type}' at '{path}'")
        if not isinstance(value, TYPE_MAP[schema_type]):
            raise _type_error(path, schema_type, value)

    if "enum" in schema and value not in schema["enum"]:
        raise ValueError(f"Config key '{path}' must be one of {schema['enum']}, got {value}")

    if isinstance(value, (int, float)):
        minimum = schema.get("minimum")
        if minimum is not None and value < minimum:
            raise ValueError(f"Config key '{path}' must be >= {minimum}, got {value}")

    if isinstance(value, dict):
        properties = schema.get("properties", {})
        out: dict[str, Any] = {}
        for key, key_schema in properties.items():
            key_path = f"{path}.{key}" if path else key
            if key in value:
                out[key] = _validate(value[key], key_schema, key_path)
            elif "default" in key_schema:
                out[key] = _validate(copy.deepcopy(key_schema["default"]), key_schema, key_path)
        for key, raw in value.items():
            if key not in properties:
                out[key] = raw
        return out

    if isinstance(value, list):
        item_schema = schema.get("items")
        if not item_schema:
            return value
        return [_validate(item, item_schema, f"{path}[{idx}]") for idx, item in enumerate(value)]

    return value


def normalize_config(raw: dict[str, Any], schema: dict[str, Any]) -> dict[str, Any]:
    if schema.get("type") != "dict":
        raise ValueError("Top-level schema must be type=dict")
    normalized = _validate(raw, schema, "")
    _validate_domain_dependencies(normalized)
    return normalized


def _enabled(config: dict[str, Any], domain: str, default: bool = False) -> bool:
    section = config.get(domain, {})
    if isinstance(section, dict):
        return bool(section.get("enabled", default))
    if isinstance(section, bool):
        return section
    return default


def _validate_domain_dependencies(config: dict[str, Any]) -> None:
    genetic_table = int(config.get("genetic_table", 11))
    try:
        CodonTable.unambiguous_dna_by_id[genetic_table]
    except KeyError as exc:
        raise ValueError(
            f"Invalid config: unsupported 'genetic_table' value {genetic_table}"
        ) from exc

    required_if_enabled = {
        "genome_ingest": ["orf_harvesting", "dataset", "peptide_mapping", "conservation", "evaluation_holdout", "codon_usage"],
        "orf_harvesting": ["dataset", "peptide_mapping", "probe_validation", "evaluation_holdout"],
        "dataset": ["ranking", "embeddings", "scoring", "qc_validation"],
        "ranking": ["reporting", "qc_validation"],
    }

    for prerequisite, dependents in required_if_enabled.items():
        prereq_enabled = _enabled(config, prerequisite, default=False)
        for dependent in dependents:
            if _enabled(config, dependent, default=False) and not prereq_enabled:
                raise ValueError(
                    f"Invalid config: '{dependent}.enabled' requires '{prerequisite}.enabled=true'"
                )

    if _enabled(config, "conservation", default=False) and not _enabled(
        config, "peptide_mapping", default=False
    ):
        raise ValueError(
            "Invalid config: 'conservation.enabled' requires 'peptide_mapping.enabled=true'"
        )
    conservation_cfg = config.get("conservation", {})
    if isinstance(conservation_cfg, dict) and bool(conservation_cfg.get("frameaware_enabled", False)):
        if not _enabled(config, "conservation", default=False):
            raise ValueError(
                "Invalid config: 'conservation.frameaware_enabled=true' requires 'conservation.enabled=true'"
            )
    if isinstance(conservation_cfg, dict):
        shuffle_mode = str(conservation_cfg.get("shuffle_mode", "within_aa_permutation"))
        if _enabled(config, "conservation", default=False) and shuffle_mode == "weighted_synonymous_replacement":
            if not _enabled(config, "codon_usage", default=False):
                raise ValueError(
                    "Invalid config: 'conservation.shuffle_mode=weighted_synonymous_replacement' requires 'codon_usage.enabled=true'"
                )
        if _enabled(config, "conservation", default=False):
            candidate_source = str(
                conservation_cfg.get("candidate_source", "ranking")
            ).strip()
            if candidate_source == "ranking":
                if not _enabled(config, "ranking", default=False):
                    raise ValueError(
                        "Invalid config: 'conservation.candidate_source=ranking' requires 'ranking.enabled=true'"
                    )
            elif candidate_source == "esm_scores":
                scoring_cfg = config.get("scoring", {})
                scoring_enabled = (
                    isinstance(scoring_cfg, dict)
                    and bool(scoring_cfg.get("enabled", True))
                )
                esm_enabled = (
                    isinstance(scoring_cfg, dict)
                    and bool(scoring_cfg.get("esm_enabled", False))
                )
                if not scoring_enabled or not esm_enabled:
                    raise ValueError(
                        "Invalid config: 'conservation.candidate_source=esm_scores' requires "
                        "'scoring.enabled=true' and 'scoring.esm_enabled=true'"
                    )
            else:
                raise ValueError(
                    "Invalid config: unsupported 'conservation.candidate_source' value "
                    f"'{candidate_source}'"
                )

    peptide_cfg = config.get("peptide_mapping", {})
    if isinstance(peptide_cfg, dict) and bool(peptide_cfg.get("enabled", False)):
        source = str(peptide_cfg.get("source", "dataset"))
        if source == "dataset" and not _enabled(config, "dataset", default=False):
            raise ValueError(
                "Invalid config: 'peptide_mapping.source=dataset' requires 'dataset.enabled=true'"
            )
        if source == "query":
            query_tsv = peptide_cfg.get("query_tsv")
            if query_tsv is None or str(query_tsv).strip() == "":
                raise ValueError(
                    "Invalid config: 'peptide_mapping.source=query' requires non-empty 'peptide_mapping.query_tsv'"
                )

    scoring_cfg = config.get("scoring", {})
    if isinstance(scoring_cfg, dict):
        scoring_enabled = bool(scoring_cfg.get("enabled", True))
        hmm_enabled = bool(scoring_cfg.get("hmm_enabled", False))
        hmm_mode = str(scoring_cfg.get("hmm_profile_mode", "provided"))
        if scoring_enabled and hmm_enabled:
            if hmm_mode == "provided":
                hmm_profile = scoring_cfg.get("hmm_profile")
                if hmm_profile is None or str(hmm_profile).strip() == "":
                    raise ValueError(
                        "Invalid config: 'scoring.hmm_profile_mode=provided' requires non-empty 'scoring.hmm_profile'"
                    )
            elif hmm_mode == "build_from_fasta":
                hmm_build_faa = scoring_cfg.get("hmm_build_faa")
                if hmm_build_faa is None or str(hmm_build_faa).strip() == "":
                    raise ValueError(
                        "Invalid config: 'scoring.hmm_profile_mode=build_from_fasta' requires non-empty 'scoring.hmm_build_faa'"
                    )
            elif hmm_mode == "build_from_dataset":
                if not _enabled(config, "dataset", default=False):
                    raise ValueError(
                        "Invalid config: 'scoring.hmm_profile_mode=build_from_dataset' requires 'dataset.enabled=true'"
                    )
            else:
                raise ValueError(
                    "Invalid config: unsupported 'scoring.hmm_profile_mode' value "
                    f"'{hmm_mode}'"
                )

        if bool(scoring_cfg.get("esm_enabled", False)) and not _enabled(
            config, "embeddings", default=False
        ):
            raise ValueError(
                "Invalid config: 'scoring.esm_enabled=true' requires 'embeddings.enabled=true'"
            )
        if scoring_enabled and bool(scoring_cfg.get("esm_enabled", False)):
            esm_similarity_mode = str(
                scoring_cfg.get("esm_similarity_mode", "candidate_reference")
            ).strip()
            if esm_similarity_mode == "orf_retrieval":
                if not _enabled(config, "orf_harvesting", default=False):
                    raise ValueError(
                        "Invalid config: 'scoring.esm_similarity_mode=orf_retrieval' "
                        "requires 'orf_harvesting.enabled=true'"
                    )
            elif esm_similarity_mode != "candidate_reference":
                raise ValueError(
                    "Invalid config: unsupported 'scoring.esm_similarity_mode' value "
                    f"'{esm_similarity_mode}'"
                )

            esm_mode = str(
                scoring_cfg.get("esm_reference_mode", "dataset_reference")
            ).strip()
            if esm_similarity_mode == "candidate_reference":
                if esm_mode == "dataset_reference":
                    if not _enabled(config, "dataset", default=False):
                        raise ValueError(
                            "Invalid config: 'scoring.esm_reference_mode=dataset_reference' requires 'dataset.enabled=true'"
                        )
                elif esm_mode == "external":
                    ref_pt = scoring_cfg.get("esm_reference_pt")
                    ref_ids = scoring_cfg.get("esm_reference_ids")
                    if ref_pt is None or str(ref_pt).strip() == "":
                        raise ValueError(
                            "Invalid config: 'scoring.esm_reference_mode=external' requires non-empty 'scoring.esm_reference_pt'"
                        )
                    if ref_ids is None or str(ref_ids).strip() == "":
                        raise ValueError(
                            "Invalid config: 'scoring.esm_reference_mode=external' requires non-empty 'scoring.esm_reference_ids'"
                        )
                else:
                    raise ValueError(
                        "Invalid config: unsupported 'scoring.esm_reference_mode' value "
                        f"'{esm_mode}'"
                    )

    probe_cfg = config.get("probe_validation", {})
    if isinstance(probe_cfg, dict) and bool(probe_cfg.get("enabled", False)):
        source = str(probe_cfg.get("positive_source", "dataset"))
        if source == "dataset" and not _enabled(config, "dataset", default=False):
            raise ValueError(
                "Invalid config: 'probe_validation.positive_source=dataset' requires 'dataset.enabled=true'"
            )
        if source == "fasta":
            positive_faa = probe_cfg.get("positive_faa")
            if positive_faa is None or str(positive_faa).strip() == "":
                raise ValueError(
                    "Invalid config: 'probe_validation.positive_source=fasta' requires non-empty 'probe_validation.positive_faa'"
                )

    dataset_cfg = config.get("dataset", {})
    if isinstance(dataset_cfg, dict):
        nterm_min = int(dataset_cfg.get("nterm_extension_min_aa", 0))
        nterm_max = int(dataset_cfg.get("nterm_extension_max_aa", 0))
        cterm_min = int(dataset_cfg.get("cterm_extension_min_aa", 0))
        cterm_max = int(dataset_cfg.get("cterm_extension_max_aa", 0))
        if nterm_min > nterm_max:
            raise ValueError(
                "Invalid config: 'dataset.nterm_extension_min_aa' must be <= 'dataset.nterm_extension_max_aa'"
            )
        if cterm_min > cterm_max:
            raise ValueError(
                "Invalid config: 'dataset.cterm_extension_min_aa' must be <= 'dataset.cterm_extension_max_aa'"
            )

    eval_cfg = config.get("evaluation_holdout", {})
    if isinstance(eval_cfg, dict) and bool(eval_cfg.get("enabled", False)):
        truth_source = str(eval_cfg.get("truth_source", "validated_faa"))
        search_scope = str(eval_cfg.get("search_scope", "oracle_window"))
        top_k_candidates = int(eval_cfg.get("top_k_candidates", 10))
        if top_k_candidates < 1:
            raise ValueError(
                "Invalid config: 'evaluation_holdout.top_k_candidates' must be >= 1"
            )
        if truth_source == "validated_faa":
            validated_faa = eval_cfg.get("validated_faa")
            if validated_faa is None or str(validated_faa).strip() == "":
                raise ValueError(
                    "Invalid config: 'evaluation_holdout.truth_source=validated_faa' requires non-empty 'evaluation_holdout.validated_faa'"
                )
        elif truth_source == "dataset":
            if not _enabled(config, "dataset", default=False):
                raise ValueError(
                    "Invalid config: 'evaluation_holdout.truth_source=dataset' requires 'dataset.enabled=true'"
                )
        else:
            raise ValueError(
                "Invalid config: unsupported 'evaluation_holdout.truth_source' value "
                f"'{truth_source}'"
            )

    codon_cfg = config.get("codon_usage", {})
    if isinstance(codon_cfg, dict):
        if _enabled(config, "codon_usage", default=False):
            basis = str(conservation_cfg.get("codon_usage_basis", "cds")) if isinstance(conservation_cfg, dict) else "cds"
            if basis == "six_frame_highconf" and not _enabled(config, "orf_harvesting", default=False):
                raise ValueError(
                    "Invalid config: codon usage basis 'six_frame_highconf' requires 'orf_harvesting.enabled=true'"
                )

    genotyping_cfg = config.get("genotyping", {})
    if isinstance(genotyping_cfg, dict) and bool(genotyping_cfg.get("enabled", False)):
        for key in ["samples_tsv", "reference_fna"]:
            value = genotyping_cfg.get(key)
            if value is None or str(value).strip() == "":
                raise ValueError(
                    f"Invalid config: 'genotyping.enabled=true' requires non-empty 'genotyping.{key}'"
                )
        mixed_min = float(genotyping_cfg.get("mixed_af_min", 0.0))
        mixed_max = float(genotyping_cfg.get("mixed_af_max", 0.0))
        fixed_min = float(genotyping_cfg.get("fixed_af_min", 0.0))
        if mixed_min > mixed_max:
            raise ValueError(
                "Invalid config: 'genotyping.mixed_af_min' must be <= 'genotyping.mixed_af_max'"
            )
        if not (mixed_max <= fixed_min <= 1.0):
            raise ValueError(
                "Invalid config: expected 'genotyping.mixed_af_max <= genotyping.fixed_af_min <= 1.0'"
            )
        mode = str(genotyping_cfg.get("mode", "variants_only")).strip()
        mode_values = {
            "variants_only",
            "consensus_maps",
            "emit_consensus_contigs",
            "emit_consensus_gbk",
            "full",
        }
        if mode not in mode_values:
            raise ValueError(
                "Invalid config: unsupported 'genotyping.mode' value "
                f"'{mode}'"
            )
        consensus_cfg = genotyping_cfg.get("consensus", {})
        if isinstance(consensus_cfg, dict):
            base_policy = str(consensus_cfg.get("base_policy", "strict")).strip()
            indel_policy = str(consensus_cfg.get("indel_policy", "strict")).strip()
            if base_policy not in {"strict", "majority", "iupac", "N"}:
                raise ValueError(
                    "Invalid config: unsupported 'genotyping.consensus.base_policy' "
                    f"value '{base_policy}'"
                )
            if indel_policy not in {"strict", "majority", "mask"}:
                raise ValueError(
                    "Invalid config: unsupported 'genotyping.consensus.indel_policy' "
                    f"value '{indel_policy}'"
                )
        if mode in {"emit_consensus_gbk", "full"}:
            reference_gbk = genotyping_cfg.get("reference_gbk")
            if reference_gbk is None or str(reference_gbk).strip() == "":
                raise ValueError(
                    "Invalid config: genotyping mode requiring consensus_gbk expects non-empty 'genotyping.reference_gbk'"
                )
        effects_cfg = genotyping_cfg.get("effects", {})
        if isinstance(effects_cfg, dict) and bool(effects_cfg.get("enabled", False)):
            if not _enabled(config, "genome_ingest", default=False):
                raise ValueError(
                    "Invalid config: 'genotyping.effects.enabled=true' requires 'genome_ingest.enabled=true'"
                )
        if mode == "full" and not _enabled(config, "genome_ingest", default=False):
            raise ValueError(
                "Invalid config: 'genotyping.mode=full' requires 'genome_ingest.enabled=true'"
            )

    baseline_cfg = config.get("genotyping_baseline", {})
    if isinstance(baseline_cfg, dict) and bool(baseline_cfg.get("enabled", False)):
        for key in ["samples_tsv", "reference_fna"]:
            value = baseline_cfg.get(key)
            if value is None or str(value).strip() == "":
                raise ValueError(
                    "Invalid config: 'genotyping_baseline.enabled=true' requires "
                    f"non-empty 'genotyping_baseline.{key}'"
                )
        mixed_min = float(baseline_cfg.get("mixed_af_min", 0.0))
        mixed_max = float(baseline_cfg.get("mixed_af_max", 0.0))
        fixed_min = float(baseline_cfg.get("fixed_af_min", 0.0))
        if mixed_min > mixed_max:
            raise ValueError(
                "Invalid config: 'genotyping_baseline.mixed_af_min' must be <= "
                "'genotyping_baseline.mixed_af_max'"
            )
        if not (mixed_max <= fixed_min <= 1.0):
            raise ValueError(
                "Invalid config: expected "
                "'genotyping_baseline.mixed_af_max <= genotyping_baseline.fixed_af_min <= 1.0'"
            )
        baseline_snpeff_cfg = baseline_cfg.get("snpeff", {})
        if isinstance(baseline_snpeff_cfg, dict) and bool(
            baseline_snpeff_cfg.get("enabled", False)
        ):
            reference_gbk = baseline_cfg.get("reference_gbk")
            if reference_gbk is None or str(reference_gbk).strip() == "":
                raise ValueError(
                    "Invalid config: 'genotyping_baseline.snpeff.enabled=true' requires non-empty "
                    "'genotyping_baseline.reference_gbk'"
                )

    bench_cfg = config.get("genotyping_bench", {})
    if isinstance(bench_cfg, dict) and bool(bench_cfg.get("enabled", False)):
        if not _enabled(config, "genotyping", default=False):
            raise ValueError(
                "Invalid config: 'genotyping_bench.enabled=true' requires 'genotyping.enabled=true'"
            )
        if not _enabled(config, "genotyping_baseline", default=False):
            raise ValueError(
                "Invalid config: 'genotyping_bench.enabled=true' requires "
                "'genotyping_baseline.enabled=true'"
            )


def _load_yaml(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def main_cli() -> None:
    parser = argparse.ArgumentParser(description="Validate and normalize pipeline config")
    parser.add_argument("--config", required=True)
    parser.add_argument("--schema", required=True)
    parser.add_argument("--output", required=False)
    args = parser.parse_args()

    raw = _load_yaml(Path(args.config))
    schema = _load_yaml(Path(args.schema))
    normalized = normalize_config(raw, schema)

    if args.output:
        output_path = Path(args.output)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("w", encoding="utf-8") as handle:
            yaml.safe_dump(normalized, handle, sort_keys=True)


if "snakemake" in globals():
    schema = _load_yaml(Path(snakemake.params.schema))
    raw_config = dict(snakemake.params.config_obj)
    normalized = normalize_config(raw_config, schema)

    output_path = Path(snakemake.output.normalized)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(normalized, handle, sort_keys=True)
elif __name__ == "__main__":
    main_cli()
