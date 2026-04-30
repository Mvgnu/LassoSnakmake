"""
License: MIT
Author: Magnus Ohle
"""

import argparse
import copy
from pathlib import Path
from typing import Any

import yaml
from Bio.Data import CodonTable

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
    return ValueError(
        f"Config key '{path}' expects {expected}, got {type(got).__name__}"
    )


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
        raise ValueError(
            f"Config key '{path}' must be one of {schema['enum']}, got {value}"
        )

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
                out[key] = _validate(
                    copy.deepcopy(key_schema["default"]), key_schema, key_path
                )
        for key, raw in value.items():
            if key not in properties:
                out[key] = raw
        return out

    if isinstance(value, list):
        item_schema = schema.get("items")
        if not item_schema:
            return value
        return [
            _validate(item, item_schema, f"{path}[{idx}]")
            for idx, item in enumerate(value)
        ]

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
        "genome_ingest": [
            "orf_harvesting",
            "dataset",
            "peptide_mapping",
            "conservation",
            "evaluation_holdout",
            "codon_usage",
        ],
        "orf_harvesting": [
            "dataset",
            "peptide_mapping",
            "probe_validation",
            "evaluation_holdout",
            "conservation",
        ],
        "dataset": ["embeddings", "qc_validation"],
        "scoring": ["ranking"],
        "ranking": ["reporting", "qc_validation"],
    }

    for prerequisite, dependents in required_if_enabled.items():
        prereq_enabled = _enabled(config, prerequisite, default=False)
        for dependent in dependents:
            if _enabled(config, dependent, default=False) and not prereq_enabled:
                raise ValueError(
                    f"Invalid config: '{dependent}.enabled' requires '{prerequisite}.enabled=true'"
                )

    conservation_cfg = config.get("conservation", {})
    if isinstance(conservation_cfg, dict) and bool(
        conservation_cfg.get("frameaware_enabled", False)
    ):
        if not _enabled(config, "conservation", default=False):
            raise ValueError(
                "Invalid config: 'conservation.frameaware_enabled=true' requires 'conservation.enabled=true'"
            )
    if isinstance(conservation_cfg, dict):
        shuffle_mode = str(
            conservation_cfg.get("shuffle_mode", "within_aa_permutation")
        )
        if (
            _enabled(config, "conservation", default=False)
            and shuffle_mode == "weighted_synonymous_replacement"
        ):
            if not _enabled(config, "codon_usage", default=False):
                raise ValueError(
                    "Invalid config: 'conservation.shuffle_mode=weighted_synonymous_replacement' requires 'codon_usage.enabled=true'"
                )
        if _enabled(config, "conservation", default=False):
            selection_source = str(
                conservation_cfg.get("selection_source", "ranking")
            ).strip()
            if selection_source == "ranking":
                if not _enabled(config, "ranking", default=False):
                    raise ValueError(
                        "Invalid config: 'conservation.selection_source=ranking' requires 'ranking.enabled=true'"
                    )
            elif selection_source == "esm_orf_scores":
                scoring_cfg = config.get("scoring", {})
                scoring_enabled = isinstance(scoring_cfg, dict) and bool(
                    scoring_cfg.get("enabled", True)
                )
                esm_enabled = isinstance(scoring_cfg, dict) and bool(
                    scoring_cfg.get("esm_enabled", False)
                )
                if not scoring_enabled or not esm_enabled:
                    raise ValueError(
                        "Invalid config: 'conservation.selection_source=esm_orf_scores' requires "
                        "'scoring.enabled=true' and 'scoring.esm_enabled=true'"
                    )
            else:
                raise ValueError(
                    "Invalid config: unsupported 'conservation.selection_source' value "
                    f"'{selection_source}'"
                )
            if bool(conservation_cfg.get("reference_family_baseline_enabled", False)):
                baseline_source = str(
                    conservation_cfg.get("reference_family_source", "dataset")
                ).strip()
                if baseline_source == "dataset":
                    if not _enabled(config, "dataset", default=False):
                        raise ValueError(
                            "Invalid config: 'conservation.reference_family_source=dataset' "
                            "requires 'dataset.enabled=true'"
                        )
                elif baseline_source == "validated_faa":
                    reference_family_faa = conservation_cfg.get("reference_family_faa")
                    if (
                        reference_family_faa is None
                        or str(reference_family_faa).strip() == ""
                    ):
                        raise ValueError(
                            "Invalid config: 'conservation.reference_family_source=validated_faa' "
                            "requires non-empty 'conservation.reference_family_faa'"
                        )
                else:
                    raise ValueError(
                        "Invalid config: unsupported 'conservation.reference_family_source' value "
                        f"'{baseline_source}'"
                    )
            if bool(
                conservation_cfg.get("reference_family_null_baseline_enabled", False)
            ):
                baseline_source = str(
                    conservation_cfg.get("reference_family_source", "dataset")
                ).strip()
                if baseline_source != "dataset":
                    raise ValueError(
                        "Invalid config: 'conservation.reference_family_null_baseline_enabled=true' "
                        "requires 'conservation.reference_family_source=dataset'"
                    )
                if not _enabled(config, "dataset", default=False):
                    raise ValueError(
                        "Invalid config: 'conservation.reference_family_null_baseline_enabled=true' "
                        "requires 'dataset.enabled=true'"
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

    orf_cfg = config.get("orf_harvesting", {})
    if isinstance(orf_cfg, dict):
        recurrence_blast_cfg = orf_cfg.get("recurrence_blast", {})
        if isinstance(recurrence_blast_cfg, dict) and bool(
            recurrence_blast_cfg.get("enabled", False)
        ):
            email = recurrence_blast_cfg.get("email")
            if email is None or str(email).strip() == "":
                raise ValueError(
                    "Invalid config: 'orf_harvesting.recurrence_blast.enabled=true' "
                    "requires non-empty 'orf_harvesting.recurrence_blast.email'"
                )
            tool = recurrence_blast_cfg.get("tool")
            if tool is None or str(tool).strip() == "":
                raise ValueError(
                    "Invalid config: 'orf_harvesting.recurrence_blast.enabled=true' "
                    "requires non-empty 'orf_harvesting.recurrence_blast.tool'"
                )
            fraction = float(
                recurrence_blast_cfg.get("containment_identity_fraction", 0.8)
            )
            if fraction <= 0.0 or fraction > 1.0:
                raise ValueError(
                    "Invalid config: 'orf_harvesting.recurrence_blast.containment_identity_fraction' "
                    "must be > 0 and <= 1"
                )

    scoring_cfg = config.get("scoring", {})
    if isinstance(scoring_cfg, dict):
        scoring_enabled = bool(scoring_cfg.get("enabled", True))
        hmm_enabled = bool(scoring_cfg.get("hmm_enabled", False))
        blast_enabled = bool(scoring_cfg.get("blast_enabled", False))
        rules_enabled = bool(scoring_cfg.get("rules_enabled", False))
        reference_source = str(scoring_cfg.get("reference_source", "dataset")).strip()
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

        if scoring_enabled and bool(scoring_cfg.get("esm_enabled", False)):
            if not _enabled(config, "orf_harvesting", default=False):
                raise ValueError(
                    "Invalid config: 'scoring.esm_enabled=true' requires 'orf_harvesting.enabled=true'"
                )
            if reference_source == "dataset":
                if not _enabled(config, "dataset", default=False):
                    raise ValueError(
                        "Invalid config: 'scoring.reference_source=dataset' requires 'dataset.enabled=true'"
                    )
                if not _enabled(config, "embeddings", default=False):
                    raise ValueError(
                        "Invalid config: 'scoring.reference_source=dataset' requires 'embeddings.enabled=true'"
                    )
            elif reference_source == "validated_faa":
                ref_pt = scoring_cfg.get("esm_reference_pt")
                ref_ids = scoring_cfg.get("esm_reference_ids")
                if ref_pt is None or str(ref_pt).strip() == "":
                    raise ValueError(
                        "Invalid config: 'scoring.reference_source=validated_faa' requires non-empty 'scoring.esm_reference_pt'"
                    )
                if ref_ids is None or str(ref_ids).strip() == "":
                    raise ValueError(
                        "Invalid config: 'scoring.reference_source=validated_faa' requires non-empty 'scoring.esm_reference_ids'"
                    )
            else:
                raise ValueError(
                    "Invalid config: unsupported 'scoring.reference_source' value "
                    f"'{reference_source}'"
                )

        if scoring_enabled and rules_enabled:
            if not _enabled(config, "orf_harvesting", default=False):
                raise ValueError(
                    "Invalid config: 'scoring.rules_enabled=true' requires 'orf_harvesting.enabled=true'"
                )
            rules_json = scoring_cfg.get("rules_json")
            if rules_json is None or str(rules_json).strip() == "":
                raise ValueError(
                    "Invalid config: 'scoring.rules_enabled=true' requires non-empty 'scoring.rules_json'"
                )

        if scoring_enabled and blast_enabled:
            if not _enabled(config, "orf_harvesting", default=False):
                raise ValueError(
                    "Invalid config: 'scoring.blast_enabled=true' requires 'orf_harvesting.enabled=true'"
                )
            if reference_source == "dataset":
                if not _enabled(config, "dataset", default=False):
                    raise ValueError(
                        "Invalid config: 'scoring.reference_source=dataset' requires 'dataset.enabled=true'"
                    )
            elif reference_source == "validated_faa":
                reference_faa = scoring_cfg.get("reference_faa")
                if reference_faa is None or str(reference_faa).strip() == "":
                    raise ValueError(
                        "Invalid config: 'scoring.blast_enabled=true' with "
                        "'scoring.reference_source=validated_faa' requires non-empty "
                        "'scoring.reference_faa'"
                    )
            else:
                raise ValueError(
                    "Invalid config: unsupported 'scoring.reference_source' value "
                    f"'{reference_source}'"
                )

    cds_annotation_cfg = config.get("cds_annotation", {})
    if isinstance(cds_annotation_cfg, dict) and bool(
        cds_annotation_cfg.get("enabled", True)
    ):
        if not _enabled(config, "genome_ingest", default=False):
            raise ValueError(
                "Invalid config: 'cds_annotation.enabled=true' requires 'genome_ingest.enabled=true'"
            )
        cds_mode = str(cds_annotation_cfg.get("mode", "import_only")).strip()
        reference_cfg = cds_annotation_cfg.get("reference", {})
        if cds_mode == "call_only":
            pyrodigal_cfg = (
                reference_cfg.get("pyrodigal", {})
                if isinstance(reference_cfg, dict)
                else {}
            )
            if not (
                isinstance(pyrodigal_cfg, dict)
                and bool(pyrodigal_cfg.get("enabled", False))
            ):
                raise ValueError(
                    "Invalid config: 'cds_annotation.mode=call_only' requires "
                    "'cds_annotation.reference.pyrodigal.enabled=true'"
                )
        if isinstance(reference_cfg, dict):
            bakta_cfg = reference_cfg.get("bakta", {})
            if isinstance(bakta_cfg, dict) and bool(bakta_cfg.get("enabled", False)):
                db = bakta_cfg.get("db")
                if db is None or str(db).strip() == "":
                    raise ValueError(
                        "Invalid config: 'cds_annotation.reference.bakta.enabled=true' requires "
                        "non-empty 'cds_annotation.reference.bakta.db'"
                    )
            pgap_cfg = reference_cfg.get("pgap_import", {})
            if isinstance(pgap_cfg, dict) and bool(pgap_cfg.get("enabled", False)):
                gbk = pgap_cfg.get("gbk")
                gff3 = pgap_cfg.get("gff3")
                if (gbk is None or str(gbk).strip() == "") and (
                    gff3 is None or str(gff3).strip() == ""
                ):
                    raise ValueError(
                        "Invalid config: 'cds_annotation.reference.pgap_import.enabled=true' requires "
                        "non-empty 'cds_annotation.reference.pgap_import.gbk' or "
                        "'cds_annotation.reference.pgap_import.gff3'"
                    )
        libraries_cfg = cds_annotation_cfg.get("libraries", {})
        if isinstance(libraries_cfg, dict):
            for idx, library in enumerate(list(libraries_cfg.get("proteins", []))):
                if not isinstance(library, dict):
                    continue
                engine = str(library.get("engine", "diamond")).strip()
                if engine not in {"diamond", "mmseqs2", "mmseqs"}:
                    raise ValueError(
                        "Invalid config: unsupported "
                        f"'cds_annotation.libraries.proteins[{idx}].engine' value '{engine}'"
                    )
                path = library.get("path")
                if path is None or str(path).strip() == "":
                    raise ValueError(
                        "Invalid config: each protein library requires non-empty "
                        f"'cds_annotation.libraries.proteins[{idx}].path'"
                    )
                for key in ["min_identity", "min_query_cov"]:
                    value = float(library.get(key, 0.0))
                    if not (0.0 <= value <= 1.0):
                        raise ValueError(
                            "Invalid config: "
                            f"'cds_annotation.libraries.proteins[{idx}].{key}' must be between 0.0 and 1.0"
                        )
            for idx, library in enumerate(list(libraries_cfg.get("hmms", []))):
                if not isinstance(library, dict):
                    continue
                engine = str(library.get("engine", "hmmer")).strip()
                if engine != "hmmer":
                    raise ValueError(
                        "Invalid config: unsupported "
                        f"'cds_annotation.libraries.hmms[{idx}].engine' value '{engine}'"
                    )
                path = library.get("path")
                if path is None or str(path).strip() == "":
                    raise ValueError(
                        "Invalid config: each HMM library requires non-empty "
                        f"'cds_annotation.libraries.hmms[{idx}].path'"
                    )

    genotyping_cfg = config.get("genotyping", {})
    if isinstance(genotyping_cfg, dict):
        genotyping_enabled = bool(genotyping_cfg.get("enabled", False))
        genotyping_mode = str(genotyping_cfg.get("mode", "variants_only")).strip()
        effects_cfg = genotyping_cfg.get("effects", {})
        effects_enabled = isinstance(effects_cfg, dict) and bool(
            effects_cfg.get("enabled", False)
        )
        if genotyping_enabled and (effects_enabled or genotyping_mode == "full"):
            if not _enabled(config, "genome_ingest", default=False):
                raise ValueError(
                    "Invalid config: genotyping effects/proteome outputs require 'genome_ingest.enabled=true'"
                )
            if not _enabled(config, "cds_annotation", default=False):
                raise ValueError(
                    "Invalid config: genotyping effects/proteome outputs require 'cds_annotation.enabled=true'"
                )

    ranking_cfg = config.get("ranking", {})
    if isinstance(ranking_cfg, dict) and bool(ranking_cfg.get("enabled", True)):
        primary_score = str(
            ranking_cfg.get("primary_score", "esm_top_n_mean_similarity")
        ).strip()
        weights = ranking_cfg.get("weights", {})
        rule_weight = 0.0
        blast_weight = 0.0
        if isinstance(weights, dict) and "rule_score" in weights:
            rule_weight = float(weights["rule_score"])
        if isinstance(weights, dict):
            blast_weight = float(weights.get("blast_bitscore", 0.0)) + float(
                weights.get("blast_top_n_mean_similarity", 0.0)
            )
        min_rule_score = ranking_cfg.get("min_rule_score")
        if (
            primary_score == "rule_score"
            or rule_weight != 0.0
            or min_rule_score is not None
        ):
            scoring_cfg = config.get("scoring", {})
            if not (
                isinstance(scoring_cfg, dict)
                and bool(scoring_cfg.get("enabled", True))
                and bool(scoring_cfg.get("rules_enabled", False))
            ):
                raise ValueError(
                    "Invalid config: ranking rule-score controls require "
                    "'scoring.enabled=true' and 'scoring.rules_enabled=true'"
                )
        if (
            primary_score in {"blast_bitscore", "blast_top_n_mean_similarity"}
            or blast_weight != 0.0
        ):
            scoring_cfg = config.get("scoring", {})
            if not (
                isinstance(scoring_cfg, dict)
                and bool(scoring_cfg.get("enabled", True))
                and bool(scoring_cfg.get("blast_enabled", False))
            ):
                raise ValueError(
                    "Invalid config: ranking BLAST controls require "
                    "'scoring.enabled=true' and 'scoring.blast_enabled=true'"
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
        source_input_dir = dataset_cfg.get("source_input_dir")
        if source_input_dir is not None and str(source_input_dir).strip() == "":
            raise ValueError(
                "Invalid config: 'dataset.source_input_dir' must be null or a non-empty path"
            )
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
        search_scope = str(eval_cfg.get("search_scope", "genome_wide"))
        top_k_candidates = int(eval_cfg.get("top_k_candidates", 10))
        reference_top_n = int(eval_cfg.get("reference_top_n", 5))
        method = str(eval_cfg.get("method", "esm_cosine_loo"))
        if top_k_candidates < 1:
            raise ValueError(
                "Invalid config: 'evaluation_holdout.top_k_candidates' must be >= 1"
            )
        if reference_top_n < 1:
            raise ValueError(
                "Invalid config: 'evaluation_holdout.reference_top_n' must be >= 1"
            )
        if method != "esm_cosine_loo":
            raise ValueError(
                "Invalid config: unsupported 'evaluation_holdout.method' value "
                f"'{method}'"
            )
        if search_scope != "genome_wide":
            raise ValueError(
                "Invalid config: 'evaluation_holdout.search_scope' must be 'genome_wide'"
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
            basis = (
                str(conservation_cfg.get("codon_usage_basis", "cds"))
                if isinstance(conservation_cfg, dict)
                else "cds"
            )
            if basis == "six_frame_highconf" and not _enabled(
                config, "orf_harvesting", default=False
            ):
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
                f"Invalid config: unsupported 'genotyping.mode' value '{mode}'"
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
            if not _enabled(config, "cds_annotation", default=False):
                raise ValueError(
                    "Invalid config: 'genotyping.effects.enabled=true' requires 'cds_annotation.enabled=true'"
                )
        if mode == "full" and not _enabled(config, "genome_ingest", default=False):
            raise ValueError(
                "Invalid config: 'genotyping.mode=full' requires 'genome_ingest.enabled=true'"
            )
        if mode == "full" and not _enabled(config, "cds_annotation", default=False):
            raise ValueError(
                "Invalid config: 'genotyping.mode=full' requires 'cds_annotation.enabled=true'"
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
    parser = argparse.ArgumentParser(
        description="Validate and normalize pipeline config"
    )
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
