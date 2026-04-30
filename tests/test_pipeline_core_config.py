
from pathlib import Path

import pytest
import yaml

from workflow.scripts.core.validate_config import normalize_config


def _load_yaml(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def test_normalize_config_accepts_smoke_config() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    smoke = _load_yaml(Path("tests/config.smoke.yaml"))
    normalized = normalize_config(smoke, schema)
    assert normalized["dataset"]["enabled"] is True
    assert normalized["ranking"]["enabled"] is True


def test_normalize_config_rejects_invalid_domain_dependency() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["ranking"]["enabled"] = True
    invalid["scoring"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_conservation_without_orf_harvesting() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["orf_harvesting"]["enabled"] = False
    invalid["conservation"]["enabled"] = True

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_esm_without_embeddings() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["esm_enabled"] = True
    invalid["scoring"]["reference_source"] = "dataset"
    invalid["embeddings"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_esm_retrieval_without_orf_harvesting() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["esm_enabled"] = True
    invalid["orf_harvesting"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_hmm_build_from_fasta_without_source_faa() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["hmm_enabled"] = True
    invalid["scoring"]["hmm_profile_mode"] = "build_from_fasta"
    invalid["scoring"]["hmm_build_faa"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_blast_validated_faa_without_reference_faa() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["blast_enabled"] = True
    invalid["scoring"]["reference_source"] = "validated_faa"
    invalid["scoring"]["reference_faa"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_hmm_provided_mode_without_profile() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["hmm_enabled"] = True
    invalid["scoring"]["hmm_profile_mode"] = "provided"
    invalid["scoring"]["hmm_profile"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_rules_without_rules_json() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["rules_enabled"] = True
    invalid["scoring"]["rules_json"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_rule_score_ranking_without_rules_scoring() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["ranking"]["primary_score"] = "rule_score"
    invalid["scoring"]["rules_enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_frameaware_when_conservation_disabled() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = False
    invalid["conservation"]["frameaware_enabled"] = True

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_invalid_frameaware_null_basis() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["frameaware_null_basis"] = "bad_basis"

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_query_mapping_without_query_tsv() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["peptide_mapping"]["enabled"] = True
    invalid["peptide_mapping"]["source"] = "query"
    invalid["peptide_mapping"]["query_tsv"] = None

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_probe_dataset_source_without_dataset() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["probe_validation"]["enabled"] = True
    invalid["probe_validation"]["positive_source"] = "dataset"
    invalid["dataset"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_probe_fasta_source_without_path() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["probe_validation"]["enabled"] = True
    invalid["probe_validation"]["positive_source"] = "fasta"
    invalid["probe_validation"]["positive_faa"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_probe_without_orf_harvesting() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["probe_validation"]["enabled"] = True
    invalid["orf_harvesting"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_invalid_dataset_nterm_extension_range() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["dataset"]["nterm_extension_min_aa"] = 3
    invalid["dataset"]["nterm_extension_max_aa"] = 2

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_invalid_dataset_cterm_extension_range() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["dataset"]["cterm_extension_min_aa"] = 4
    invalid["dataset"]["cterm_extension_max_aa"] = 1

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_recurrence_blast_without_email() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["orf_harvesting"]["recurrence_blast"] = {
        "enabled": True,
        "tool": "LabRotation2026",
        "email": "",
    }

    with pytest.raises(ValueError, match="recurrence_blast.email"):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_recurrence_blast_with_email() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg["orf_harvesting"]["recurrence_blast"] = {
        "enabled": True,
        "tool": "LabRotation2026",
        "email": "lab@example.org",
    }

    normalized = normalize_config(cfg, schema)
    assert normalized["orf_harvesting"]["recurrence_blast"]["enabled"] is True


def test_normalize_config_rejects_empty_dataset_source_input_dir() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["dataset"]["source_input_dir"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_evaluation_holdout_without_orf_harvesting() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("evaluation_holdout", {})
    invalid["evaluation_holdout"]["enabled"] = True
    invalid["orf_harvesting"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_evaluation_holdout_without_validated_faa() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("evaluation_holdout", {})
    invalid["evaluation_holdout"]["enabled"] = True
    invalid["evaluation_holdout"]["truth_source"] = "validated_faa"
    invalid["evaluation_holdout"]["validated_faa"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_genome_wide_with_validated_truth_source() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("evaluation_holdout", {})
    cfg["evaluation_holdout"]["enabled"] = True
    cfg["evaluation_holdout"]["truth_source"] = "validated_faa"
    cfg["evaluation_holdout"]["search_scope"] = "genome_wide"

    normalized = normalize_config(cfg, schema)
    assert normalized["evaluation_holdout"]["search_scope"] == "genome_wide"


def test_normalize_config_rejects_dataset_truth_source_without_dataset_enabled() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("evaluation_holdout", {})
    invalid["evaluation_holdout"]["enabled"] = True
    invalid["evaluation_holdout"]["truth_source"] = "dataset"
    invalid["dataset"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_dataset_truth_source_with_genome_wide_scope() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("evaluation_holdout", {})
    cfg["evaluation_holdout"]["enabled"] = True
    cfg["evaluation_holdout"]["truth_source"] = "dataset"
    cfg["evaluation_holdout"]["search_scope"] = "genome_wide"

    normalized = normalize_config(cfg, schema)
    assert normalized["evaluation_holdout"]["search_scope"] == "genome_wide"


def test_normalize_config_rejects_holdout_non_genome_wide_scope() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("evaluation_holdout", {})
    invalid["evaluation_holdout"]["enabled"] = True
    invalid["evaluation_holdout"]["truth_source"] = "dataset"
    invalid["evaluation_holdout"]["search_scope"] = "oracle_window"

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_weighted_conservation_without_codon_usage_enabled() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = True
    invalid["conservation"]["shuffle_mode"] = "weighted_synonymous_replacement"
    invalid.setdefault("codon_usage", {})
    invalid["codon_usage"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_conservation_esm_source_without_esm_scoring() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = True
    invalid["conservation"]["selection_source"] = "esm_orf_scores"
    invalid["scoring"]["enabled"] = True
    invalid["scoring"]["esm_enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_conservation_esm_source_without_ranking() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["selection_source"] = "esm_orf_scores"
    cfg["ranking"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = False
    cfg["scoring"]["enabled"] = True
    cfg["scoring"]["esm_enabled"] = True
    cfg["embeddings"]["enabled"] = True

    normalized = normalize_config(cfg, schema)
    assert normalized["conservation"]["selection_source"] == "esm_orf_scores"


def test_normalize_config_rejects_reference_family_dataset_without_dataset_enabled() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = True
    invalid["conservation"]["reference_family_baseline_enabled"] = True
    invalid["conservation"]["reference_family_source"] = "dataset"
    invalid["dataset"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_reference_family_fasta_without_path() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = True
    invalid["conservation"]["reference_family_baseline_enabled"] = True
    invalid["conservation"]["reference_family_source"] = "validated_faa"
    invalid["conservation"]["reference_family_faa"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_reference_family_null_baseline_without_dataset_source() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid["conservation"]["enabled"] = True
    invalid["conservation"]["reference_family_null_baseline_enabled"] = True
    invalid["conservation"]["reference_family_source"] = "validated_faa"
    invalid["conservation"]["reference_family_faa"] = "tests/fixtures/validated_precursors.faa"

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_codon_usage_six_frame_without_orf_harvesting() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("codon_usage", {})
    invalid["codon_usage"]["enabled"] = True
    invalid["conservation"]["codon_usage_basis"] = "six_frame_highconf"
    invalid["orf_harvesting"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_genotyping_without_required_paths() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("genotyping", {})
    invalid["genotyping"]["enabled"] = True
    invalid["genotyping"]["samples_tsv"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_invalid_genotyping_af_thresholds() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("genotyping", {})
    invalid["genotyping"]["enabled"] = True
    invalid["genotyping"]["mixed_af_min"] = 0.7
    invalid["genotyping"]["mixed_af_max"] = 0.8
    invalid["genotyping"]["fixed_af_min"] = 0.75

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_genotyping_effects_without_genome_ingest() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("genotyping", {})
    invalid["genotyping"]["enabled"] = True
    invalid.setdefault("genome_ingest", {})
    invalid["genome_ingest"]["enabled"] = False
    invalid.setdefault("genotyping", {}).setdefault("effects", {})
    invalid["genotyping"]["effects"]["enabled"] = True

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_genotyping_effects_with_conservation_family_baseline() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["shuffle_mode"] = "weighted_synonymous_replacement"
    cfg["conservation"]["reference_family_baseline_enabled"] = True
    cfg["conservation"]["reference_family_source"] = "dataset"
    cfg.setdefault("codon_usage", {})
    cfg["codon_usage"]["enabled"] = True
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg.setdefault("genotyping", {}).setdefault("effects", {})
    cfg["genotyping"]["effects"]["enabled"] = True

    normalized = normalize_config(cfg, schema)
    assert normalized["genotyping"]["effects"]["enabled"] is True
    assert normalized["conservation"]["reference_family_baseline_enabled"] is True


def test_normalize_config_rejects_genotyping_effects_without_cds_annotation() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("genotyping", {})
    invalid["genotyping"]["enabled"] = True
    invalid["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    invalid["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    invalid.setdefault("genotyping", {}).setdefault("effects", {})
    invalid["genotyping"]["effects"]["enabled"] = True
    invalid.setdefault("cds_annotation", {})
    invalid["cds_annotation"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_cds_call_only_without_pyrodigal() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("cds_annotation", {})
    invalid["cds_annotation"]["enabled"] = True
    invalid["cds_annotation"]["mode"] = "call_only"
    invalid.setdefault("cds_annotation", {}).setdefault("reference", {}).setdefault("pyrodigal", {})
    invalid["cds_annotation"]["reference"]["pyrodigal"]["enabled"] = False

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_rejects_enabled_pgap_import_without_source_path() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("cds_annotation", {})
    invalid["cds_annotation"]["enabled"] = True
    invalid.setdefault("cds_annotation", {}).setdefault("reference", {}).setdefault("pgap_import", {})
    invalid["cds_annotation"]["reference"]["pgap_import"]["enabled"] = True
    invalid["cds_annotation"]["reference"]["pgap_import"]["gbk"] = ""
    invalid["cds_annotation"]["reference"]["pgap_import"]["gff3"] = ""

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_cds_call_only_with_pyrodigal() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("cds_annotation", {})
    cfg["cds_annotation"]["enabled"] = True
    cfg["cds_annotation"]["mode"] = "call_only"
    cfg.setdefault("cds_annotation", {}).setdefault("reference", {}).setdefault("pyrodigal", {})
    cfg["cds_annotation"]["reference"]["pyrodigal"]["enabled"] = True

    normalized = normalize_config(cfg, schema)
    assert normalized["cds_annotation"]["mode"] == "call_only"
    assert normalized["cds_annotation"]["reference"]["pyrodigal"]["enabled"] is True


def test_normalize_config_rejects_invalid_cds_protein_library_engine() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    invalid = _load_yaml(Path("tests/config.smoke.yaml"))
    invalid.setdefault("cds_annotation", {}).setdefault("libraries", {})["proteins"] = [
        {
            "id": "lib1",
            "path": "tests/fixtures/validated_precursors.faa",
            "engine": "blastp",
            "min_identity": 0.9,
            "min_query_cov": 0.8,
            "use_for": ["rescue"],
        }
    ]

    with pytest.raises(ValueError):
        normalize_config(invalid, schema)


def test_normalize_config_accepts_cds_mmseqs_library_engine() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("cds_annotation", {}).setdefault("libraries", {})["proteins"] = [
        {
            "id": "lib1",
            "path": "tests/fixtures/validated_precursors.faa",
            "engine": "mmseqs2",
            "min_identity": 0.9,
            "min_query_cov": 0.8,
            "use_for": ["rescue"],
        }
    ]

    normalized = normalize_config(cfg, schema)
    assert normalized["cds_annotation"]["libraries"]["proteins"][0]["engine"] == "mmseqs2"


def test_normalize_config_rejects_removed_split_haplotype_consensus_policy() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["consensus"] = {"base_policy": "split_haplotypes", "mask_ambiguous_with_n": True}

    with pytest.raises(ValueError):
        normalize_config(cfg, schema)


def test_normalize_config_rejects_genotyping_emit_consensus_gbk_without_reference_gbk() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["mode"] = "emit_consensus_gbk"
    cfg["genotyping"]["reference_gbk"] = ""

    with pytest.raises(ValueError):
        normalize_config(cfg, schema)


def test_normalize_config_rejects_genotyping_bench_without_baseline_enabled() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg.setdefault("genotyping_baseline", {})
    cfg["genotyping_baseline"]["enabled"] = False
    cfg["genotyping_bench"] = {"enabled": True}

    with pytest.raises(ValueError):
        normalize_config(cfg, schema)


def test_normalize_config_accepts_genotyping_bench_with_required_domains() -> None:
    schema = _load_yaml(Path("workflow/config.schema.yaml"))
    cfg = _load_yaml(Path("tests/config.smoke.yaml"))
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg.setdefault("genotyping_baseline", {})
    cfg["genotyping_baseline"]["enabled"] = True
    cfg["genotyping_baseline"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping_baseline"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping_bench"] = {"enabled": True, "compare_consensus": False, "compare_proteome": False}

    normalized = normalize_config(cfg, schema)
    assert normalized["genotyping_bench"]["enabled"] is True
