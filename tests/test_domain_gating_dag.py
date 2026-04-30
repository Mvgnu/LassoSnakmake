
import subprocess
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
VENV_PYTHON = REPO_ROOT / ".venv/bin/python"


def _run_dryrun(config_path: Path) -> None:
    subprocess.run(
        [
            str(VENV_PYTHON),
            "-m",
            "snakemake",
            "-n",
            "--configfile",
            str(config_path),
            "--",
            "all",
        ],
        cwd=REPO_ROOT,
        check=True,
    )


def test_dag_resolves_when_mapping_and_conservation_disabled(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["peptide_mapping"]["enabled"] = False
    cfg["conservation"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = True

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_when_scoring_and_ranking_disabled(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["scoring"]["enabled"] = False
    cfg["ranking"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_in_query_mapping_mode_without_dataset(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["dataset"]["enabled"] = False
    cfg["ranking"]["enabled"] = False
    cfg["conservation"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = False
    cfg["peptide_mapping"]["enabled"] = True
    cfg["peptide_mapping"]["source"] = "query"
    cfg["peptide_mapping"]["query_tsv"] = "tests/fixtures/queries.tsv"

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_frameaware_conservation(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["frameaware_enabled"] = True

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_probe_validation(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["probe_validation"]["enabled"] = True
    cfg["probe_validation"]["positive_source"] = "dataset"
    cfg["probe_validation"]["backend"] = "aa_composition"
    cfg["conservation"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_evaluation_holdout(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["evaluation_holdout"] = {
        "enabled": True,
        "validated_faa": "tests/fixtures/validated_precursors.faa",
        "window_nt": 1000,
        "limit_gbks": 0,
        "limit_loci": 0,
        "method": "esm_cosine_loo",
    }
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_weighted_conservation_and_codon_usage(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("codon_usage", {})
    cfg["codon_usage"]["enabled"] = True
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["shuffle_mode"] = "weighted_synonymous_replacement"
    cfg["conservation"]["codon_usage_scope"] = "per_genome"
    cfg["conservation"]["codon_usage_basis"] = "cds"
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_conservation_esm_selection_source_without_ranking(
    tmp_path: Path,
) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["ranking"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = False
    cfg["scoring"]["enabled"] = True
    cfg["scoring"]["esm_enabled"] = True
    cfg["embeddings"]["enabled"] = True
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["selection_source"] = "esm_orf_scores"
    cfg["conservation"]["top_n"] = 10

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_rules_retrieval(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["scoring"]["enabled"] = True
    cfg["scoring"]["rules_enabled"] = True
    cfg["scoring"]["rules_json"] = "../scoring-and-benching/rules.json"
    cfg["ranking"]["enabled"] = True
    cfg["ranking"]["primary_score"] = "rule_score"

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_dataset_alternate_source_branch(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["dataset"]["source_input_dir"] = "tests/fixtures/gbk"
    cfg["dataset"]["source_limit_gbks"] = 2

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_dataset_source_weighted_family_null_baseline(
    tmp_path: Path,
) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg["dataset"]["source_input_dir"] = "tests/fixtures/gbk"
    cfg["dataset"]["source_limit_gbks"] = 2
    cfg.setdefault("codon_usage", {})
    cfg["codon_usage"]["enabled"] = True
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["shuffle_mode"] = "weighted_synonymous_replacement"
    cfg["conservation"]["codon_usage_scope"] = "per_genome"
    cfg["conservation"]["codon_usage_basis"] = "cds"
    cfg["conservation"]["reference_family_source"] = "dataset"
    cfg["conservation"]["reference_family_null_baseline_enabled"] = True
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_genotyping_domain(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping"]["reference_gbk"] = None

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_genotyping_effects_and_cds_annotation(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping"]["reference_gbk"] = None
    cfg.setdefault("genotyping", {}).setdefault("effects", {})
    cfg["genotyping"]["effects"]["enabled"] = True
    cfg.setdefault("cds_annotation", {})
    cfg["cds_annotation"]["enabled"] = True
    cfg["conservation"]["enabled"] = False
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_genotyping_consensus_as_genome_source(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["mode"] = "emit_consensus_contigs"
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping"]["consensus"] = {"base_policy": "iupac", "mask_ambiguous_with_n": True}
    cfg["genotyping"]["reference_gbk"] = None

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_genotyping_baseline_domain(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("genotyping_baseline", {})
    cfg["genotyping_baseline"]["enabled"] = True
    cfg["genotyping_baseline"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping_baseline"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping_baseline"]["consensus"] = {"enabled": False, "iupac_enabled": True}
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_optional_genotyping_bench_domain(tmp_path: Path) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg.setdefault("genotyping_baseline", {})
    cfg["genotyping_baseline"]["enabled"] = True
    cfg["genotyping_baseline"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping_baseline"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg["genotyping_bench"] = {"enabled": True, "compare_consensus": False, "compare_proteome": False}
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)


def test_dag_resolves_with_genotyping_effects_and_weighted_family_conservation(
    tmp_path: Path,
) -> None:
    cfg = yaml.safe_load((REPO_ROOT / "tests/config.smoke.yaml").read_text(encoding="utf-8"))
    cfg["output_dir"] = str(tmp_path / "out")
    cfg.setdefault("codon_usage", {})
    cfg["codon_usage"]["enabled"] = True
    cfg["conservation"]["enabled"] = True
    cfg["conservation"]["shuffle_mode"] = "weighted_synonymous_replacement"
    cfg["conservation"]["codon_usage_scope"] = "per_genome"
    cfg["conservation"]["codon_usage_basis"] = "cds"
    cfg["conservation"]["reference_family_baseline_enabled"] = True
    cfg["conservation"]["reference_family_source"] = "dataset"
    cfg.setdefault("genotyping", {})
    cfg["genotyping"]["enabled"] = True
    cfg["genotyping"]["samples_tsv"] = "tests/fixtures/genotyping/samples.tsv"
    cfg["genotyping"]["reference_fna"] = "tests/fixtures/genotyping/reference.fna"
    cfg.setdefault("genotyping", {}).setdefault("effects", {})
    cfg["genotyping"]["effects"]["enabled"] = True
    cfg["qc_validation"]["enabled"] = False

    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=True), encoding="utf-8")

    _run_dryrun(cfg_path)
