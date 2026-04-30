import glob


configfile: "workflow/config.yaml"


def domain_enabled(domain: str, default: bool = True) -> bool:
    value = config.get(domain)
    if isinstance(value, dict):
        return bool(value.get("enabled", default))
    if isinstance(value, bool):
        return value
    return default


def conservation_frameaware_enabled() -> bool:
    conservation_cfg = config.get("conservation", {})
    if not isinstance(conservation_cfg, dict):
        return False
    return bool(conservation_cfg.get("frameaware_enabled", False))


def conservation_weighted_codon_usage_enabled() -> bool:
    conservation_cfg = config.get("conservation", {})
    if not isinstance(conservation_cfg, dict):
        return False
    if not bool(conservation_cfg.get("enabled", True)):
        return False
    return str(conservation_cfg.get("shuffle_mode", "within_aa_permutation")) == "weighted_synonymous_replacement"


def genotyping_mode() -> str:
    genotyping_cfg = config.get("genotyping", {})
    if not isinstance(genotyping_cfg, dict):
        return "variants_only"
    return str(genotyping_cfg.get("mode", "variants_only")).strip()


INPUT_DIR = config.get("input_dir", "input")
OUTPUT_DIR = config.get("output_dir", "output")


def selected_gbk_files() -> list[str]:
    files = sorted(glob.glob(f"{INPUT_DIR}/*.gbk"))
    ingest_cfg = config.get("genome_ingest", {})
    raw_limit = 0
    if isinstance(ingest_cfg, dict):
        raw_limit = ingest_cfg.get("limit_gbks", 0)
    try:
        limit = int(raw_limit)
    except (TypeError, ValueError):
        limit = 0
    if limit > 0:
        return files[:limit]
    return files


GBK_FILES = selected_gbk_files()


include: "workflow/rules/pipeline_core.smk"

if domain_enabled("genotyping", False):
    include: "workflow/rules/genotyping.smk"
if domain_enabled("genotyping_baseline", False):
    include: "workflow/rules/genotyping_baseline.smk"
if domain_enabled("genotyping_bench", False):
    include: "workflow/rules/genotyping_bench.smk"

if domain_enabled("genome_ingest", True):
    include: "workflow/rules/genome_ingest.smk"

if domain_enabled("cds_annotation", True):
    include: "workflow/rules/cds_annotation.smk"

if domain_enabled("orf_harvesting", True):
    include: "workflow/rules/orf_harvesting.smk"

if domain_enabled("dataset", True):
    include: "workflow/rules/dataset.smk"

if domain_enabled("embeddings", False):
    include: "workflow/rules/embeddings.smk"

if domain_enabled("scoring", True):
    include: "workflow/rules/scoring.smk"

if domain_enabled("ranking", True):
    include: "workflow/rules/ranking.smk"

if domain_enabled("codon_usage", False) or conservation_weighted_codon_usage_enabled():
    include: "workflow/rules/codon_usage.smk"

if domain_enabled("peptide_mapping", True):
    include: "workflow/rules/peptide_mapping.smk"

if domain_enabled("conservation", True):
    include: "workflow/rules/conservation.smk"

if domain_enabled("qc_validation", True):
    include: "workflow/rules/qc_validation.smk"

if domain_enabled("reporting", False):
    include: "workflow/rules/reporting.smk"

if domain_enabled("probe_validation", False):
    include: "workflow/rules/probe_validation.smk"

if domain_enabled("evaluation_holdout", False):
    include: "workflow/rules/evaluation_holdout.smk"


def all_targets() -> list[str]:
    targets = [f"{OUTPUT_DIR}/provenance/run_manifest.json"]

    if domain_enabled("genotyping", False):
        targets.append(f"{OUTPUT_DIR}/genotyping/summary/genotyping_report.json")
        targets.append(f"{OUTPUT_DIR}/genotyping/evidence/pileup_by_pos.tsv.gz")
        targets.append(f"{OUTPUT_DIR}/genotyping/evidence/pileup_summary.tsv")
        mode = genotyping_mode()
        if mode in {"consensus_maps", "emit_consensus_contigs", "emit_consensus_gbk", "full"}:
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/consensus_map.tsv.gz")
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/iupac_map.tsv.gz")
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/consensus.chain")
        if mode in {"emit_consensus_contigs", "emit_consensus_gbk", "full"}:
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/contigs.fna")
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/contigs.tsv")
        if mode in {"emit_consensus_gbk", "full"}:
            targets.append(f"{OUTPUT_DIR}/genotyping/consensus/consensus.gbk")
        if mode == "full" or bool(config.get("genotyping", {}).get("effects", {}).get("enabled", False)):
            targets.append(f"{OUTPUT_DIR}/genotyping/effects/variant_effects.tsv")
    if domain_enabled("genotyping_baseline", False):
        targets.append(f"{OUTPUT_DIR}/genotyping_baseline/summary/genotyping_baseline_report.json")
        if bool(config.get("genotyping_baseline", {}).get("consensus", {}).get("enabled", False)):
            targets.append(f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.fna")
            targets.append(f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.chain")
            targets.append(f"{OUTPUT_DIR}/genotyping_baseline/consensus/contigs.fna")
            targets.append(f"{OUTPUT_DIR}/genotyping_baseline/consensus/contigs.tsv")
    if domain_enabled("genotyping_bench", False):
        targets.append(f"{OUTPUT_DIR}/genotyping_bench/summary/genotyping_bench_report.json")
    if domain_enabled("orf_harvesting", True):
        targets.append(f"{OUTPUT_DIR}/orfs/orf_summary.tsv")
        targets.append(f"{OUTPUT_DIR}/orfs/interesting_orfs.tsv")
        if bool(
            config.get("orf_harvesting", {})
            .get("recurrence_blast", {})
            .get("enabled", False)
        ):
            targets.append(f"{OUTPUT_DIR}/orfs/peptide_recurrence_blast_queries.tsv")
            targets.append(f"{OUTPUT_DIR}/orfs/peptide_recurrence_blast_hits.tsv")
    if domain_enabled("cds_annotation", True):
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/cds.catalog.tsv")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/cds_qc.tsv")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/proteome.faa")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/proteome.tsv")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/homology_hits.tsv")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/domain_hits.tsv")
        if bool(config.get("cds_annotation", {}).get("orthogroups", {}).get("enabled", True)):
            targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/orthogroups.tsv")
        targets.append(f"{OUTPUT_DIR}/cds_annotation/reference/summary/cds_annotation_report.json")
    if domain_enabled("ranking", True):
        targets.append(f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv")
        targets.append(f"{OUTPUT_DIR}/scoring/retrieved_orf_regions.tsv")
    if domain_enabled("peptide_mapping", True):
        targets.append(f"{OUTPUT_DIR}/mapping/candidate_occurrences.tsv")
    if domain_enabled("conservation", True):
        targets.append(f"{OUTPUT_DIR}/conservation/conservation_metrics.tsv")
        if conservation_frameaware_enabled():
            targets.append(f"{OUTPUT_DIR}/conservation/conservation_frameaware_metrics.tsv")
    if domain_enabled("codon_usage", False):
        targets.append(f"{OUTPUT_DIR}/genomes/codon_usage.json")
    if domain_enabled("qc_validation", True):
        targets.append(f"{OUTPUT_DIR}/qc/qc_report.json")
    if domain_enabled("reporting", False):
        targets.append(f"{OUTPUT_DIR}/reporting/report.html")
    if domain_enabled("probe_validation", False):
        targets.append(f"{OUTPUT_DIR}/probe/stochastic_probe_summary.json")
    if domain_enabled("evaluation_holdout", False):
        targets.append(f"{OUTPUT_DIR}/bench/holdout/bench_compare.json")

    return targets


rule all:
    input:
        all_targets()
