rule check_conservation:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=f"{OUTPUT_DIR}/scoring/ranked_candidates.tsv",
        occurrences_tsv=f"{OUTPUT_DIR}/mapping/candidate_occurrences.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        codon_usage_json=lambda wc: f"{OUTPUT_DIR}/genomes/codon_usage.json"
        if str(config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"))
        == "weighted_synonymous_replacement"
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/conservation/conservation_metrics.tsv",
    params:
        shuffle_iterations=config.get("conservation", {}).get("shuffle_iterations", 50),
        top_n=config.get("conservation", {}).get("top_n", 50),
        seed=config.get("seed", 42),
        shuffle_mode=config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"),
        codon_usage_scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
    log:
        "logs/check_conservation.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/check_conservation.py"


rule check_conservation_frameaware:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=f"{OUTPUT_DIR}/scoring/ranked_candidates.tsv",
        occurrences_tsv=f"{OUTPUT_DIR}/mapping/candidate_occurrences.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        codon_usage_json=lambda wc: f"{OUTPUT_DIR}/genomes/codon_usage.json"
        if str(config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"))
        == "weighted_synonymous_replacement"
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/conservation/conservation_frameaware_metrics.tsv",
    params:
        shuffle_iterations=config.get("conservation", {}).get("shuffle_iterations", 50),
        top_n=config.get("conservation", {}).get("top_n", 50),
        seed=config.get("seed", 42),
        shuffle_mode=config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"),
        codon_usage_scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
        stop_policy=config.get("conservation", {}).get("frameaware_stop_policy", "strict_no_stop"),
        null_basis=config.get("conservation", {}).get("frameaware_null_basis", "core_frame0"),
    log:
        "logs/check_conservation_frameaware.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/check_conservation_frameaware.py"
