rule check_conservation:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv"
        if str(config.get("conservation", {}).get("selection_source", "ranking"))
        == "ranking"
        and config.get("ranking", {}).get("enabled", True)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv"
        if str(config.get("conservation", {}).get("selection_source", "ranking"))
        == "esm_orf_scores"
        and config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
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
        selection_scope=config.get("conservation", {}).get("selection_scope", "global"),
        seed=config.get("seed", 42),
        genetic_table=config.get("genetic_table", 11),
        shuffle_mode=config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"),
        codon_usage_scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
        selection_source=config.get("conservation", {}).get("selection_source", "ranking"),
        esm_score_mode=config.get("scoring", {}).get("esm_score_mode", "top_n_mean"),
    log:
        "logs/check_conservation.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/conservation/check_conservation.py"


rule check_conservation_frameaware:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv"
        if str(config.get("conservation", {}).get("selection_source", "ranking"))
        == "ranking"
        and config.get("ranking", {}).get("enabled", True)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv"
        if str(config.get("conservation", {}).get("selection_source", "ranking"))
        == "esm_orf_scores"
        and config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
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
        selection_scope=config.get("conservation", {}).get("selection_scope", "global"),
        seed=config.get("seed", 42),
        genetic_table=config.get("genetic_table", 11),
        shuffle_mode=config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"),
        codon_usage_scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
        null_basis=config.get("conservation", {}).get("frameaware_null_basis", "frame_agnostic_other_frames"),
        other_frame_selection=config.get("conservation", {}).get("frameaware_other_frame_selection", "cycle"),
        selection_source=config.get("conservation", {}).get("selection_source", "ranking"),
        esm_score_mode=config.get("scoring", {}).get("esm_score_mode", "top_n_mean"),
    log:
        "logs/check_conservation_frameaware.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/conservation/check_conservation_frameaware.py"
