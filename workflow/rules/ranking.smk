rule rank_orf_retrieval:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
        blast_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/blast_orf_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("blast_enabled", False)
        else [],
        rules_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/rules_orf_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("rules_enabled", False)
        else [],
        hmm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/hmm_orf_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("hmm_enabled", False)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv",
        regions_tsv=f"{OUTPUT_DIR}/scoring/retrieved_orf_regions.tsv",
    params:
        primary_score=config.get("ranking", {}).get("primary_score", "esm_top_n_mean_similarity"),
        min_rule_score=config.get("ranking", {}).get("min_rule_score"),
        top_n_per_genome=config.get("ranking", {}).get("top_n_per_genome", 0),
        cluster_input_mode=config.get("ranking", {}).get("cluster_input_mode", "top_n_per_genome"),
        cluster_top_n_per_genome=config.get("ranking", {}).get("cluster_top_n_per_genome", 50),
        weights=config.get("ranking", {}).get("weights", {}),
    log:
        "logs/ranking/rank_orf_retrieval.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/ranking/rank_orf_retrieval.py"
