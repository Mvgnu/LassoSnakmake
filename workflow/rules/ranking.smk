rule rank_orf_retrieval:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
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
        top_n_per_genome=config.get("ranking", {}).get("top_n_per_genome", 0),
        cluster_overlap_threshold=config.get("ranking", {}).get("cluster_overlap_threshold", 0.8),
        weights=config.get("ranking", {}).get("weights", {}),
    log:
        "logs/ranking/rank_orf_retrieval.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/ranking/rank_orf_retrieval.py"
