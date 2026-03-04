rule rank_candidates:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        base_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
        hmm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/hmm_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("hmm_enabled", False)
        else [],
        rules_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/rules_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("rules_enabled", False)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/scoring/ranked_candidates.tsv",
    params:
        min_rule_score=config.get("ranking", {}).get("min_rule_score", None),
        top_n=config.get("ranking", {}).get("top_n", 0),
        weights=config.get("ranking", {}).get("weights", {}),
    log:
        "logs/rank_candidates.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/ranking/rank_candidates.py"
