rule score_hmm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
    output:
        tsv=f"{OUTPUT_DIR}/scoring/hmm_scores.tsv",
    params:
        hmm_profile=config.get("scoring", {}).get("hmm_profile", f"{INPUT_DIR}/classifier.hmm"),
        evalue_cutoff=config.get("scoring", {}).get("hmm_evalue_cutoff", 0.01),
    log:
        "logs/score_hmm.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/score_hmm.py"


rule score_rules:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
    output:
        tsv=f"{OUTPUT_DIR}/scoring/rules_scores.tsv",
    params:
        rules_profile=config.get("scoring", {}).get("rules_profile", {}),
        rules_profile_path=config.get("scoring", {}).get("rules_profile_path", None),
    log:
        "logs/score_rules.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/score_rules.py"


rule score_esm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        query_pt=f"{OUTPUT_DIR}/embeddings/candidate_embeddings.pt",
        query_ids=f"{OUTPUT_DIR}/embeddings/candidate_ids.txt",
    output:
        tsv=f"{OUTPUT_DIR}/scoring/esm_scores.tsv",
    params:
        reference_pt=config.get("scoring", {}).get("esm_reference_pt", f"{INPUT_DIR}/holdout.pt"),
        reference_ids=config.get("scoring", {}).get("esm_reference_ids", f"{INPUT_DIR}/holdout_ids.txt"),
        top_n=config.get("scoring", {}).get("esm_top_n", 5),
    log:
        "logs/score_esm.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/score_esm.py"
