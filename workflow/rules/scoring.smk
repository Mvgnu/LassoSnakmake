HMM_PROFILE_MODE = str(
    config.get("scoring", {}).get("hmm_profile_mode", "provided")
).strip().lower()
HMM_BUILT_PROFILE = f"{OUTPUT_DIR}/scoring/candidate_profile.hmm"


rule build_hmm_profile:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HMM_PROFILE_MODE == "build_from_dataset"
        else [],
        source_faa=lambda wc: config.get("scoring", {}).get("hmm_build_faa")
        if HMM_PROFILE_MODE == "build_from_fasta"
        and config.get("scoring", {}).get("hmm_build_faa") not in {None, ""}
        else [],
    output:
        hmm=HMM_BUILT_PROFILE,
    params:
        mode=HMM_PROFILE_MODE,
        hmmbuild_bin=config.get("scoring", {}).get("hmmbuild_bin", "hmmbuild"),
        mafft_bin=config.get("scoring", {}).get("mafft_bin", "mafft"),
    log:
        "logs/build_hmm_profile.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/build_hmm.py"


rule score_hmm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
        hmm_profile=lambda wc: HMM_BUILT_PROFILE
        if HMM_PROFILE_MODE in {"build_from_dataset", "build_from_fasta"}
        else config.get("scoring", {}).get("hmm_profile", f"{INPUT_DIR}/classifier.hmm"),
    output:
        tsv=f"{OUTPUT_DIR}/scoring/hmm_scores.tsv",
    params:
        evalue_cutoff=config.get("scoring", {}).get("hmm_evalue_cutoff", 0.01),
        hmmsearch_bin=config.get("scoring", {}).get("hmmsearch_bin", "hmmsearch"),
    log:
        "logs/score_hmm.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/scoring/score_hmm.py"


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
        "../scripts/scoring/score_rules.py"


rule score_esm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        query_pt=f"{OUTPUT_DIR}/embeddings/candidate_embeddings.pt",
        query_ids=f"{OUTPUT_DIR}/embeddings/candidate_ids.txt",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
        orfs_tsv=lambda wc: f"{OUTPUT_DIR}/orfs/orfs.tsv"
        if str(config.get("scoring", {}).get("esm_similarity_mode", "candidate_reference"))
        == "orf_retrieval"
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/scoring/esm_scores.tsv",
        hits_tsv=f"{OUTPUT_DIR}/scoring/esm_retrieval_top_hits.tsv",
    params:
        similarity_mode=config.get("scoring", {}).get(
            "esm_similarity_mode", "candidate_reference"
        ),
        reference_mode=config.get("scoring", {}).get(
            "esm_reference_mode", "dataset_reference"
        ),
        reference_pt=config.get("scoring", {}).get("esm_reference_pt", f"{INPUT_DIR}/holdout.pt"),
        reference_ids=config.get("scoring", {}).get("esm_reference_ids", f"{INPUT_DIR}/holdout_ids.txt"),
        top_n=config.get("scoring", {}).get("esm_top_n", 5),
        retrieval_scope=config.get("scoring", {}).get(
            "esm_retrieval_scope", "same_genome"
        ),
        retrieval_top_k=config.get("scoring", {}).get("esm_retrieval_top_k", 50),
        model=config.get("embeddings", {}).get("model", "facebook/esm2_t6_8M_UR50D"),
        layer=config.get("embeddings", {}).get("layer", -1),
        max_residues=config.get("embeddings", {}).get("max_residues", 1022),
        chunk_overhang=config.get("embeddings", {}).get("chunk_overhang", 0),
        device=config.get("embeddings", {}).get("device", "cpu"),
        score_batch_size=config.get("scoring", {}).get("esm_score_batch_size", 2048),
    log:
        "logs/score_esm.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/scoring/score_esm.py"
