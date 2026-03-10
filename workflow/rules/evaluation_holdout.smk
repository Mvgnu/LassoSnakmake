HOLDOUT_TRUTH_SOURCE = str(
    config.get("evaluation_holdout", {}).get("truth_source", "validated_faa")
).strip().lower()


rule make_holdout_cases:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=lambda wc: config.get("evaluation_holdout", {}).get(
            "validated_faa", f"{INPUT_DIR}/validated_precursors.faa"
        )
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
    params:
        window_nt=config.get("evaluation_holdout", {}).get("window_nt", 20000),
        search_scope=config.get("evaluation_holdout", {}).get(
            "search_scope", "oracle_window"
        ),
        limit_gbks=config.get("evaluation_holdout", {}).get("limit_gbks", 0),
        limit_loci=config.get("evaluation_holdout", {}).get("limit_loci", 0),
        truth_source=HOLDOUT_TRUTH_SOURCE,
    log:
        "logs/make_holdout_cases.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/evaluation/make_holdout_cases.py"


rule run_holdout_esm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=lambda wc: config.get("evaluation_holdout", {}).get(
            "validated_faa", f"{INPUT_DIR}/validated_precursors.faa"
        )
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        topk_tsv=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_topk.tsv",
        top_hits_tsv=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_top_hits.tsv",
        summary_json=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_summary.json",
    params:
        method=config.get("evaluation_holdout", {}).get("method", "esm_cosine_loo"),
        cluster_hits=config.get("evaluation_holdout", {}).get("cluster_hits", False),
        top_k_candidates=config.get("evaluation_holdout", {}).get(
            "top_k_candidates", 10
        ),
        reference_top_n=config.get("evaluation_holdout", {}).get("reference_top_n", 5),
        search_scope=config.get("evaluation_holdout", {}).get(
            "search_scope", "oracle_window"
        ),
        model=config.get("evaluation_holdout", {}).get(
            "model", "facebook/esm2_t6_8M_UR50D"
        ),
        layer=config.get("evaluation_holdout", {}).get("layer", -1),
        device=config.get("evaluation_holdout", {}).get("device", "cpu"),
        max_residues=config.get("evaluation_holdout", {}).get("max_residues", 1022),
        chunk_overhang=config.get("evaluation_holdout", {}).get(
            "chunk_overhang", 0
        ),
        truth_source=HOLDOUT_TRUTH_SOURCE,
    log:
        "logs/run_holdout_esm.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/evaluation/run_holdout_esm.py"


rule compare_holdout_methods:
    input:
        summaries=[
            f"{OUTPUT_DIR}/bench/holdout/esm/holdout_summary.json",
        ],
    output:
        compare_json=f"{OUTPUT_DIR}/bench/holdout/bench_compare.json",
    log:
        "logs/compare_holdout.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/evaluation/compare_holdout.py"
