rule make_holdout_cases:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        validated_faa=lambda wc: config.get("evaluation_holdout", {}).get(
            "validated_faa", f"{INPUT_DIR}/validated_precursors.faa"
        ),
    output:
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
    params:
        window_nt=config.get("evaluation_holdout", {}).get("window_nt", 20000),
        limit_gbks=config.get("evaluation_holdout", {}).get("limit_gbks", 0),
        limit_loci=config.get("evaluation_holdout", {}).get("limit_loci", 0),
    log:
        "logs/make_holdout_cases.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/make_holdout_cases.py"


rule run_holdout_identity:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
        validated_faa=lambda wc: config.get("evaluation_holdout", {}).get(
            "validated_faa", f"{INPUT_DIR}/validated_precursors.faa"
        ),
    output:
        topk_tsv=f"{OUTPUT_DIR}/bench/holdout/identity/holdout_topk.tsv",
        summary_json=f"{OUTPUT_DIR}/bench/holdout/identity/holdout_summary.json",
    params:
        method=config.get("evaluation_holdout", {}).get("method", "identity_loo"),
        cluster_hits=config.get("evaluation_holdout", {}).get("cluster_hits", False),
    log:
        "logs/run_holdout_identity.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/run_holdout_identity.py"


rule compare_holdout_methods:
    input:
        summaries=[
            f"{OUTPUT_DIR}/bench/holdout/identity/holdout_summary.json",
        ],
    output:
        compare_json=f"{OUTPUT_DIR}/bench/holdout/bench_compare.json",
    log:
        "logs/compare_holdout.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/compare_holdout.py"
