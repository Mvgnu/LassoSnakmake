HOLDOUT_CONFIG = config.get("evaluation_holdout", {})
HOLDOUT_TRUTH_SOURCE = str(
    HOLDOUT_CONFIG.get("truth_source", "validated_faa")
).strip().lower()
HOLDOUT_ESM_ENABLED = bool(HOLDOUT_CONFIG.get("esm_enabled", True))
HOLDOUT_HMM_ENABLED = bool(HOLDOUT_CONFIG.get("hmm_enabled", False))
HOLDOUT_BLAST_ENABLED = bool(HOLDOUT_CONFIG.get("blast_enabled", False))
HOLDOUT_VALIDATED_FAA = HOLDOUT_CONFIG.get(
    "validated_faa", f"{INPUT_DIR}/validated_precursors.faa"
)
HOLDOUT_SUMMARY_INPUTS = []
if HOLDOUT_ESM_ENABLED:
    HOLDOUT_SUMMARY_INPUTS.append(f"{OUTPUT_DIR}/bench/holdout/esm/holdout_summary.json")
if HOLDOUT_HMM_ENABLED:
    HOLDOUT_SUMMARY_INPUTS.append(f"{OUTPUT_DIR}/bench/holdout/hmm/holdout_summary.json")
if HOLDOUT_BLAST_ENABLED:
    HOLDOUT_SUMMARY_INPUTS.append(f"{OUTPUT_DIR}/bench/holdout/blast/holdout_summary.json")
if not HOLDOUT_SUMMARY_INPUTS:
    raise ValueError("evaluation_holdout requires at least one enabled method")


rule make_holdout_cases:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
        orf_db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=HOLDOUT_VALIDATED_FAA
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
    params:
        window_nt=config.get("evaluation_holdout", {}).get("window_nt", 20000),
        search_scope=config.get("evaluation_holdout", {}).get(
            "search_scope", "genome_wide"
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
        shard_tsvs=_orf_tsv_shards,
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=HOLDOUT_VALIDATED_FAA
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        topk_tsv=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_topk.tsv",
        top_hits_tsv=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_top_hits.tsv",
        candidates_tsv=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_candidates.tsv",
        summary_json=f"{OUTPUT_DIR}/bench/holdout/esm/holdout_summary.json",
    params:
        method=config.get("evaluation_holdout", {}).get("method", "esm_cosine_loo"),
        cluster_hits=config.get("evaluation_holdout", {}).get("cluster_hits", False),
        top_k_candidates=config.get("evaluation_holdout", {}).get(
            "top_k_candidates", 10
        ),
        reference_top_n=config.get("evaluation_holdout", {}).get("reference_top_n", 5),
        search_scope=config.get("evaluation_holdout", {}).get(
            "search_scope", "genome_wide"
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


rule run_holdout_hmm:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
        shard_tsvs=_orf_tsv_shards,
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=HOLDOUT_VALIDATED_FAA
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        topk_tsv=f"{OUTPUT_DIR}/bench/holdout/hmm/holdout_topk.tsv",
        top_hits_tsv=f"{OUTPUT_DIR}/bench/holdout/hmm/holdout_top_hits.tsv",
        summary_json=f"{OUTPUT_DIR}/bench/holdout/hmm/holdout_summary.json",
    params:
        method=HOLDOUT_CONFIG.get("hmm_method", "hmm_loo"),
        cluster_hits=HOLDOUT_CONFIG.get("cluster_hits", False),
        top_k_candidates=HOLDOUT_CONFIG.get("top_k_candidates", 10),
        reference_top_n=HOLDOUT_CONFIG.get("reference_top_n", 5),
        search_scope=HOLDOUT_CONFIG.get("search_scope", "genome_wide"),
        truth_source=HOLDOUT_TRUTH_SOURCE,
        hmmbuild_bin=HOLDOUT_CONFIG.get("hmmbuild_bin", "hmmbuild"),
        mafft_bin=HOLDOUT_CONFIG.get("mafft_bin", "mafft"),
        hmmsearch_bin=HOLDOUT_CONFIG.get("hmmsearch_bin", "hmmsearch"),
    log:
        "logs/run_holdout_hmm.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/evaluation/run_holdout_hmm.py"


rule run_holdout_blast:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        cases_tsv=f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv",
        shard_tsvs=_orf_tsv_shards,
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if HOLDOUT_TRUTH_SOURCE == "dataset"
        else [],
        validated_faa=HOLDOUT_VALIDATED_FAA
        if HOLDOUT_TRUTH_SOURCE == "validated_faa"
        else [],
    output:
        topk_tsv=f"{OUTPUT_DIR}/bench/holdout/blast/holdout_topk.tsv",
        top_hits_tsv=f"{OUTPUT_DIR}/bench/holdout/blast/holdout_top_hits.tsv",
        summary_json=f"{OUTPUT_DIR}/bench/holdout/blast/holdout_summary.json",
    params:
        method=HOLDOUT_CONFIG.get("blast_method", "blastp_loo"),
        cluster_hits=HOLDOUT_CONFIG.get("cluster_hits", False),
        top_k_candidates=HOLDOUT_CONFIG.get("top_k_candidates", 10),
        reference_top_n=HOLDOUT_CONFIG.get("reference_top_n", 5),
        search_scope=HOLDOUT_CONFIG.get("search_scope", "genome_wide"),
        truth_source=HOLDOUT_TRUTH_SOURCE,
        blastp_bin=HOLDOUT_CONFIG.get("blastp_bin", "blastp"),
    log:
        "logs/run_holdout_blast.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/evaluation/run_holdout_blast.py"


rule compare_holdout_methods:
    input:
        summaries=HOLDOUT_SUMMARY_INPUTS,
        topk=(
            ([f"{OUTPUT_DIR}/bench/holdout/esm/holdout_topk.tsv"] if HOLDOUT_ESM_ENABLED else [])
            + ([f"{OUTPUT_DIR}/bench/holdout/hmm/holdout_topk.tsv"] if HOLDOUT_HMM_ENABLED else [])
            + ([f"{OUTPUT_DIR}/bench/holdout/blast/holdout_topk.tsv"] if HOLDOUT_BLAST_ENABLED else [])
        ),
    output:
        compare_json=f"{OUTPUT_DIR}/bench/holdout/bench_compare.json",
    log:
        "logs/compare_holdout.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/evaluation/compare_holdout.py"
