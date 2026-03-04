rule stochastic_probe_decoys:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orf_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
        positive_faa=lambda wc: config.get("probe_validation", {}).get("positive_faa")
        if config.get("probe_validation", {}).get("positive_source", "dataset") == "fasta"
        else [],
    output:
        scores_tsv=f"{OUTPUT_DIR}/probe/stochastic_probe_scores.tsv",
        summary_json=f"{OUTPUT_DIR}/probe/stochastic_probe_summary.json",
    params:
        positive_source=config.get("probe_validation", {}).get("positive_source", "dataset"),
        n_decoys=config.get("probe_validation", {}).get("n_decoys", 2000),
        min_aa=config.get("probe_validation", {}).get("min_aa", 20),
        max_aa=config.get("probe_validation", {}).get("max_aa", 120),
        top_n=config.get("probe_validation", {}).get("top_n", 5),
        backend=config.get("probe_validation", {}).get("backend", "aa_composition"),
        model=config.get("probe_validation", {}).get("model", "facebook/esm2_t6_8M_UR50D"),
        layer=config.get("probe_validation", {}).get("layer", -1),
        batch_size=config.get("probe_validation", {}).get("batch_size", 32),
        max_residues=config.get("probe_validation", {}).get("max_residues", 1022),
        chunk_stride=config.get("probe_validation", {}).get("chunk_stride", 0),
        max_batch_residues=config.get("probe_validation", {}).get("max_batch_residues", 12000),
        device=config.get("probe_validation", {}).get("device", "cpu"),
        seed=config.get("seed", 42),
    log:
        "logs/stochastic_probe_decoys.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/evaluation/stochastic_probe_decoys.py"
