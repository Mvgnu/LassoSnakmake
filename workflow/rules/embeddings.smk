rule embed_candidates:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        fasta=f"{OUTPUT_DIR}/candidates/precursor_dataset.faa",
        tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
    output:
        embeddings_pt=f"{OUTPUT_DIR}/embeddings/candidate_embeddings.pt",
        embeddings_ids=f"{OUTPUT_DIR}/embeddings/candidate_ids.txt",
        meta_json=f"{OUTPUT_DIR}/embeddings/embeddings_meta.json",
    params:
        backend=config.get("embeddings", {}).get("backend", "aa_composition"),
        model=config.get("embeddings", {}).get("model", "facebook/esm2_t6_8M_UR50D"),
        layer=config.get("embeddings", {}).get("layer", -1),
        batch_size=config.get("embeddings", {}).get("batch_size", 32),
        max_residues=config.get("embeddings", {}).get("max_residues", 1022),
        chunk_stride=config.get("embeddings", {}).get("chunk_stride", 0),
        max_batch_residues=config.get("embeddings", {}).get("max_batch_residues", 12000),
        device=config.get("embeddings", {}).get("device", "cpu"),
        seed=config.get("seed", 42),
    log:
        "logs/embed_candidates.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/embed_candidates.py"
