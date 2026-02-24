rule generate_dataset:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        lab_csv=lambda wc: config.get("dataset", {}).get("lab_csv", f"{INPUT_DIR}/lab_core.csv"),
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        fasta=f"{OUTPUT_DIR}/candidates/precursor_dataset.faa",
        tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
    params:
        min_core_aa=config.get("dataset", {}).get("min_core_aa", 6),
        window_up_nt=config.get("dataset", {}).get("window_up_nt", 90),
        window_down_nt=config.get("dataset", {}).get("window_down_nt", 90),
        nterm_extension_min_aa=config.get("dataset", {}).get("nterm_extension_min_aa", 0),
        nterm_extension_max_aa=config.get("dataset", {}).get("nterm_extension_max_aa", 1000000),
        cterm_extension_min_aa=config.get("dataset", {}).get("cterm_extension_min_aa", 0),
        cterm_extension_max_aa=config.get("dataset", {}).get("cterm_extension_max_aa", 1000000),
    log:
        "logs/generate_dataset.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/generate_dataset.py"
