rule ingest_genomes:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        gbks=lambda wc: GBK_FILES,
    output:
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
    log:
        "logs/ingest_genomes.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/ingest_genomes.py"
