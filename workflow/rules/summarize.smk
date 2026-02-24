rule summarize_orfs:
    input:
        fastas=expand(f"{OUTPUT_DIR}/orfs_{{genome}}.fasta", genome=GENOMES),
    output:
        tsv=f"{OUTPUT_DIR}/orf_summary.tsv",
    log:
        "logs/summarize_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/summarize_orfs.py"
