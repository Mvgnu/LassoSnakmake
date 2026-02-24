rule summarize_orfs:
    input:
        fastas=expand(f"{OUTPUT_DIR}/orfs_{{genome}}.fasta", genome=GENOMES),
    output:
        tsv=f"{OUTPUT_DIR}/orf_summary.tsv",
    log:
        "logs/summarize_orfs.log",
    script:
        "../scripts/summarize_orfs.py"
