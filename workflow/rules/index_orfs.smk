rule index_orfs:
    input:
        fastas=expand(f"{OUTPUT_DIR}/orfs_{{genome}}.fasta", genome=GENOMES),
    output:
        db=f"{OUTPUT_DIR}/orf_index.sqlite",
    log:
        "logs/index_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/index_orfs.py"
