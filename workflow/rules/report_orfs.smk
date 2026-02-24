rule report_orfs:
    input:
        db=f"{OUTPUT_DIR}/orf_index.sqlite",
    output:
        tsv=f"{OUTPUT_DIR}/interesting_orfs.tsv",
    log:
        "logs/report_orfs.log",
    params:
        min_reporting_genomes=2,
    script:
        "../scripts/report_orfs.py"
