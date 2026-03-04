rule extract_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
    output:
        orfs_faa=f"{OUTPUT_DIR}/orfs/orfs.faa",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
    params:
        min_aa=config.get("orf_harvesting", {}).get("min_aa", 20),
        max_aa=config.get("orf_harvesting", {}).get("max_aa", 300),
        include_cds=config.get("orf_harvesting", {}).get("include_cds", False),
        start_codons=config.get("orf_harvesting", {}).get("start_codons", ["ATG", "GTG", "TTG"]),
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/extract_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/extract_orfs.py"


rule index_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
    output:
        db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite",
        recurrence_tsv=f"{OUTPUT_DIR}/orfs/peptide_recurrence.tsv",
    log:
        "logs/index_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/index_orfs.py"


rule summarize_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
    output:
        tsv=f"{OUTPUT_DIR}/orfs/orf_summary.tsv",
    log:
        "logs/summarize_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/summarize_orfs.py"


rule report_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite",
    output:
        tsv=f"{OUTPUT_DIR}/orfs/interesting_orfs.tsv",
    params:
        min_reporting_genomes=config.get("orf_harvesting", {}).get(
            "min_reporting_genomes", 2
        ),
        min_reporting_aa=config.get("orf_harvesting", {}).get("min_reporting_aa", 30),
    log:
        "logs/report_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/report_orfs.py"
