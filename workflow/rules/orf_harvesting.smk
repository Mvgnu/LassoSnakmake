rule extract_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        gbks=lambda wc: GBK_FILES,
    output:
        orfs_faa=f"{OUTPUT_DIR}/orfs/orfs.faa",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
    params:
        min_aa=config.get("orf_harvesting", {}).get("min_aa", 20),
        max_aa=config.get("orf_harvesting", {}).get("max_aa", 300),
        include_cds=config.get("orf_harvesting", {}).get("include_cds", False),
        start_codons=config.get("orf_harvesting", {}).get("start_codons", ["ATG", "GTG", "TTG"]),
    log:
        "logs/extract_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/extract_orfs.py"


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
        "../scripts/index_orfs.py"
