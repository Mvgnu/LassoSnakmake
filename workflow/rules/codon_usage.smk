rule build_codon_usage:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        gbks=lambda wc: GBK_FILES,
        orfs_tsv=lambda wc: f"{OUTPUT_DIR}/orfs/orfs.tsv"
        if str(config.get("conservation", {}).get("codon_usage_basis", "cds")) == "six_frame_highconf"
        else [],
    output:
        codon_usage_json=f"{OUTPUT_DIR}/genomes/codon_usage.json",
    params:
        basis=config.get("conservation", {}).get("codon_usage_basis", "cds"),
        scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
        pseudocount=config.get("conservation", {}).get("codon_usage_pseudocount", 1.0),
        six_frame_min_aa=config.get("codon_usage", {}).get("six_frame_highconf_min_aa", 90),
        six_frame_max_aa=config.get("codon_usage", {}).get("six_frame_highconf_max_aa", 600),
        genetic_table=11,
    log:
        "logs/build_codon_usage.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/build_codon_usage.py"
