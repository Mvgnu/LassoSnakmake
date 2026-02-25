USE_GENOTYPING_CONSENSUS = bool(config.get("genotyping", {}).get("enabled", False)) and (
    str(config.get("genotyping", {}).get("mode", "variants_only")) == "emit_consensus_contigs"
)


if USE_GENOTYPING_CONSENSUS:

    rule ingest_genomes:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            consensus_fna=f"{OUTPUT_DIR}/genotyping/consensus/contigs.fna",
            consensus_tsv=f"{OUTPUT_DIR}/genotyping/consensus/contigs.tsv",
        output:
            contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
            contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
        log:
            "logs/ingest_genomes.log",
        conda:
            "../envs/core.yaml",
        shell:
            r"""
            cp {input.consensus_fna} {output.contigs_fna}
            cp {input.consensus_tsv} {output.contigs_tsv}
            """

else:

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
