from pathlib import Path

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
            cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
            ingest_status_tsv=f"{OUTPUT_DIR}/genomes/ingest_status.tsv",
        log:
            "logs/ingest_genomes.log",
        conda:
            "../envs/core.yaml",
        shell:
            r"""
            cp {input.consensus_fna} {output.contigs_fna}
            cp {input.consensus_tsv} {output.contigs_tsv}
            printf "cds_id\tgenome_id\tcontig_id\trecord_id\tstrand\tframe\tnt_start_cds\tnt_end_cds\tstart_codon_triplet\tstop_codon_triplet\tprotein_id\tlocus_tag\tgene\tsource_path\n" > {output.cds_tsv}
            printf "genome_id\tsource_path\tstatus\tcontigs_n\tcds_n\tskipped_cds_n\terror_message\n" > {output.ingest_status_tsv}
            """

else:
    GBK_BY_GENOME = {
        Path(path).stem: str(path)
        for path in GBK_FILES
    }
    if len(GBK_BY_GENOME) != len(GBK_FILES):
        raise ValueError(
            "genome_ingest GBK stems must be unique to run per-file ingest jobs"
        )
    INGEST_GENOME_IDS = sorted(GBK_BY_GENOME.keys())

    rule ingest_genome_gbk:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            gbk=lambda wc: GBK_BY_GENOME[wc.genome_id],
        output:
            contigs_fna=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.fna",
            contigs_tsv=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.tsv",
            cds_tsv=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.cds.tsv",
            status_json=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.ingest_status.json",
        params:
            fail_on_malformed_gbk=config.get("genome_ingest", {}).get(
                "fail_on_malformed_gbk", False
            ),
            region_filter=config.get("genome_ingest", {}).get("region_filter", {}),
        log:
            "logs/ingest_genomes/{genome_id}.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/genomes/ingest_genomes.py"


    rule ingest_genomes:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            part_contigs_fna=expand(
                f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.fna",
                genome_id=INGEST_GENOME_IDS,
            ),
            part_contigs_tsv=expand(
                f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.tsv",
                genome_id=INGEST_GENOME_IDS,
            ),
            part_cds_tsv=expand(
                f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.cds.tsv",
                genome_id=INGEST_GENOME_IDS,
            ),
            part_status_json=expand(
                f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.ingest_status.json",
                genome_id=INGEST_GENOME_IDS,
            ),
        output:
            contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
            contigs_tsv=f"{OUTPUT_DIR}/genomes/contigs.tsv",
            cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
            ingest_status_tsv=f"{OUTPUT_DIR}/genomes/ingest_status.tsv",
        log:
            "logs/ingest_genomes.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/genomes/ingest_genomes.py"
