from pathlib import Path


ORF_GENOME_IDS_TXT = f"{OUTPUT_DIR}/orfs/genome_ids.txt"


checkpoint list_orf_genomes:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ingest_status_tsv=f"{OUTPUT_DIR}/genomes/ingest_status.tsv",
    output:
        genome_ids_txt=ORF_GENOME_IDS_TXT,
    log:
        "logs/orfs/list_orf_genomes.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/list_orf_genomes.py"


def _orf_genome_ids(_wildcards):
    checkpoint_output = checkpoints.list_orf_genomes.get().output.genome_ids_txt
    genome_ids = [
        line.strip()
        for line in Path(str(checkpoint_output)).read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not genome_ids:
        raise ValueError("ORF genome list is empty")
    return genome_ids


def _orf_tsv_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
        genome_id=_orf_genome_ids(wildcards),
    )


def _orf_faa_shards(wildcards):
    return expand(
        f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.faa",
        genome_id=_orf_genome_ids(wildcards),
    )


rule extract_orfs_genome:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        contigs_fna=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.contigs.tsv",
        cds_tsv=f"{OUTPUT_DIR}/genomes/parts/{{genome_id}}.cds.tsv",
    output:
        orfs_faa=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.faa",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/shards/{{genome_id}}.tsv",
    params:
        min_aa=config.get("orf_harvesting", {}).get("min_aa", 20),
        max_aa=config.get("orf_harvesting", {}).get("max_aa", 300),
        include_cds=config.get("orf_harvesting", {}).get("include_cds", False),
        start_codons=config.get("orf_harvesting", {}).get("start_codons", ["ATG", "GTG", "TTG"]),
        genetic_table=config.get("genetic_table", 11),
    threads:
        config.get("orf_harvesting", {}).get("scheduler_cores", 1),
    log:
        "logs/orfs/extract_orfs/{genome_id}.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/extract_orfs.py"


rule merge_orfs:
    input:
        shard_tsvs=_orf_tsv_shards,
        shard_faas=_orf_faa_shards,
    output:
        orfs_faa=f"{OUTPUT_DIR}/orfs/orfs.faa",
        orfs_tsv=f"{OUTPUT_DIR}/orfs/orfs.tsv",
    log:
        "logs/orfs/merge_orfs.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/orfs/merge_orf_shards.py"


rule index_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        shard_tsvs=_orf_tsv_shards,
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
        shard_tsvs=_orf_tsv_shards,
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
        recurrence_tsv=f"{OUTPUT_DIR}/orfs/peptide_recurrence.tsv",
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


if config.get("orf_harvesting", {}).get("recurrence_blast", {}).get("enabled", False):
    rule blast_recurrence_peptides:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            recurrence_tsv=f"{OUTPUT_DIR}/orfs/interesting_orfs.tsv",
        output:
            queries_tsv=f"{OUTPUT_DIR}/orfs/peptide_recurrence_blast_queries.tsv",
            hits_tsv=f"{OUTPUT_DIR}/orfs/peptide_recurrence_blast_hits.tsv",
        params:
            min_occurrence_count=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "min_occurrence_count", 20
            ),
            containment_identity_fraction=config.get("orf_harvesting", {}).get(
                "recurrence_blast", {}
            ).get("containment_identity_fraction", 0.8),
            batch_size=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "batch_size", 5
            ),
            top_hits=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "top_hits", 5
            ),
            program=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "program", "blastp"
            ),
            database=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "database", "nr"
            ),
            url=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "url", "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
            ),
            tool=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "tool", "LabRotation2026"
            ),
            email=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "email"
            ),
            submit_interval_seconds=config.get("orf_harvesting", {}).get(
                "recurrence_blast", {}
            ).get("submit_interval_seconds", 10),
            poll_interval_seconds=config.get("orf_harvesting", {}).get(
                "recurrence_blast", {}
            ).get("poll_interval_seconds", 60),
            max_wait_minutes=config.get("orf_harvesting", {}).get("recurrence_blast", {}).get(
                "max_wait_minutes", 180
            ),
        log:
            "logs/orfs/blast_recurrence_peptides.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/orfs/blast_recurrence_peptides.py"
