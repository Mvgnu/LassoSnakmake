import glob
from pathlib import Path


DATASET_CFG = config.get("dataset", {})
DATASET_SOURCE_INPUT_DIR_RAW = DATASET_CFG.get("source_input_dir")
DATASET_USE_ALTERNATE_SOURCE = (
    DATASET_SOURCE_INPUT_DIR_RAW is not None
    and str(DATASET_SOURCE_INPUT_DIR_RAW).strip() != ""
)
DATASET_SOURCE_PREFIX = f"{OUTPUT_DIR}/dataset_source"


def _dataset_source_genbank_files(root_dir: str) -> list[str]:
    patterns = ["**/*.gbk", "**/*.gb", "**/*.gbff"]
    files: list[str] = []
    for pattern in patterns:
        files.extend(glob.glob(f"{root_dir}/{pattern}", recursive=True))
    unique_files = sorted({str(Path(path)) for path in files})
    return unique_files


def _dataset_source_genome_id(root_dir: str, gbk_path: str) -> str:
    path = Path(gbk_path)
    root = Path(root_dir)
    parent = path.parent
    raw = str(parent.name) if parent != root else str(path.stem)
    token = raw.strip()
    if token.lower() in {"", "na", "n/a", "nan", "null", "none"}:
        return f"dataset_source__{token.lower() or 'empty'}"
    return token


def _dataset_source_gbk_groups(root_dir: str) -> dict[str, list[str]]:
    grouped: dict[str, list[str]] = {}
    for path in _dataset_source_genbank_files(root_dir):
        genome_id = _dataset_source_genome_id(root_dir, path)
        grouped.setdefault(genome_id, []).append(str(path))
    return {
        str(genome_id): sorted(paths)
        for genome_id, paths in sorted(grouped.items())
    }


if DATASET_USE_ALTERNATE_SOURCE:
    DATASET_SOURCE_INPUT_DIR = str(DATASET_SOURCE_INPUT_DIR_RAW)
    DATASET_SOURCE_GBK_GROUPS = _dataset_source_gbk_groups(
        DATASET_SOURCE_INPUT_DIR
    )
    DATASET_SOURCE_LIMIT = int(DATASET_CFG.get("source_limit_gbks", 0))
    if DATASET_SOURCE_LIMIT > 0:
        limited_genome_ids = sorted(DATASET_SOURCE_GBK_GROUPS.keys())[
            :DATASET_SOURCE_LIMIT
        ]
        DATASET_SOURCE_GBK_GROUPS = {
            genome_id: DATASET_SOURCE_GBK_GROUPS[genome_id]
            for genome_id in limited_genome_ids
        }
    if not DATASET_SOURCE_GBK_GROUPS:
        raise ValueError(
            "dataset.source_input_dir did not yield any GenBank files for dataset generation"
        )
    DATASET_SOURCE_GENOME_IDS = sorted(DATASET_SOURCE_GBK_GROUPS.keys())
    DATASET_SOURCE_GENOME_IDS_TXT = f"{DATASET_SOURCE_PREFIX}/orfs/genome_ids.txt"

    rule dataset_ingest_genome_gbk:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            gbk_files=lambda wc: DATASET_SOURCE_GBK_GROUPS[wc.genome_id],
        output:
            contigs_fna=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.fna",
            contigs_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.tsv",
            cds_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.cds.tsv",
            status_json=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.ingest_status.json",
        params:
            fail_on_malformed_gbk=config.get("genome_ingest", {}).get(
                "fail_on_malformed_gbk", False
            ),
            genome_id_override=lambda wc: wc.genome_id,
            region_filter=DATASET_CFG.get("source_region_filter", {}),
        log:
            "logs/dataset_source/ingest_genomes/{genome_id}.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/genomes/ingest_genomes.py"


    rule dataset_ingest_genomes:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            part_contigs_fna=expand(
                f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.fna",
                genome_id=DATASET_SOURCE_GENOME_IDS,
            ),
            part_contigs_tsv=expand(
                f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.tsv",
                genome_id=DATASET_SOURCE_GENOME_IDS,
            ),
            part_cds_tsv=expand(
                f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.cds.tsv",
                genome_id=DATASET_SOURCE_GENOME_IDS,
            ),
            part_status_json=expand(
                f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.ingest_status.json",
                genome_id=DATASET_SOURCE_GENOME_IDS,
            ),
        output:
            contigs_fna=f"{DATASET_SOURCE_PREFIX}/genomes/contigs.fna",
            contigs_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/contigs.tsv",
            cds_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/cds.tsv",
            ingest_status_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/ingest_status.tsv",
        log:
            "logs/dataset_source/ingest_genomes.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/genomes/ingest_genomes.py"


    checkpoint dataset_list_orf_genomes:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            ingest_status_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/ingest_status.tsv",
        output:
            genome_ids_txt=DATASET_SOURCE_GENOME_IDS_TXT,
        log:
            "logs/dataset_source/list_orf_genomes.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/orfs/list_orf_genomes.py"


    def _dataset_orf_genome_ids(_wildcards):
        checkpoint_output = checkpoints.dataset_list_orf_genomes.get().output.genome_ids_txt
        genome_ids = [
            line.strip()
            for line in Path(str(checkpoint_output)).read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        if not genome_ids:
            raise ValueError("Dataset-source ORF genome list is empty")
        return genome_ids


    def _dataset_orf_tsv_shards(wildcards):
        return expand(
            f"{DATASET_SOURCE_PREFIX}/orfs/shards/{{genome_id}}.tsv",
            genome_id=_dataset_orf_genome_ids(wildcards),
        )


    def _dataset_orf_faa_shards(wildcards):
        return expand(
            f"{DATASET_SOURCE_PREFIX}/orfs/shards/{{genome_id}}.faa",
            genome_id=_dataset_orf_genome_ids(wildcards),
        )


    rule dataset_extract_orfs_genome:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            contigs_fna=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.fna",
            contigs_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.contigs.tsv",
            cds_tsv=f"{DATASET_SOURCE_PREFIX}/genomes/parts/{{genome_id}}.cds.tsv",
        output:
            orfs_faa=f"{DATASET_SOURCE_PREFIX}/orfs/shards/{{genome_id}}.faa",
            orfs_tsv=f"{DATASET_SOURCE_PREFIX}/orfs/shards/{{genome_id}}.tsv",
        params:
            min_aa=config.get("orf_harvesting", {}).get("min_aa", 20),
            max_aa=config.get("orf_harvesting", {}).get("max_aa", 300),
            include_cds=config.get("orf_harvesting", {}).get("include_cds", False),
            start_codons=config.get("orf_harvesting", {}).get(
                "start_codons", ["ATG", "GTG", "TTG"]
            ),
            genetic_table=config.get("genetic_table", 11),
        threads:
            config.get("orf_harvesting", {}).get("scheduler_cores", 1),
        log:
            "logs/dataset_source/extract_orfs/{genome_id}.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/orfs/extract_orfs.py"


    rule dataset_merge_orfs:
        input:
            shard_tsvs=_dataset_orf_tsv_shards,
            shard_faas=_dataset_orf_faa_shards,
        output:
            orfs_faa=f"{DATASET_SOURCE_PREFIX}/orfs/orfs.faa",
            orfs_tsv=f"{DATASET_SOURCE_PREFIX}/orfs/orfs.tsv",
        log:
            "logs/dataset_source/merge_orfs.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/orfs/merge_orf_shards.py"


    rule dataset_index_orfs:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            shard_tsvs=_dataset_orf_tsv_shards,
        output:
            db=f"{DATASET_SOURCE_PREFIX}/orfs/orf_index.sqlite",
            recurrence_tsv=f"{DATASET_SOURCE_PREFIX}/orfs/peptide_recurrence.tsv",
        log:
            "logs/dataset_source/index_orfs.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/orfs/index_orfs.py"


    DATASET_CONTIGS_FNA = f"{DATASET_SOURCE_PREFIX}/genomes/contigs.fna"
    DATASET_ORFS_TSV = f"{DATASET_SOURCE_PREFIX}/orfs/orfs.tsv"
    DATASET_ORF_DB = f"{DATASET_SOURCE_PREFIX}/orfs/orf_index.sqlite"
else:
    DATASET_CONTIGS_FNA = f"{OUTPUT_DIR}/genomes/contigs.fna"
    DATASET_ORFS_TSV = f"{OUTPUT_DIR}/orfs/orfs.tsv"
    DATASET_ORF_DB = f"{OUTPUT_DIR}/orfs/orf_index.sqlite"


rule generate_dataset:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        lab_csv=lambda wc: config.get("dataset", {}).get("lab_csv", f"{INPUT_DIR}/lab_core.csv"),
        orf_db=DATASET_ORF_DB,
        contigs_fna=DATASET_CONTIGS_FNA,
    output:
        fasta=f"{OUTPUT_DIR}/candidates/precursor_dataset.faa",
        tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
    params:
        min_core_aa=config.get("dataset", {}).get("min_core_aa", 6),
        nterm_extension_min_aa=config.get("dataset", {}).get("nterm_extension_min_aa", 0),
        nterm_extension_max_aa=config.get("dataset", {}).get("nterm_extension_max_aa", 1000000),
        cterm_extension_min_aa=config.get("dataset", {}).get("cterm_extension_min_aa", 0),
        cterm_extension_max_aa=config.get("dataset", {}).get("cterm_extension_max_aa", 1000000),
    log:
        "logs/generate_dataset.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/dataset/generate_dataset.py"
