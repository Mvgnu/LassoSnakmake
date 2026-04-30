CONSERVATION_CFG = config.get("conservation", {})
DATASET_CFG = config.get("dataset", {})

CONSERVATION_SELECTION_SOURCE = str(
    CONSERVATION_CFG.get("selection_source", "ranking")
).strip()
CONSERVATION_SHUFFLE_MODE = str(
    CONSERVATION_CFG.get("shuffle_mode", "within_aa_permutation")
).strip()
CONSERVATION_WEIGHTED_MODE = (
    CONSERVATION_SHUFFLE_MODE == "weighted_synonymous_replacement"
)
CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED = bool(
    CONSERVATION_CFG.get("reference_family_baseline_enabled", False)
)
CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED = bool(
    CONSERVATION_CFG.get("reference_family_null_baseline_enabled", False)
)

DATASET_SOURCE_INPUT_DIR_RAW = DATASET_CFG.get("source_input_dir")
DATASET_USE_ALTERNATE_SOURCE = (
    DATASET_SOURCE_INPUT_DIR_RAW is not None
    and str(DATASET_SOURCE_INPUT_DIR_RAW).strip() != ""
)
DATASET_FAMILY_ORF_DB = (
    f"{OUTPUT_DIR}/dataset_source/orfs/orf_index.sqlite"
    if DATASET_USE_ALTERNATE_SOURCE
    else f"{OUTPUT_DIR}/orfs/orf_index.sqlite"
)
DATASET_FAMILY_CONTIGS_FNA = (
    f"{OUTPUT_DIR}/dataset_source/genomes/contigs.fna"
    if DATASET_USE_ALTERNATE_SOURCE
    else f"{OUTPUT_DIR}/genomes/contigs.fna"
)
DATASET_FAMILY_CONTIGS_TSV = (
    f"{OUTPUT_DIR}/dataset_source/genomes/contigs.tsv"
    if DATASET_USE_ALTERNATE_SOURCE
    else f"{OUTPUT_DIR}/genomes/contigs.tsv"
)
DATASET_FAMILY_CDS_TSV = (
    f"{OUTPUT_DIR}/dataset_source/genomes/cds.tsv"
    if DATASET_USE_ALTERNATE_SOURCE
    else f"{OUTPUT_DIR}/genomes/cds.tsv"
)
DATASET_FAMILY_CODON_USAGE_JSON = (
    f"{OUTPUT_DIR}/dataset_source/genomes/codon_usage.json"
    if DATASET_USE_ALTERNATE_SOURCE
    else f"{OUTPUT_DIR}/genomes/codon_usage.json"
)


if (
    DATASET_USE_ALTERNATE_SOURCE
    and CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
    and CONSERVATION_WEIGHTED_MODE
):

    rule build_dataset_family_codon_usage:
        input:
            manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
            ingest_status_tsv=f"{OUTPUT_DIR}/dataset_source/genomes/ingest_status.tsv",
            orfs_tsv=f"{OUTPUT_DIR}/dataset_source/orfs/orfs.tsv"
            if str(
                config.get("conservation", {}).get("codon_usage_basis", "cds")
            )
            == "six_frame_highconf"
            else [],
        output:
            codon_usage_json=DATASET_FAMILY_CODON_USAGE_JSON,
        params:
            basis=config.get("conservation", {}).get("codon_usage_basis", "cds"),
            scope=config.get("conservation", {}).get("codon_usage_scope", "per_genome"),
            pseudocount=config.get("conservation", {}).get(
                "codon_usage_pseudocount", 1.0
            ),
            genetic_table=config.get("genetic_table", 11),
        log:
            "logs/dataset_source/build_codon_usage.log",
        conda:
            "../envs/core.yaml",
        script:
            "../scripts/conservation/build_codon_usage.py"


rule check_conservation:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv"
        if CONSERVATION_SELECTION_SOURCE == "ranking"
        and config.get("ranking", {}).get("enabled", True)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv"
        if CONSERVATION_SELECTION_SOURCE == "esm_orf_scores"
        and config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        orf_db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if (
            CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED
            or CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        )
        and str(config.get("conservation", {}).get("reference_family_source", "dataset"))
        == "dataset"
        else [],
        family_orf_db=lambda wc: DATASET_FAMILY_ORF_DB
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        else [],
        family_contigs_fna=lambda wc: DATASET_FAMILY_CONTIGS_FNA
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        else [],
        reference_family_faa=lambda wc: config.get("conservation", {}).get(
            "reference_family_faa"
        )
        if CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED
        and str(config.get("conservation", {}).get("reference_family_source", "dataset"))
        == "validated_faa"
        else [],
        codon_usage_json=lambda wc: f"{OUTPUT_DIR}/genomes/codon_usage.json"
        if CONSERVATION_WEIGHTED_MODE
        else [],
        family_codon_usage_json=lambda wc: DATASET_FAMILY_CODON_USAGE_JSON
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        and CONSERVATION_WEIGHTED_MODE
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/conservation/conservation_metrics.tsv",
    params:
        shuffle_iterations=config.get("conservation", {}).get("shuffle_iterations", 50),
        top_n=config.get("conservation", {}).get("top_n", 50),
        selection_scope=config.get("conservation", {}).get("selection_scope", "global"),
        seed=config.get("seed", 42),
        genetic_table=config.get("genetic_table", 11),
        shuffle_mode=CONSERVATION_SHUFFLE_MODE,
        codon_usage_scope=config.get("conservation", {}).get(
            "codon_usage_scope", "per_genome"
        ),
        reference_family_baseline_enabled=CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED,
        reference_family_null_baseline_enabled=CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED,
        reference_family_source=config.get("conservation", {}).get(
            "reference_family_source", "dataset"
        ),
        reference_family_metric=config.get("conservation", {}).get(
            "reference_family_metric", "top_n_mean_identity"
        ),
        reference_family_top_n=config.get("conservation", {}).get(
            "reference_family_top_n", 5
        ),
        selection_source=CONSERVATION_SELECTION_SOURCE,
        esm_score_mode=config.get("scoring", {}).get("esm_score_mode", "top_n_mean"),
    log:
        "logs/check_conservation.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/conservation/check_conservation.py"


rule check_conservation_frameaware:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/retrieved_orfs.tsv"
        if CONSERVATION_SELECTION_SOURCE == "ranking"
        and config.get("ranking", {}).get("enabled", True)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_orf_scores.tsv"
        if CONSERVATION_SELECTION_SOURCE == "esm_orf_scores"
        and config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        orf_db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        dataset_tsv=lambda wc: f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
        if (
            CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED
            or CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        )
        and str(config.get("conservation", {}).get("reference_family_source", "dataset"))
        == "dataset"
        else [],
        family_orf_db=lambda wc: DATASET_FAMILY_ORF_DB
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        else [],
        family_contigs_fna=lambda wc: DATASET_FAMILY_CONTIGS_FNA
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        else [],
        reference_family_faa=lambda wc: config.get("conservation", {}).get(
            "reference_family_faa"
        )
        if CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED
        and str(config.get("conservation", {}).get("reference_family_source", "dataset"))
        == "validated_faa"
        else [],
        codon_usage_json=lambda wc: f"{OUTPUT_DIR}/genomes/codon_usage.json"
        if CONSERVATION_WEIGHTED_MODE
        else [],
        family_codon_usage_json=lambda wc: DATASET_FAMILY_CODON_USAGE_JSON
        if CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED
        and CONSERVATION_WEIGHTED_MODE
        else [],
    output:
        tsv=f"{OUTPUT_DIR}/conservation/conservation_frameaware_metrics.tsv",
    params:
        shuffle_iterations=config.get("conservation", {}).get("shuffle_iterations", 50),
        top_n=config.get("conservation", {}).get("top_n", 50),
        selection_scope=config.get("conservation", {}).get("selection_scope", "global"),
        seed=config.get("seed", 42),
        genetic_table=config.get("genetic_table", 11),
        shuffle_mode=CONSERVATION_SHUFFLE_MODE,
        codon_usage_scope=config.get("conservation", {}).get(
            "codon_usage_scope", "per_genome"
        ),
        reference_family_baseline_enabled=CONSERVATION_REFERENCE_FAMILY_BASELINE_ENABLED,
        reference_family_null_baseline_enabled=CONSERVATION_REFERENCE_FAMILY_NULL_BASELINE_ENABLED,
        reference_family_source=config.get("conservation", {}).get(
            "reference_family_source", "dataset"
        ),
        reference_family_metric=config.get("conservation", {}).get(
            "reference_family_metric", "top_n_mean_identity"
        ),
        reference_family_top_n=config.get("conservation", {}).get(
            "reference_family_top_n", 5
        ),
        null_basis=config.get("conservation", {}).get(
            "frameaware_null_basis", "frame_agnostic_other_frames"
        ),
        other_frame_selection=config.get("conservation", {}).get(
            "frameaware_other_frame_selection", "cycle"
        ),
        selection_source=CONSERVATION_SELECTION_SOURCE,
        esm_score_mode=config.get("scoring", {}).get("esm_score_mode", "top_n_mean"),
    log:
        "logs/check_conservation_frameaware.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/conservation/check_conservation_frameaware.py"
