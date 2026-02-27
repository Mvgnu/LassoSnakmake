rule validate_config:
    output:
        normalized=f"{OUTPUT_DIR}/provenance/config.normalized.yaml",
    params:
        schema="workflow/config.schema.yaml",
        config_obj=config,
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/core/validate_config.py"


rule write_manifest:
    input:
        normalized=f"{OUTPUT_DIR}/provenance/config.normalized.yaml",
    output:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
    params:
        input_globs=lambda wc: [
            f"{INPUT_DIR}/*.gbk",
            f"{INPUT_DIR}/*.fna",
            f"{INPUT_DIR}/*.gff",
            str(config.get("dataset", {}).get("lab_csv", "")),
            str(config.get("peptide_mapping", {}).get("query_tsv", "")),
            str(config.get("scoring", {}).get("hmm_profile", "")),
            str(config.get("scoring", {}).get("hmm_build_faa", "")),
            str(config.get("scoring", {}).get("esm_reference_pt", "")),
            str(config.get("scoring", {}).get("esm_reference_ids", "")),
            str(config.get("evaluation_holdout", {}).get("validated_faa", "")),
            str(config.get("genotyping", {}).get("samples_tsv", "")),
            str(config.get("genotyping", {}).get("reference_fna", "")),
            str(config.get("genotyping", {}).get("reference_gbk", "")),
        ],
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/core/write_manifest.py"
