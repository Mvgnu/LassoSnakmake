rule map_peptides_to_orfs:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        peptides_tsv=lambda wc: (
            f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv"
            if str(config.get("peptide_mapping", {}).get("source", "dataset")) == "dataset"
            else str(config.get("peptide_mapping", {}).get("query_tsv", ""))
        ),
        orf_db=f"{OUTPUT_DIR}/orfs/orf_index.sqlite",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        occurrences_tsv=f"{OUTPUT_DIR}/mapping/candidate_occurrences.tsv",
        windows_fna=f"{OUTPUT_DIR}/mapping/candidate_windows.fna",
    log:
        "logs/map_peptides_to_orfs.log",
    params:
        source=config.get("peptide_mapping", {}).get("source", "dataset"),
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/mapping/map_peptides_to_orfs.py"
