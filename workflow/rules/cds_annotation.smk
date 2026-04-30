import json


CDS_ANNOTATION_CFG = config.get("cds_annotation", {})
CDS_ANNOTATION_REFERENCE_CFG = CDS_ANNOTATION_CFG.get("reference", {})
CDS_ANNOTATION_IMPORTED_CFG = CDS_ANNOTATION_REFERENCE_CFG.get("imported", {})
CDS_ANNOTATION_PYRODIGAL_CFG = CDS_ANNOTATION_REFERENCE_CFG.get("pyrodigal", {})
CDS_ANNOTATION_BAKTA_CFG = CDS_ANNOTATION_REFERENCE_CFG.get("bakta", {})
CDS_ANNOTATION_PGAP_CFG = CDS_ANNOTATION_REFERENCE_CFG.get("pgap_import", {})
CDS_ANNOTATION_LIBRARIES_CFG = CDS_ANNOTATION_CFG.get("libraries", {})


def _cds_annotation_rank(values, token: str) -> int:
    ordered = [str(value) for value in list(values)]
    try:
        return ordered.index(token) + 1
    except ValueError:
        return len(ordered) + 100


def _cds_annotation_protein_libraries_json() -> str:
    libraries = CDS_ANNOTATION_LIBRARIES_CFG.get("proteins", [])
    return json.dumps(list(libraries))


def _cds_annotation_hmms_json() -> str:
    hmms = CDS_ANNOTATION_LIBRARIES_CFG.get("hmms", [])
    return json.dumps(list(hmms))


def _cds_annotation_protein_library_paths() -> list[str]:
    return [
        str(entry.get("path"))
        for entry in list(CDS_ANNOTATION_LIBRARIES_CFG.get("proteins", []))
        if isinstance(entry, dict) and str(entry.get("path", "")).strip()
    ]


def _cds_annotation_hmm_library_paths() -> list[str]:
    return [
        str(entry.get("path"))
        for entry in list(CDS_ANNOTATION_LIBRARIES_CFG.get("hmms", []))
        if isinstance(entry, dict) and str(entry.get("path", "")).strip()
    ]


def _cds_annotation_cluster_identity_threshold() -> float:
    values: list[float] = []
    for entry in list(CDS_ANNOTATION_LIBRARIES_CFG.get("proteins", [])):
        if not isinstance(entry, dict):
            continue
        use_for = {str(value).strip() for value in list(entry.get("use_for", []))}
        if "conservation_anchor" not in use_for:
            continue
        try:
            values.append(float(entry.get("min_identity", 0.9)))
        except (TypeError, ValueError):
            continue
    return min(values) if values else 0.9


def _cds_annotation_cluster_query_cov_threshold() -> float:
    values: list[float] = []
    for entry in list(CDS_ANNOTATION_LIBRARIES_CFG.get("proteins", [])):
        if not isinstance(entry, dict):
            continue
        use_for = {str(value).strip() for value in list(entry.get("use_for", []))}
        if "conservation_anchor" not in use_for:
            continue
        try:
            values.append(float(entry.get("min_query_cov", 0.8)))
        except (TypeError, ValueError):
            continue
    return min(values) if values else 0.8


def _cds_annotation_bakta_structure_source() -> str:
    if bool(CDS_ANNOTATION_BAKTA_CFG.get("use_regions_from_structural_catalog", True)):
        return "bakta_regions"
    return "pyrodigal"


def _cds_annotation_bakta_structure_rank() -> int:
    return _cds_annotation_rank(
        CDS_ANNOTATION_CFG.get("precedence", {}).get(
            "structure",
            ["imported_curated", "pgap_import", "bakta_regions", "pyrodigal", "homology_rescued", "genome_ingest"],
        ),
        _cds_annotation_bakta_structure_source(),
    )


rule cds_annotation_normalize_sources:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ingest_cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
    output:
        normalized_sources_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/normalized_sources.tsv",
    params:
        mode=CDS_ANNOTATION_CFG.get("mode", "import_only"),
        prefer_imported_structural=CDS_ANNOTATION_REFERENCE_CFG.get("prefer_imported_structural", True),
        imported_gbk=CDS_ANNOTATION_IMPORTED_CFG.get("gbk", None),
        imported_gff3=CDS_ANNOTATION_IMPORTED_CFG.get("gff3", None),
        imported_cds_tsv=CDS_ANNOTATION_IMPORTED_CFG.get("cds_tsv", None),
        reference_gbk=config.get("genotyping", {}).get("reference_gbk", None),
        structure_precedence=CDS_ANNOTATION_CFG.get("precedence", {}).get(
            "structure",
            ["imported_curated", "pgap_import", "bakta_regions", "pyrodigal", "homology_rescued", "genome_ingest"],
        ),
        annotation_precedence=CDS_ANNOTATION_CFG.get("precedence", {}).get(
            "annotation",
            ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
        ),
    log:
        "logs/cds_annotation_normalize_sources.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/normalize_cds_sources.py"


rule cds_annotation_import_structural_tsv:
    input:
        normalized_sources_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/normalized_sources.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.tsv_import.tsv",
    params:
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/cds_annotation_import_structural_tsv.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/import_structural_tsv.py"


rule cds_annotation_import_structural_genbank:
    input:
        normalized_sources_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/normalized_sources.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.gbk_import.tsv",
    params:
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/cds_annotation_import_structural_genbank.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/import_structural_genbank.py"


rule cds_annotation_import_structural_gff3:
    input:
        normalized_sources_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/normalized_sources.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.gff3_import.tsv",
    params:
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/cds_annotation_import_structural_gff3.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/import_structural_gff3.py"


rule cds_annotation_call_pyrodigal:
    input:
        normalized_sources_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/normalized_sources.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.pyrodigal.tsv",
    params:
        enabled=CDS_ANNOTATION_PYRODIGAL_CFG.get("enabled", False),
        mode=CDS_ANNOTATION_CFG.get("mode", "import_only"),
        pyrodigal_mode=CDS_ANNOTATION_PYRODIGAL_CFG.get("mode", "single"),
        translation_table=CDS_ANNOTATION_PYRODIGAL_CFG.get("translation_table", "auto"),
        min_gene_nt=CDS_ANNOTATION_PYRODIGAL_CFG.get("min_gene_nt", 90),
        mask_unknown_regions=CDS_ANNOTATION_PYRODIGAL_CFG.get("mask_unknown_regions", True),
        closed_ends=CDS_ANNOTATION_PYRODIGAL_CFG.get("closed_ends", False),
        training_file=CDS_ANNOTATION_PYRODIGAL_CFG.get("training_file", None),
        default_translation_table=config.get("genetic_table", 11),
        structure_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "structure",
                ["imported_curated", "pgap_import", "bakta_regions", "pyrodigal", "homology_rescued", "genome_ingest"],
            ),
            "pyrodigal",
        ),
        annotation_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "annotation",
                ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
            ),
            "pyrodigal",
        ),
    log:
        "logs/cds_annotation_call_pyrodigal.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/call_cds_pyrodigal.py"


rule cds_annotation_import_pgap_annotation:
    input:
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.pgap_import.tsv",
    params:
        enabled=CDS_ANNOTATION_PGAP_CFG.get("enabled", False),
        pgap_gbk=CDS_ANNOTATION_PGAP_CFG.get("gbk", None),
        pgap_gff3=CDS_ANNOTATION_PGAP_CFG.get("gff3", None),
        genetic_table=config.get("genetic_table", 11),
        structure_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "structure",
                ["imported_curated", "pgap_import", "bakta_regions", "pyrodigal", "homology_rescued", "genome_ingest"],
            ),
            "pgap_import",
        ),
        annotation_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "annotation",
                ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
            ),
            "pgap_import",
        ),
    log:
        "logs/cds_annotation_import_pgap_annotation.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/import_pgap_annotation.py"


rule cds_annotation_merge_structural_candidates_seed:
    input:
        candidate_tsvs=[
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.tsv_import.tsv",
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.gbk_import.tsv",
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.gff3_import.tsv",
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.pgap_import.tsv",
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.pyrodigal.tsv",
        ],
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.seed.tsv",
    log:
        "logs/cds_annotation_merge_structural_candidates_seed.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/merge_structural_candidates.py"


rule cds_annotation_enrich_cds_bakta:
    input:
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        seed_structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.seed.tsv",
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.bakta.tsv",
    params:
        enabled=CDS_ANNOTATION_BAKTA_CFG.get("enabled", False),
        bakta_db=CDS_ANNOTATION_BAKTA_CFG.get("db", None),
        use_regions_from_structural_catalog=CDS_ANNOTATION_BAKTA_CFG.get("use_regions_from_structural_catalog", True),
        default_translation_table=config.get("genetic_table", 11),
        structure_source=_cds_annotation_bakta_structure_source(),
        structure_rank=_cds_annotation_bakta_structure_rank(),
        annotation_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "annotation",
                ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
            ),
            "bakta",
        ),
        protein_library_paths=_cds_annotation_protein_library_paths(),
        hmm_library_paths=_cds_annotation_hmm_library_paths(),
        meta_mode=str(CDS_ANNOTATION_PYRODIGAL_CFG.get("mode", "single")) == "meta",
    log:
        "logs/cds_annotation_enrich_cds_bakta.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/enrich_cds_bakta.py"


rule cds_annotation_merge_structural_candidates:
    input:
        candidate_tsvs=[
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.seed.tsv",
            f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv.bakta.tsv",
        ],
    output:
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv",
    log:
        "logs/cds_annotation_merge_structural_candidates.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/merge_structural_candidates.py"


rule cds_annotation_build_catalog:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        structural_candidates_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/structural_candidates.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
    output:
        cds_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds.catalog.raw.tsv",
        cds_qc_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds_qc.raw.tsv",
        report_json=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds_annotation_report.raw.json",
    log:
        "logs/cds_annotation_build_catalog.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/build_cds_catalog.py"


rule cds_annotation_emit_reference_proteome_raw:
    input:
        cds_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds.catalog.raw.tsv",
    output:
        proteome_faa=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/proteome.raw.faa",
        proteome_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/proteome.raw.tsv",
    log:
        "logs/cds_annotation_emit_reference_proteome_raw.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/emit_reference_proteome.py"


rule cds_annotation_rescue_cds_with_diamond:
    input:
        proteome_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/proteome.raw.tsv",
    output:
        homology_hits_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/homology_hits.tsv",
    params:
        libraries_json=_cds_annotation_protein_libraries_json(),
    log:
        "logs/cds_annotation_rescue_cds_with_diamond.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/rescue_cds_with_diamond.py"


rule cds_annotation_scan_domains_hmmer:
    input:
        proteome_faa=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/proteome.raw.faa",
    output:
        domain_hits_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/domain_hits.tsv",
    params:
        hmms_json=_cds_annotation_hmms_json(),
        hmmsearch_bin=config.get("scoring", {}).get("hmmsearch_bin", "hmmsearch"),
    log:
        "logs/cds_annotation_scan_domains_hmmer.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/scan_domains_hmmer.py"


if bool(CDS_ANNOTATION_CFG.get("orthogroups", {}).get("enabled", True)):
    rule cds_annotation_cluster_proteins_mmseqs:
        input:
            proteome_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/proteome.raw.tsv",
        output:
            orthogroups_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/orthogroups.tsv",
        params:
            identity_threshold=_cds_annotation_cluster_identity_threshold(),
            query_cov_threshold=_cds_annotation_cluster_query_cov_threshold(),
        log:
            "logs/cds_annotation_cluster_proteins_mmseqs.log",
        conda:
            "../envs/cds_annotation.yaml",
        script:
            "../scripts/cds_annotation/cluster_proteins_mmseqs.py"


rule cds_annotation_finalize_catalog:
    input:
        raw_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds.catalog.raw.tsv",
        raw_qc_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds_qc.raw.tsv",
        raw_report_json=f"{OUTPUT_DIR}/cds_annotation/reference/intermediate/cds_annotation_report.raw.json",
        homology_hits_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/homology_hits.tsv",
        domain_hits_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/domain_hits.tsv",
    output:
        cds_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/cds.catalog.tsv",
        cds_qc_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/cds_qc.tsv",
        report_json=f"{OUTPUT_DIR}/cds_annotation/reference/summary/cds_annotation_report.json",
    params:
        diamond_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "annotation",
                ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
            ),
            "diamond",
        ),
        hmmer_rank=_cds_annotation_rank(
            CDS_ANNOTATION_CFG.get("precedence", {}).get(
                "annotation",
                ["imported_curated", "pgap_import", "bakta", "diamond", "hmmer", "genome_ingest"],
            ),
            "hmmer",
        ),
    log:
        "logs/cds_annotation_finalize_catalog.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/finalize_cds_catalog.py"


rule cds_annotation_emit_reference_proteome:
    input:
        cds_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/cds.catalog.tsv",
    output:
        proteome_faa=f"{OUTPUT_DIR}/cds_annotation/reference/proteome.faa",
        proteome_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/proteome.tsv",
    log:
        "logs/cds_annotation_emit_reference_proteome.log",
    conda:
        "../envs/cds_annotation.yaml",
    script:
        "../scripts/cds_annotation/emit_reference_proteome.py"
