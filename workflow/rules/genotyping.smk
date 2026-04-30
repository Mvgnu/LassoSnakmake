GENOTYPING_CFG = config.get("genotyping", {})
GENOTYPING_MODE = str(GENOTYPING_CFG.get("mode", "variants_only")).strip()
GENOTYPING_CONSENSUS_CFG = GENOTYPING_CFG.get("consensus", {})
GENOTYPING_EFFECTS_CFG = GENOTYPING_CFG.get("effects", {})


def _genotyping_mode_requires_consensus_maps() -> bool:
    return GENOTYPING_MODE in {
        "consensus_maps",
        "emit_consensus_contigs",
        "emit_consensus_gbk",
        "full",
    }


def _genotyping_mode_requires_consensus_contigs() -> bool:
    return GENOTYPING_MODE in {
        "emit_consensus_contigs",
        "emit_consensus_gbk",
        "full",
    }


def _genotyping_mode_requires_consensus_gbk() -> bool:
    return GENOTYPING_MODE in {
        "emit_consensus_gbk",
        "full",
    }


def _genotyping_effects_enabled() -> bool:
    return bool(GENOTYPING_EFFECTS_CFG.get("enabled", False)) or GENOTYPING_MODE == "full"


rule normalize_genotyping_samples:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        samples_tsv=lambda wc: GENOTYPING_CFG.get("samples_tsv", "input/genotyping/samples.tsv"),
    output:
        normalized_tsv=f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv",
    log:
        "logs/genotyping_normalize_samples.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/normalize_samples.py"


rule qc_genotyping_reads:
    input:
        normalized_tsv=f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv",
    output:
        filtered_tsv=f"{OUTPUT_DIR}/genotyping/samples.filtered.tsv",
        raw_qc_tsv=f"{OUTPUT_DIR}/genotyping/qc/raw_reads_qc.tsv",
    params:
        fastp_bin=GENOTYPING_CFG.get("tools", {}).get("fastp", "fastp"),
        threads=GENOTYPING_CFG.get("threads", 1),
    log:
        "logs/genotyping_qc_reads.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/qc_reads.py"


rule map_genotyping_reads:
    input:
        filtered_tsv=f"{OUTPUT_DIR}/genotyping/samples.filtered.tsv",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
    params:
        mapper=GENOTYPING_CFG.get("mapper", "bwa"),
        threads=GENOTYPING_CFG.get("threads", 1),
        bwa_bin=GENOTYPING_CFG.get("tools", {}).get("bwa", "bwa"),
        bowtie2_bin=GENOTYPING_CFG.get("tools", {}).get("bowtie2", "bowtie2"),
        bowtie2_build_bin=GENOTYPING_CFG.get("tools", {}).get("bowtie2_build", "bowtie2-build"),
        samtools_bin=GENOTYPING_CFG.get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_map_reads.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/map_reads.py"


rule qc_genotyping_mapping:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping/qc/mapping_qc.tsv",
        coverage_summary_tsv=f"{OUTPUT_DIR}/genotyping/qc/coverage_summary.tsv",
        depth_by_pos_tsv=f"{OUTPUT_DIR}/genotyping/qc/depth_by_pos.tsv.gz",
    params:
        samtools_bin=GENOTYPING_CFG.get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_qc_mapping.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/qc_mapping.py"


rule genotyping_pileup_evidence:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        pileup_by_pos_tsv_gz=f"{OUTPUT_DIR}/genotyping/evidence/pileup_by_pos.tsv.gz",
        pileup_summary_tsv=f"{OUTPUT_DIR}/genotyping/evidence/pileup_summary.tsv",
    params:
        samtools_bin=GENOTYPING_CFG.get("tools", {}).get("samtools", "samtools"),
        min_baseq=GENOTYPING_CFG.get("min_baseq", 20),
        min_mapq=GENOTYPING_CFG.get("min_mapq", 20),
    log:
        "logs/genotyping_pileup_evidence.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/pileup_evidence.py"


rule call_genotyping_variants_bcftools:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        raw_variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/raw_variants.tsv",
    params:
        bcftools_bin=GENOTYPING_CFG.get("tools", {}).get("bcftools", "bcftools"),
        min_baseq=GENOTYPING_CFG.get("min_baseq", 20),
        min_mapq=GENOTYPING_CFG.get("min_mapq", 20),
        ploidy=GENOTYPING_CFG.get("ploidy", 1),
    log:
        "logs/genotyping_call_variants.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/call_variants_bcftools.py"


rule genotyping_coverage_anomalies:
    input:
        depth_by_pos_tsv=f"{OUTPUT_DIR}/genotyping/qc/depth_by_pos.tsv.gz",
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping/qc/mapping_qc.tsv",
    output:
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/callable_regions.bed",
    params:
        repeat_window_nt=GENOTYPING_CFG.get("repeat_window_nt", 200),
        repeat_depth_ratio=GENOTYPING_CFG.get("repeat_depth_ratio", 3.0),
        min_callable_depth=GENOTYPING_CFG.get("min_variant_depth", 10),
    log:
        "logs/genotyping_coverage_anomalies.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/coverage_anomalies.py"


rule filter_genotyping_variants:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        raw_variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/raw_variants.tsv",
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping/qc/mapping_qc.tsv",
        coverage_summary_tsv=f"{OUTPUT_DIR}/genotyping/qc/coverage_summary.tsv",
        pileup_by_pos_tsv_gz=f"{OUTPUT_DIR}/genotyping/evidence/pileup_by_pos.tsv.gz",
        pileup_summary_tsv=f"{OUTPUT_DIR}/genotyping/evidence/pileup_summary.tsv",
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/callable_regions.bed",
    output:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        outliers_tsv=f"{OUTPUT_DIR}/genotyping/outliers/outliers.tsv",
        report_json=f"{OUTPUT_DIR}/genotyping/summary/genotyping_report.json",
    params:
        min_variant_qual=GENOTYPING_CFG.get("min_variant_qual", 20.0),
        min_variant_depth=GENOTYPING_CFG.get("min_variant_depth", 10),
        fixed_af_min=GENOTYPING_CFG.get("fixed_af_min", 0.6),
        mixed_af_min=GENOTYPING_CFG.get("mixed_af_min", 0.4),
        mixed_af_max=GENOTYPING_CFG.get("mixed_af_max", 0.6),
        low_mapping_rate_threshold=GENOTYPING_CFG.get("low_mapping_rate_threshold", 0.8),
        high_unmapped_rate_threshold=GENOTYPING_CFG.get("high_unmapped_rate_threshold", 0.2),
        large_gap_threshold=GENOTYPING_CFG.get("large_gap_threshold", 0.1),
        mixed_variant_fraction_warn=GENOTYPING_CFG.get("mixed_variant_fraction_warn", 0.1),
    log:
        "logs/genotyping_filter_variants.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/filter_variants.py"


rule genotyping_build_consensus_map:
    input:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        pileup_by_pos_tsv_gz=f"{OUTPUT_DIR}/genotyping/evidence/pileup_by_pos.tsv.gz",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
        samples_tsv=f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv",
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/callable_regions.bed",
    output:
        consensus_map_tsv_gz=f"{OUTPUT_DIR}/genotyping/consensus/consensus_map.tsv.gz",
        iupac_map_tsv_gz=f"{OUTPUT_DIR}/genotyping/consensus/iupac_map.tsv.gz",
        consensus_chain=f"{OUTPUT_DIR}/genotyping/consensus/consensus.chain",
    params:
        base_policy=GENOTYPING_CONSENSUS_CFG.get("base_policy", "strict"),
        indel_policy=GENOTYPING_CONSENSUS_CFG.get("indel_policy", "strict"),
        fixed_af_min=GENOTYPING_CFG.get("fixed_af_min", 0.6),
        mask_ambiguous_with_n=GENOTYPING_CONSENSUS_CFG.get("mask_ambiguous_with_n", True),
        indel_mask_window_bp=GENOTYPING_CONSENSUS_CFG.get("indel_mask_window_bp", 10),
    log:
        "logs/genotyping_build_consensus_map.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/build_consensus_map.py"


rule genotyping_consensus_contigs:
    input:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        reference_fna=lambda wc: GENOTYPING_CFG.get("reference_fna", "input/genotyping/reference.fna"),
        samples_tsv=f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv",
        consensus_map_tsv_gz=lambda wc: f"{OUTPUT_DIR}/genotyping/consensus/consensus_map.tsv.gz"
        if _genotyping_mode_requires_consensus_maps()
        else [],
    output:
        contigs_fna=f"{OUTPUT_DIR}/genotyping/consensus/contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genotyping/consensus/contigs.tsv",
    params:
        policy=GENOTYPING_CONSENSUS_CFG.get("base_policy", "strict"),
        mask_ambiguous_with_n=GENOTYPING_CONSENSUS_CFG.get("mask_ambiguous_with_n", True),
        majority_alt_min_af=GENOTYPING_CFG.get("fixed_af_min", 0.6),
    log:
        "logs/genotyping_consensus_contigs.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/emit_consensus_contigs.py"


rule genotyping_emit_consensus_gbk:
    input:
        contigs_fna=f"{OUTPUT_DIR}/genotyping/consensus/contigs.fna",
        reference_gbk=lambda wc: GENOTYPING_CFG.get("reference_gbk", ""),
    output:
        consensus_gbk=f"{OUTPUT_DIR}/genotyping/consensus/consensus.gbk",
    log:
        "logs/genotyping_emit_consensus_gbk.log",
    conda:
        "../envs/genotyping.yaml",
    shell:
        """
        cp {input.reference_gbk} {output.consensus_gbk}
        """


rule genotyping_variant_effects:
    input:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        cds_catalog_tsv=f"{OUTPUT_DIR}/cds_annotation/reference/cds.catalog.tsv",
    output:
        effects_tsv=f"{OUTPUT_DIR}/genotyping/effects/variant_effects.tsv",
    params:
        scope=GENOTYPING_EFFECTS_CFG.get("scope", "cds"),
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/genotyping_variant_effects.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/variant_to_proteome.py"
