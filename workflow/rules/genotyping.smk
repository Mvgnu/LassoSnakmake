rule normalize_genotyping_samples:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        samples_tsv=lambda wc: config.get("genotyping", {}).get("samples_tsv", "input/genotyping/samples.tsv"),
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
        fastp_bin=config.get("genotyping", {}).get("tools", {}).get("fastp", "fastp"),
        threads=config.get("genotyping", {}).get("threads", 1),
    log:
        "logs/genotyping_qc_reads.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/qc_reads.py"


rule map_genotyping_reads:
    input:
        filtered_tsv=f"{OUTPUT_DIR}/genotyping/samples.filtered.tsv",
        reference_fna=lambda wc: config.get("genotyping", {}).get("reference_fna", "input/genotyping/reference.fna"),
    output:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
    params:
        mapper=config.get("genotyping", {}).get("mapper", "bwa"),
        threads=config.get("genotyping", {}).get("threads", 1),
        bwa_bin=config.get("genotyping", {}).get("tools", {}).get("bwa", "bwa"),
        bowtie2_bin=config.get("genotyping", {}).get("tools", {}).get("bowtie2", "bowtie2"),
        bowtie2_build_bin=config.get("genotyping", {}).get("tools", {}).get("bowtie2_build", "bowtie2-build"),
        samtools_bin=config.get("genotyping", {}).get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_map_reads.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/map_reads.py"


rule qc_genotyping_mapping:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: config.get("genotyping", {}).get("reference_fna", "input/genotyping/reference.fna"),
    output:
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping/qc/mapping_qc.tsv",
        coverage_summary_tsv=f"{OUTPUT_DIR}/genotyping/qc/coverage_summary.tsv",
        depth_by_pos_tsv=f"{OUTPUT_DIR}/genotyping/qc/depth_by_pos.tsv.gz",
    params:
        samtools_bin=config.get("genotyping", {}).get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_qc_mapping.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/qc_mapping.py"


rule call_genotyping_variants_bcftools:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: config.get("genotyping", {}).get("reference_fna", "input/genotyping/reference.fna"),
    output:
        raw_variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/raw_variants.tsv",
    params:
        bcftools_bin=config.get("genotyping", {}).get("tools", {}).get("bcftools", "bcftools"),
        min_baseq=config.get("genotyping", {}).get("min_baseq", 20),
        min_mapq=config.get("genotyping", {}).get("min_mapq", 20),
        ploidy=config.get("genotyping", {}).get("ploidy", 1),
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
        repeat_window_nt=config.get("genotyping", {}).get("repeat_window_nt", 200),
        repeat_depth_ratio=config.get("genotyping", {}).get("repeat_depth_ratio", 3.0),
        min_callable_depth=config.get("genotyping", {}).get("min_variant_depth", 10),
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
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping/qc/callable_regions.bed",
    output:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        outliers_tsv=f"{OUTPUT_DIR}/genotyping/outliers/outliers.tsv",
        report_json=f"{OUTPUT_DIR}/genotyping/summary/genotyping_report.json",
    params:
        min_variant_qual=config.get("genotyping", {}).get("min_variant_qual", 20.0),
        min_variant_depth=config.get("genotyping", {}).get("min_variant_depth", 10),
        fixed_af_min=config.get("genotyping", {}).get("fixed_af_min", 0.6),
        mixed_af_min=config.get("genotyping", {}).get("mixed_af_min", 0.4),
        mixed_af_max=config.get("genotyping", {}).get("mixed_af_max", 0.6),
        low_mapping_rate_threshold=config.get("genotyping", {}).get("low_mapping_rate_threshold", 0.8),
        high_unmapped_rate_threshold=config.get("genotyping", {}).get("high_unmapped_rate_threshold", 0.2),
        large_gap_threshold=config.get("genotyping", {}).get("large_gap_threshold", 0.1),
        mixed_variant_fraction_warn=config.get("genotyping", {}).get("mixed_variant_fraction_warn", 0.1),
    log:
        "logs/genotyping_filter_variants.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/filter_variants.py"


rule genotyping_consensus_contigs:
    input:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        reference_fna=lambda wc: config.get("genotyping", {}).get("reference_fna", "input/genotyping/reference.fna"),
        samples_tsv=f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv",
    output:
        contigs_fna=f"{OUTPUT_DIR}/genotyping/consensus/contigs.fna",
        contigs_tsv=f"{OUTPUT_DIR}/genotyping/consensus/contigs.tsv",
    params:
        policy=config.get("genotyping", {}).get("consensus", {}).get("policy", "strict"),
        mask_ambiguous_with_n=config.get("genotyping", {}).get("consensus", {}).get("mask_ambiguous_with_n", True),
        majority_alt_min_af=config.get("genotyping", {}).get("fixed_af_min", 0.6),
    log:
        "logs/genotyping_consensus_contigs.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/emit_consensus_contigs.py"


rule genotyping_variant_effects:
    input:
        variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        contigs_fna=f"{OUTPUT_DIR}/genomes/contigs.fna",
        cds_tsv=f"{OUTPUT_DIR}/genomes/cds.tsv",
    output:
        effects_tsv=f"{OUTPUT_DIR}/genotyping/effects/variant_effects.tsv",
    params:
        scope=config.get("genotyping", {}).get("effects", {}).get("scope", "cds"),
        genetic_table=config.get("genetic_table", 11),
    log:
        "logs/genotyping_variant_effects.log",
    conda:
        "../envs/genotyping.yaml",
    script:
        "../scripts/genotyping/variant_to_proteome.py"
