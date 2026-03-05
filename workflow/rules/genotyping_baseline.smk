GENOTYPING_BASELINE_CFG = config.get("genotyping_baseline", {})
GENOTYPING_BASELINE_CONSENSUS_CFG = GENOTYPING_BASELINE_CFG.get("consensus", {})


def _genotyping_baseline_consensus_enabled() -> bool:
    return bool(GENOTYPING_BASELINE_CONSENSUS_CFG.get("enabled", False))


rule normalize_genotyping_baseline_samples:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        samples_tsv=lambda wc: GENOTYPING_BASELINE_CFG.get("samples_tsv", "input/genotyping/samples.tsv"),
    output:
        normalized_tsv=f"{OUTPUT_DIR}/genotyping_baseline/samples.normalized.tsv",
    log:
        "logs/genotyping_baseline_normalize_samples.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/normalize_samples.py"


rule qc_genotyping_baseline_reads:
    input:
        normalized_tsv=f"{OUTPUT_DIR}/genotyping_baseline/samples.normalized.tsv",
    output:
        filtered_tsv=f"{OUTPUT_DIR}/genotyping_baseline/samples.filtered.tsv",
        raw_qc_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/raw_reads_qc.tsv",
    params:
        fastp_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("fastp", "fastp"),
        threads=GENOTYPING_BASELINE_CFG.get("threads", 1),
    log:
        "logs/genotyping_baseline_qc_reads.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/qc_reads.py"


rule map_genotyping_baseline_reads:
    input:
        filtered_tsv=f"{OUTPUT_DIR}/genotyping_baseline/samples.filtered.tsv",
        reference_fna=lambda wc: GENOTYPING_BASELINE_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping_baseline/mapping/alignment_manifest.tsv",
    params:
        mapper=GENOTYPING_BASELINE_CFG.get("mapper", "bwa"),
        threads=GENOTYPING_BASELINE_CFG.get("threads", 1),
        bwa_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("bwa", "bwa"),
        bowtie2_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("bowtie2", "bowtie2"),
        bowtie2_build_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("bowtie2_build", "bowtie2-build"),
        samtools_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_baseline_map_reads.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/map_reads.py"


rule qc_genotyping_baseline_mapping:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping_baseline/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: GENOTYPING_BASELINE_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/mapping_qc.tsv",
        coverage_summary_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/coverage_summary.tsv",
        depth_by_pos_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/depth_by_pos.tsv.gz",
    params:
        samtools_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("samtools", "samtools"),
    log:
        "logs/genotyping_baseline_qc_mapping.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/qc_mapping.py"


rule call_genotyping_baseline_variants_bcftools:
    input:
        alignment_manifest_tsv=f"{OUTPUT_DIR}/genotyping_baseline/mapping/alignment_manifest.tsv",
        reference_fna=lambda wc: GENOTYPING_BASELINE_CFG.get("reference_fna", "input/genotyping/reference.fna"),
    output:
        raw_vcf_gz=f"{OUTPUT_DIR}/genotyping_baseline/variants/raw.vcf.gz",
        raw_variants_tsv=f"{OUTPUT_DIR}/genotyping_baseline/variants/raw_variants.tsv",
    params:
        bcftools_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("bcftools", "bcftools"),
        min_baseq=GENOTYPING_BASELINE_CFG.get("min_baseq", 20),
        min_mapq=GENOTYPING_BASELINE_CFG.get("min_mapq", 20),
        ploidy=GENOTYPING_BASELINE_CFG.get("ploidy", 1),
    log:
        "logs/genotyping_baseline_call_variants.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping_baseline/call_variants_baseline.py"


rule genotyping_baseline_coverage_anomalies:
    input:
        depth_by_pos_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/depth_by_pos.tsv.gz",
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/mapping_qc.tsv",
    output:
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping_baseline/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping_baseline/qc/callable_regions.bed",
    params:
        repeat_window_nt=GENOTYPING_BASELINE_CFG.get("repeat_window_nt", 200),
        repeat_depth_ratio=GENOTYPING_BASELINE_CFG.get("repeat_depth_ratio", 3.0),
        min_callable_depth=GENOTYPING_BASELINE_CFG.get("min_variant_depth", 10),
    log:
        "logs/genotyping_baseline_coverage_anomalies.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/coverage_anomalies.py"


rule filter_genotyping_baseline_variants:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        raw_variants_tsv=f"{OUTPUT_DIR}/genotyping_baseline/variants/raw_variants.tsv",
        mapping_qc_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/mapping_qc.tsv",
        coverage_summary_tsv=f"{OUTPUT_DIR}/genotyping_baseline/qc/coverage_summary.tsv",
        repeat_regions_bed=f"{OUTPUT_DIR}/genotyping_baseline/qc/repeat_regions.bed",
        callable_regions_bed=f"{OUTPUT_DIR}/genotyping_baseline/qc/callable_regions.bed",
        pileup_summary_tsv=[],
    output:
        variants_tsv=f"{OUTPUT_DIR}/genotyping_baseline/variants/variants.tsv",
        outliers_tsv=f"{OUTPUT_DIR}/genotyping_baseline/outliers/outliers.tsv",
        report_json=f"{OUTPUT_DIR}/genotyping_baseline/summary/genotyping_baseline_report.json",
    params:
        min_variant_qual=GENOTYPING_BASELINE_CFG.get("min_variant_qual", 20.0),
        min_variant_depth=GENOTYPING_BASELINE_CFG.get("min_variant_depth", 10),
        fixed_af_min=GENOTYPING_BASELINE_CFG.get("fixed_af_min", 0.6),
        mixed_af_min=GENOTYPING_BASELINE_CFG.get("mixed_af_min", 0.4),
        mixed_af_max=GENOTYPING_BASELINE_CFG.get("mixed_af_max", 0.6),
        low_mapping_rate_threshold=GENOTYPING_BASELINE_CFG.get("low_mapping_rate_threshold", 0.8),
        high_unmapped_rate_threshold=GENOTYPING_BASELINE_CFG.get("high_unmapped_rate_threshold", 0.2),
        large_gap_threshold=GENOTYPING_BASELINE_CFG.get("large_gap_threshold", 0.1),
        mixed_variant_fraction_warn=GENOTYPING_BASELINE_CFG.get("mixed_variant_fraction_warn", 0.1),
    log:
        "logs/genotyping_baseline_filter_variants.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping/filter_variants.py"


rule genotyping_baseline_consensus:
    input:
        raw_vcf_gz=f"{OUTPUT_DIR}/genotyping_baseline/variants/raw.vcf.gz",
        reference_fna=lambda wc: GENOTYPING_BASELINE_CFG.get("reference_fna", "input/genotyping/reference.fna"),
        samples_tsv=f"{OUTPUT_DIR}/genotyping_baseline/samples.normalized.tsv",
    output:
        consensus_fna=f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.fna",
        consensus_chain=f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.chain",
    params:
        bcftools_bin=GENOTYPING_BASELINE_CFG.get("tools", {}).get("bcftools", "bcftools"),
        iupac_enabled=GENOTYPING_BASELINE_CONSENSUS_CFG.get("iupac_enabled", True),
    log:
        "logs/genotyping_baseline_consensus.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping_baseline/consensus_bcftools.py"


rule genotyping_baseline_consensus_contigs:
    input:
        consensus_fna=f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.fna",
    output:
        contigs_fna=f"{OUTPUT_DIR}/genotyping_baseline/consensus/contigs.fna",
    log:
        "logs/genotyping_baseline_consensus_contigs.log",
    shell:
        "cp {input.consensus_fna} {output.contigs_fna}"


rule genotyping_baseline_consensus_contigs_tsv:
    input:
        consensus_fna=f"{OUTPUT_DIR}/genotyping_baseline/consensus/consensus.fna",
    output:
        contigs_tsv=f"{OUTPUT_DIR}/genotyping_baseline/consensus/contigs.tsv",
    log:
        "logs/genotyping_baseline_consensus_contigs_tsv.log",
    conda:
        "../envs/genotyping_baseline.yaml",
    script:
        "../scripts/genotyping_baseline/consensus_to_contigs_tsv.py"
