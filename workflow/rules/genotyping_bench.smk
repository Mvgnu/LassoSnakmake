rule genotyping_bench_compare_variants:
    input:
        authoritative_variants_tsv=f"{OUTPUT_DIR}/genotyping/variants/variants.tsv",
        baseline_variants_tsv=f"{OUTPUT_DIR}/genotyping_baseline/variants/variants.tsv",
    output:
        variant_diff_tsv=f"{OUTPUT_DIR}/genotyping_bench/diff/variant_diff.tsv",
        variant_metrics_tsv=f"{OUTPUT_DIR}/genotyping_bench/metrics/variant_metrics.tsv",
    log:
        "logs/genotyping_bench_compare_variants.log",
    conda:
        "../envs/genotyping_bench.yaml",
    script:
        "../scripts/genotyping_bench/compare_variants.py"


rule genotyping_bench_emit_report:
    input:
        manifest_json=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        authoritative_report_json=f"{OUTPUT_DIR}/genotyping/summary/genotyping_report.json",
        baseline_report_json=f"{OUTPUT_DIR}/genotyping_baseline/summary/genotyping_baseline_report.json",
        variant_diff_tsv=f"{OUTPUT_DIR}/genotyping_bench/diff/variant_diff.tsv",
        variant_metrics_tsv=f"{OUTPUT_DIR}/genotyping_bench/metrics/variant_metrics.tsv",
    output:
        report_json=f"{OUTPUT_DIR}/genotyping_bench/summary/genotyping_bench_report.json",
    log:
        "logs/genotyping_bench_emit_report.log",
    conda:
        "../envs/genotyping_bench.yaml",
    script:
        "../scripts/genotyping_bench/emit_bench_report.py"
