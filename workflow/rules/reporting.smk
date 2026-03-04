rule generate_report_bundle:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        ranked_tsv=f"{OUTPUT_DIR}/scoring/ranked_candidates.tsv",
        conservation_tsv=lambda wc: f"{OUTPUT_DIR}/conservation/conservation_metrics.tsv"
        if config.get("conservation", {}).get("enabled", True)
        else [],
        qc_json=lambda wc: f"{OUTPUT_DIR}/qc/qc_report.json"
        if config.get("qc_validation", {}).get("enabled", True)
        else [],
    output:
        summary_tsv=f"{OUTPUT_DIR}/reporting/report_summary.tsv",
        summary_html=f"{OUTPUT_DIR}/reporting/report.html",
    params:
        top_n=config.get("reporting", {}).get("top_n", 50),
    log:
        "logs/generate_report_bundle.log",
    conda:
        "../envs/core.yaml",
    script:
        "../scripts/reporting/generate_report.py"
