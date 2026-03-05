rule qc_validate:
    input:
        manifest=f"{OUTPUT_DIR}/provenance/run_manifest.json",
        dataset_tsv=f"{OUTPUT_DIR}/candidates/precursor_dataset.tsv",
        ranked_tsv=f"{OUTPUT_DIR}/scoring/ranked_candidates.tsv",
        embeddings_ids=lambda wc: f"{OUTPUT_DIR}/embeddings/candidate_ids.txt"
        if config.get("embeddings", {}).get("enabled", False)
        else [],
        embeddings_pt=lambda wc: f"{OUTPUT_DIR}/embeddings/candidate_embeddings.pt"
        if config.get("embeddings", {}).get("enabled", False)
        else [],
        hmm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/hmm_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("hmm_enabled", False)
        else [],
        rules_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/rules_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("rules_enabled", False)
        else [],
        esm_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_scores.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        esm_hits_tsv=lambda wc: f"{OUTPUT_DIR}/scoring/esm_retrieval_top_hits.tsv"
        if config.get("scoring", {}).get("enabled", True)
        and config.get("scoring", {}).get("esm_enabled", False)
        else [],
        occurrences_tsv=lambda wc: f"{OUTPUT_DIR}/mapping/candidate_occurrences.tsv"
        if config.get("peptide_mapping", {}).get("enabled", True)
        else [],
        conservation_tsv=lambda wc: f"{OUTPUT_DIR}/conservation/conservation_metrics.tsv"
        if config.get("conservation", {}).get("enabled", True)
        else [],
        conservation_frameaware_tsv=lambda wc: f"{OUTPUT_DIR}/conservation/conservation_frameaware_metrics.tsv"
        if config.get("conservation", {}).get("enabled", True)
        and config.get("conservation", {}).get("frameaware_enabled", False)
        else [],
        codon_usage_json=lambda wc: f"{OUTPUT_DIR}/genomes/codon_usage.json"
        if config.get("codon_usage", {}).get("enabled", False)
        or str(config.get("conservation", {}).get("shuffle_mode", "within_aa_permutation"))
        == "weighted_synonymous_replacement"
        else [],
        probe_scores_tsv=lambda wc: f"{OUTPUT_DIR}/probe/stochastic_probe_scores.tsv"
        if config.get("probe_validation", {}).get("enabled", False)
        else [],
        holdout_cases_tsv=lambda wc: f"{OUTPUT_DIR}/bench/holdout/holdout_cases.tsv"
        if config.get("evaluation_holdout", {}).get("enabled", False)
        else [],
        holdout_topk_tsv=lambda wc: f"{OUTPUT_DIR}/bench/holdout/identity/holdout_topk.tsv"
        if config.get("evaluation_holdout", {}).get("enabled", False)
        else [],
        holdout_top_hits_tsv=lambda wc: f"{OUTPUT_DIR}/bench/holdout/identity/holdout_top_hits.tsv"
        if config.get("evaluation_holdout", {}).get("enabled", False)
        else [],
        holdout_summary_json=lambda wc: f"{OUTPUT_DIR}/bench/holdout/identity/holdout_summary.json"
        if config.get("evaluation_holdout", {}).get("enabled", False)
        else [],
        genotyping_samples_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/samples.normalized.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_mapping_qc_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/qc/mapping_qc.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_coverage_summary_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/qc/coverage_summary.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_pileup_by_pos_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/evidence/pileup_by_pos.tsv.gz"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_pileup_summary_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/evidence/pileup_summary.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_consensus_map_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/consensus/consensus_map.tsv.gz"
        if config.get("genotyping", {}).get("enabled", False)
        and str(config.get("genotyping", {}).get("mode", "variants_only"))
        in {"consensus_maps", "emit_consensus_contigs", "emit_consensus_gbk", "full"}
        else [],
        genotyping_iupac_map_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/consensus/iupac_map.tsv.gz"
        if config.get("genotyping", {}).get("enabled", False)
        and str(config.get("genotyping", {}).get("mode", "variants_only"))
        in {"consensus_maps", "emit_consensus_contigs", "emit_consensus_gbk", "full"}
        else [],
        genotyping_repeat_regions_bed=lambda wc: f"{OUTPUT_DIR}/genotyping/qc/repeat_regions.bed"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_callable_regions_bed=lambda wc: f"{OUTPUT_DIR}/genotyping/qc/callable_regions.bed"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_variants_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/variants/variants.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_outliers_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping/outliers/outliers.tsv"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_report_json=lambda wc: f"{OUTPUT_DIR}/genotyping/summary/genotyping_report.json"
        if config.get("genotyping", {}).get("enabled", False)
        else [],
        genotyping_baseline_variants_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping_baseline/variants/variants.tsv"
        if config.get("genotyping_baseline", {}).get("enabled", False)
        else [],
        genotyping_baseline_report_json=lambda wc: f"{OUTPUT_DIR}/genotyping_baseline/summary/genotyping_baseline_report.json"
        if config.get("genotyping_baseline", {}).get("enabled", False)
        else [],
        genotyping_bench_variant_diff_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping_bench/diff/variant_diff.tsv"
        if config.get("genotyping_bench", {}).get("enabled", False)
        else [],
        genotyping_bench_variant_metrics_tsv=lambda wc: f"{OUTPUT_DIR}/genotyping_bench/metrics/variant_metrics.tsv"
        if config.get("genotyping_bench", {}).get("enabled", False)
        else [],
        genotyping_bench_report_json=lambda wc: f"{OUTPUT_DIR}/genotyping_bench/summary/genotyping_bench_report.json"
        if config.get("genotyping_bench", {}).get("enabled", False)
        else [],
    output:
        report=f"{OUTPUT_DIR}/qc/qc_report.json",
    params:
        top_n=config.get("qc_validation", {}).get("top_n", 25),
        conservation_candidate_source=config.get("conservation", {}).get(
            "candidate_source", "ranking"
        ),
    log:
        "logs/qc_validate.log",
    conda:
        "../envs/embeddings.yaml",
    script:
        "../scripts/qc/qc_validate.py"
