---
name: "genotyping_bench"
description: "Benchmark harness comparing authoritative genotyping vs baseline genotyping: concordance, diffs, and summary report"
author: "Magnus Ohle"
paths:
  current: []
  target:
    - "workflow/rules/genotyping_bench.smk"
    - "workflow/envs/genotyping_bench.yaml"
    - "workflow/scripts/genotyping_bench/*"
    - "workflow/scripts/genotyping_bench/compare_variants.py"
    - "workflow/scripts/genotyping_bench/compare_consensus.py (optional)"
    - "workflow/scripts/genotyping_bench/compare_proteomes.py (optional)"
    - "workflow/scripts/genotyping_bench/emit_bench_report.py"
exports:
  - "output/genotyping_bench/diff/variant_diff.tsv"
  - "output/genotyping_bench/metrics/variant_metrics.tsv"
  - "output/genotyping_bench/diff/consensus_diff.tsv (optional)"
  - "output/genotyping_bench/diff/proteome_diff.tsv (optional)"
  - "output/genotyping_bench/summary/genotyping_bench_report.json"
consumes:
  - "output/genotyping/summary/genotyping_report.json"
  - "output/genotyping/variants/variants.tsv"
  - "output/genotyping/outliers/outliers.tsv"
  - "output/genotyping/consensus/contigs.fna (optional)"
  - "output/genotyping/proteome/proteome.faa (optional)"
  - "output/genotyping_baseline/summary/genotyping_baseline_report.json"
  - "output/genotyping_baseline/variants/variants.tsv"
  - "output/genotyping_baseline/outliers/outliers.tsv"
  - "output/genotyping_baseline/consensus/consensus.fna (optional)"
  - "output/genotyping_baseline/proteome/prodigal.faa (optional)"
verification:
  - "snakemake -n output/genotyping_bench/summary/genotyping_bench_report.json"
status: "active"
---

# Genotyping Bench Domain

## Scope
- Compare outputs from:
  - `genotyping` (authoritative)
  - `genotyping_baseline` (usual toolchain)
- The intended comparison is behaviorally meaningful:
  - authoritative `genotyping` recomputes final support from BAM pileup evidence.
  - baseline keeps bcftools-derived VCF field decisions.
- Emit:
  - diffs (actionable)
  - metrics (quantitative)
  - bench report JSON suitable for dashboard/CI.

## Activation
- Enabled only when `genotyping_bench.enabled=true`.
- Requires both upstream domains enabled or requested as dependencies.

## Variant Concordance (core)
Compute concordance at multiple granularities:

1. Site identity (primary key)
- `(sample_id, contig_id, pos0, ref, alt)`

2. Call-state concordance
- agreement/disagreement matrix over `{fixed_alt, mixed, ambiguous}`

3. Filter concordance
- `pass/filtered` agreement + reason tags from `notes`

Required metrics:
- counts by type (`snp`/`ins`/`del`/`complex`)
- Jaccard index on pass sites
- precision/recall of authoritative pass sites vs baseline pass sites (both directions)
- mixed-site rate and mixed clustering summary.
- pileup-driven authoritative changes must surface through the same diff categories as any other disagreement.

Outputs:
- `metrics/variant_metrics.tsv`
- `diff/variant_diff.tsv` with per-site tags:
  - `only_in_authoritative`
  - `only_in_baseline`
  - `state_disagree`
  - `filter_disagree`
  - `af_delta`.

## Consensus Comparison (optional)
When consensus sequences exist for both domains:
- compare per-contig:
  - length deltas
  - count mismatched positions (SNP-like)
  - count indel blocks (gap-like)
- emit `diff/consensus_diff.tsv`.

## Proteome Comparison (optional)
When both proteomes exist:
- compare:
  - primarily by stable CDS anchor (`parent_cds_id`) when present
  - exact AA identity rate
  - number of proteins changed
  - stop-gained/frameshift proxies when reported
- emit `diff/proteome_diff.tsv`.

## Bench Report
`summary/genotyping_bench_report.json` required keys:
- `run_id`
- `reference_id`
- `config_hash_authoritative`, `config_hash_baseline`
- `variant_metrics`
- `consensus_metrics` (nullable)
- `proteome_metrics` (nullable)
- `top_diffs` (bounded list of highest-severity disagreements)

Bench report JSON must pass contract validation via
`workflow/contracts/json_contracts.py`.
