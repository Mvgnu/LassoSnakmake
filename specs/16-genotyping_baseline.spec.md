---
name: "genotyping_baseline"
description: "Baseline (usual-toolchain) read-based genotyping: fastp->bwa/bowtie2->bcftools->setGT->consensus (+ optional Prodigal/SnpEff) for benchmarking vs authoritative genotyping"
author: "Magnus Ohle"
paths:
  current: []
  target:
    - "workflow/rules/genotyping_baseline.smk"
    - "workflow/envs/genotyping_baseline.yaml"
    - "workflow/scripts/genotyping_baseline/*"
    - "workflow/scripts/genotyping_baseline/hardcall_gt_setgt.sh"
    - "workflow/scripts/genotyping_baseline/vcf_to_variants_tsv.py"
    - "workflow/scripts/genotyping_baseline/consensus_bcftools.py"
    - "workflow/scripts/genotyping_baseline/prodigal_on_consensus.py (optional)"
    - "workflow/scripts/genotyping_baseline/snpeff_annotate.py (optional)"
exports:
  - "output/genotyping_baseline/samples.normalized.tsv"
  - "output/genotyping_baseline/qc/raw_reads_qc.tsv"
  - "output/genotyping_baseline/mapping/alignment_manifest.tsv"
  - "output/genotyping_baseline/qc/mapping_qc.tsv"
  - "output/genotyping_baseline/qc/coverage_summary.tsv"
  - "output/genotyping_baseline/qc/repeat_regions.bed"
  - "output/genotyping_baseline/qc/callable_regions.bed"
  - "output/genotyping_baseline/variants/raw.vcf.gz"
  - "output/genotyping_baseline/variants/raw_variants.tsv"
  - "output/genotyping_baseline/variants/variants.tsv"
  - "output/genotyping_baseline/outliers/outliers.tsv"
  - "output/genotyping_baseline/summary/genotyping_baseline_report.json"
  - "output/genotyping_baseline/consensus/consensus.fna (optional)"
  - "output/genotyping_baseline/consensus/consensus.chain (optional)"
  - "output/genotyping_baseline/consensus/contigs.fna (optional)"
  - "output/genotyping_baseline/consensus/contigs.tsv (optional)"
  - "output/genotyping_baseline/proteome/prodigal.gbk (optional)"
  - "output/genotyping_baseline/proteome/prodigal.faa (optional)"
  - "output/genotyping_baseline/effects/snpeff.vcf.gz (optional)"
  - "output/genotyping_baseline/effects/variant_effects.tsv (optional)"
consumes:
  - "pipeline_core.output/provenance/run_manifest.json"
  - "input/genotyping/samples.tsv"
  - "input/genotyping/reference.fna"
  - "input/genotyping/reference.gbk (optional, required when snpEff is enabled)"
verification:
  - "snakemake -n output/genotyping_baseline/summary/genotyping_baseline_report.json"
status: "active"
---

# Genotyping Baseline Domain (Usual Toolchain)

## Scope
- Provide a baseline pipeline that reflects common practice:
  - fastp QC -> bwa/bowtie2 -> bcftools mpileup/call/norm -> simple filter -> consensus with bcftools.
- Purpose:
  - generate comparable artifacts for benchmarking vs authoritative `genotyping`
  - keep policy minimal and tool-default aligned where feasible.
  - preserve a clear contrast with authoritative genotyping: baseline decisions are made from bcftools-derived VCF fields, not from the custom pileup evidence table.

## Activation
- Enabled only when `genotyping_baseline.enabled=true`.
- Must not break default DAGs when disabled.

## Baseline Principles
- Prefer established tools for decisions where possible:
  - filtering via bcftools expressions (DP/QUAL/AF thresholds)
  - consensus via `bcftools consensus` (mask + chain + mark options)
- Any policy is explicit and config-driven so benchmark diffs are interpretable.

## Script Responsibilities (Baseline)

### Manifests + QC + mapping
- `normalize_samples.py`, `qc_reads.py`, `map_reads.py`, `qc_mapping.py` may be reused from `genotyping` or reimplemented as thin wrappers.
- Outputs must remain contract-identical.

### Variant calling
- Emit `variants/raw.vcf.gz` using:
  - `bcftools mpileup` + `bcftools call`
  - `bcftools norm` (split multiallelics, left-align indels)
- Emit `raw_variants.tsv` by converting VCF fields (DP/AD/AF/QUAL).

### Hardcall GT for consensus
- `hardcall_gt_setgt.sh`:
  - sets GT states from AF/DP/QUAL thresholds using `bcftools +setGT` and/or `bcftools filter`
  - creates VCF GT states that encode:
    - fixed calls as hom-alt
    - mixed calls as het (optional when IUPAC is requested)
    - ambiguous as missing.

### Consensus
- `consensus_bcftools.py`:
  - uses `bcftools consensus` to emit:
    - `consensus.fna`
    - `consensus.chain`
  - honors masks:
    - callable_regions as included regions
    - repeat_regions as masked regions
  - supports:
    - `--iupac-codes` for mixed calls
    - `--mark-del`, `--mark-ins` for debug artifacts only when explicitly enabled.

### Optional proteome/effect exports
- `prodigal_on_consensus.py`:
  - runs Prodigal on consensus FASTA
  - emits `prodigal.gbk` + `prodigal.faa`.
  - this remains a benchmark/baseline annotation path, not the canonical CDS anchor space.
- `snpeff_annotate.py`:
  - builds/uses snpEff database from reference GBK
  - annotates baseline VCF
  - converts annotations to `variant_effects.tsv` bench-compatible schema.

## Invariants
- Deterministic outputs and sorting for all TSV/JSON artifacts.
- Normalization explicit before export (split multiallelics, left-align indels).
- Outputs must be comparable to authoritative genotyping:
  - `variants.tsv` uses the authoritative schema keys.
  - summary reports include thresholds and tool versions.
- JSON summary outputs must pass contract validation in `workflow/contracts/json_contracts.py`.

## Core Output Contracts

### `variants/variants.tsv`
Required columns:
- `variant_id`, `sample_id`, `contig_id`, `pos0`, `ref`, `alt`
- `var_type in {snp, ins, del, mnp, complex}`
- `qual`, `dp`, `ad_ref`, `ad_alt`, `af` (nullable)
- `call_state in {fixed_alt, mixed, ambiguous}`
- `filter_status in {pass, filtered}`
- `in_repeat_region`, `in_low_coverage_region`
- `notes` (stable tags)

Baseline mapping:
- `call_state` derived from AF thresholds (config-driven).
- `dp`, `ad_ref`, `ad_alt`, and `af` are the bcftools-exported values from `raw_variants.tsv`.
- Baseline must not consume `genotyping/evidence/pileup_by_pos.tsv.gz`; that table belongs to the authoritative branch.
- overlap/conflict tags may be emitted, but baseline does not resolve conflicts beyond normalization.

## Optional Contracts

### Consensus
- `consensus.fna` + `consensus.chain` emitted when `genotyping_baseline.consensus.enabled=true`.
- `contigs.fna` + `contigs.tsv` optional for ingest-shape downstream use.

### Prodigal outputs
- `prodigal.gbk`, `prodigal.faa` emitted only when enabled.

### snpEff outputs
- `snpeff.vcf.gz` and `variant_effects.tsv` emitted only when enabled and reference GBK exists.

## Test Strategy
- Unit tests:
  - VCF-to-TSV conversion determinism
  - AF-to-call_state mapping determinism
- Integration tests:
  - gated dry-run stability
  - fixture e2e producing deterministic baseline report and contract-valid outputs.
