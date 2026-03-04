---
name: "genotyping"
description: "Authoritative read-based bacterial genotyping (QC->mapping->variants) with explicit outlier tracking and optional consensus/export seams"
paths:
  current:
    - "workflow/rules/genotyping.smk"
    - "workflow/envs/genotyping.yaml"
    - "workflow/scripts/genotyping/normalize_samples.py"
    - "workflow/scripts/genotyping/qc_reads.py"
    - "workflow/scripts/genotyping/map_reads.py"
    - "workflow/scripts/genotyping/qc_mapping.py"
    - "workflow/scripts/genotyping/call_variants_bcftools.py"
    - "workflow/scripts/genotyping/filter_variants.py"
    - "workflow/scripts/genotyping/coverage_anomalies.py"
    - "workflow/scripts/genotyping/emit_consensus_contigs.py (optional)"
    - "workflow/scripts/genotyping/variant_to_proteome.py (optional)"
  target:
    - "workflow/rules/genotyping.smk"
    - "workflow/envs/genotyping.yaml"
    - "workflow/scripts/genotyping/*"
exports:
  - "output/genotyping/samples.normalized.tsv"
  - "output/genotyping/samples.filtered.tsv"
  - "output/genotyping/qc/raw_reads_qc.tsv"
  - "output/genotyping/mapping/alignment_manifest.tsv"
  - "output/genotyping/qc/mapping_qc.tsv"
  - "output/genotyping/qc/coverage_summary.tsv"
  - "output/genotyping/qc/repeat_regions.bed"
  - "output/genotyping/qc/callable_regions.bed"
  - "output/genotyping/variants/raw_variants.tsv"
  - "output/genotyping/variants/variants.tsv"
  - "output/genotyping/outliers/outliers.tsv"
  - "output/genotyping/summary/genotyping_report.json"
  - "output/genotyping/consensus/contigs.fna (optional)"
  - "output/genotyping/consensus/contigs.tsv (optional)"
  - "output/genotyping/effects/variant_effects.tsv (optional)"
consumes:
  - "pipeline_core.output/provenance/run_manifest.json"
  - "input/genotyping/samples.tsv"
  - "input/genotyping/reference.fna"
  - "genome_ingest.output/genomes/contigs.fna (for optional effects projection)"
  - "genome_ingest.output/genomes/cds.tsv (for optional effects projection)"
verification:
  - "snakemake -n output/genotyping/summary/genotyping_report.json"
status: "active"
---

# Genotyping Domain

## Scope
- Create an authoritative genotype layer from reads:
  - raw QC -> mapping -> post-map QC -> variant calling -> filtering
- Prefer established tools for core primitives, with deterministic wrappers:
  - read QC/filtering: `fastp`
  - mapping: `bwa mem` or `bowtie2`
  - post-map QC/depth: `samtools`
  - variant calling/normalization: `bcftools mpileup/call/norm/view`
- Dependency management:
  - canonical conda environment: `workflow/envs/genotyping.yaml`
  - genotyping rules bind this env to support reproducible execution with `snakemake --use-conda`
- Track outliers explicitly instead of inferring hidden causes:
  - low mapping, high unmapped, coverage gaps, repeat-heavy regions, mixed population signals
- Optional seams:
  - consensus contig emission in genome_ingest contract shape
  - variant-to-proteome projection using shared translation/codon conventions

## Script Responsibilities (Authoritative Split)
- `normalize_samples.py`:
  - sample manifest normalization/validation only (`sample_id`, `fastq_r1`, `fastq_r2`), deterministic ordering.
  - no silent sample row dropping; empty required fields are validation errors.
- `qc_reads.py`:
  - raw read quality/filtering only (`fastp`), emits filtered FASTQs + read QC.
- `map_reads.py`:
  - mapping only (`bwa`/`bowtie2`), emits sorted/indexed BAM + alignment manifest.
- `qc_mapping.py`:
  - mapping/depth quality summarization only, emits `mapping_qc.tsv`, `coverage_summary.tsv`, `depth_by_pos.tsv.gz`.
- `call_variants_bcftools.py`:
  - raw per-site evidence extraction only, emits `raw_variants.tsv` (DP/AD/AF/filter_raw).
- `coverage_anomalies.py`:
  - region-level repeat/callable mask derivation only.
- `filter_variants.py`:
  - authoritative site decision layer:
    - computes `call_state`, `filter_status`, region flags, conflict tags, outliers, and run summary.
    - owns conflict resolution policy (including overlap/conflict handling) before consensus.
- `emit_consensus_contigs.py`:
  - projection layer only:
    - consumes final `variants.tsv` + reference and emits consensus contigs.
    - must not reclassify variant quality/call states.
- `variant_to_proteome.py`:
  - downstream consequence projection from final `variants.tsv`; no variant recategorization.
  - consumes canonical ingest CDS/contig contracts instead of reparsing GBK.

## Activation
- Enabled only when `genotyping.enabled=true`.
- Must be fully config-gated and must not break default GBK/FASTA-based DAGs.
- `genotyping.mode`:
  - `variants_only` (default)
  - `emit_consensus_contigs` (emit consensus `contigs.fna` + `contigs.tsv` in genome_ingest shape and feed genome_ingest outputs)

## Invariants
- Deterministic outputs and sorting for all TSV/JSON artifacts.
- Haploid-aware calling with explicit mixed/uncertain states:
  - `call_state in {fixed_alt, mixed, ambiguous}`
  - default AF semantics:
    - `fixed_alt` when `af > fixed_af_min` (default `>0.6`)
    - `mixed` when `mixed_af_min <= af <= mixed_af_max` (default `0.4..0.6`)
    - otherwise `ambiguous`
- No silent diagnosis for unmapped contamination/insertion scenarios:
  - evidence metrics + outlier records are mandatory.
- BED mask parsing is strict:
  - malformed `repeat_regions.bed` / `callable_regions.bed` rows are errors, not skipped lines.
- Repeat-likeness is coverage-anomaly based and exported as mask BED.
- Variant normalization is explicit before export:
  - split multiallelics, left-align/normalize indels.
- No silent overlap resolution in consensus projection:
  - `variants.tsv` rows with `filter_status=pass` must be non-overlapping within `(sample_id, contig_id)` coordinate space.
  - overlap/conflict handling is owned by `filter_variants.py` before consensus emission.

## Core Output Contracts

### `samples.normalized.tsv`
Required columns:
- `sample_id`, `fastq_r1`, `fastq_r2`
- optional pass-through metadata fields (e.g. `group_id`, `expected_species`, `notes`)

Pairing semantics:
- Pair membership is authoritative from the manifest rows (`fastq_r1` + `fastq_r2`), not inferred from `/1` and `/2` suffixes.
- FASTQ headers may be legacy or modern Illumina format; pairing must not require legacy suffix conventions.

### `qc/mapping_qc.tsv`
Required columns:
- `sample_id`, `total_reads`, `mapped_reads`, `mapping_rate`
- `properly_paired_rate`, `duplicate_rate` (nullable)
- `mean_depth`, `median_depth`, `breadth_1x`, `breadth_10x`
- `toolchain`, `reference_id`

### `qc/coverage_summary.tsv`
Required columns:
- `sample_id`, `contig_id`, `contig_len_nt`
- `mean_depth`, `median_depth`, `breadth_1x`, `breadth_10x`

### `qc/repeat_regions.bed`
Required columns:
- `sample_id`
- `contig_id`, `start`, `end`, `depth_ratio`, `baseline_depth`, `window_mean_depth`, `reason`

### `qc/callable_regions.bed`
- 0-based half-open callable intervals after depth/mapQ/mask policy.
- Required columns:
  - `sample_id`, `contig_id`, `start`, `end`

### `variants/variants.tsv`
Required columns:
- `variant_id`, `sample_id`, `contig_id`, `pos0`, `ref`, `alt`
- `var_type in {snp, ins, del, mnp, complex}`
- `qual`, `dp`, `ad_ref`, `ad_alt`, `af` (nullable where appropriate)
- `call_state in {fixed_alt, mixed, ambiguous}`
- `filter_status in {pass, filtered}`
- `in_repeat_region`, `in_low_coverage_region`
- `notes` (stable tags)
  - include conflict tags such as `overlap_conflict` when applicable
  - include `multi_alt_site` for multi-allelic SNP sites retained for ambiguity encoding

### `outliers/outliers.tsv`
Required columns:
- `sample_id`
- `outlier_type in {low_mapping_rate, high_unmapped_rate, large_coverage_gaps, repeat_heavy, mixed_population_signal, contamination_suspected}`
- `severity in {info, warn, critical}`
- `metric_name`, `metric_value`, `threshold`
- `evidence_ref`, `followup_hint`

### `summary/genotyping_report.json`
Required keys:
- `run_id`, `config_hash`, `reference_id`, `samples_n`
- `per_sample_summary`
- `totals` (fixed/mixed/ambiguous counts)
- `warnings`

## Optional Contracts

### Consensus Contigs (`mode=emit_consensus_contigs`)
`output/genotyping/consensus/contigs.tsv` required columns:
- `genome_id`, `contig_id`, `contig_len_nt`, `source_path`, `contig_sha256`
`output/genotyping/consensus/contigs.fna`:
- deterministic contig ordering by `contig_id`

Consensus policies (`genotyping.consensus.policy`):
- `strict`: apply only `fixed_alt`; keep REF for mixed.
- `majority`: apply `fixed_alt`; for `mixed` apply ALT when `af>fixed_af_min` (default `>0.6`).
- `iupac`: apply `fixed_alt`; encode mixed SNPs as IUPAC ambiguity code (including multi-allelic SNPs using full IUPAC set: `B/D/H/V/N` where applicable).
- `N`: apply `fixed_alt`; encode mixed SNPs as `N`.

Ambiguity handling:
- `genotyping.consensus.mask_ambiguous_with_n=true` masks `call_state=ambiguous` loci with `N` spans in emitted consensus contigs.

### Variant Effects (`genotyping.effects.enabled=true`)
`output/genotyping/effects/variant_effects.tsv` required columns:
- `variant_id`, `sample_id`, `contig_id`, `pos0`, `ref`, `alt`, `af`, `call_state`
- `effect_scope in {cds, six_frame, both}`
- `effect_kind in {synonymous, missense, stop_gained, stop_lost, start_lost, frameshift, inframe_indel, noncoding_or_no_orf_context, uncertain}`
- `frame`, `strand`, `aa_pos`, `aa_ref`, `aa_alt`, `orf_id`, `gene_id`, `notes` (nullable as applicable)

## QC Validation Hooks
When genotyping is enabled:
- validate all genotyping contracts
- assert `variant_id` uniqueness
- assert coordinate/interval bounds against contig lengths
- assert one mapping_qc row per sample
- expose summary counts in QC report:
  - `genotyping_samples_n`
  - `genotyping_outliers_n`
  - `genotyping_variants_fixed_n`
  - `genotyping_variants_mixed_n`
  - `genotyping_variants_ambiguous_n`

## Test Strategy
- Unit tests:
  - normalization and deterministic sorting
  - call-state classification
  - repeat/anomaly window detection determinism
- Integration tests:
  - config-gated dry-run stability
  - fixture e2e producing deterministic report + contract-valid outputs
  - split-haplotype consensus emits two plausible genomes and masks ambiguous sites with `N`
