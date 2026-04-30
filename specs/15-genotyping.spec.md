---
name: "genotyping"
description: "Authoritative read-based bacterial genotyping (QC->mapping->BAM evidence->variants->decision) with explicit outlier tracking and consensus/GBK/effect export seams consuming an upstream reference CDS catalog"
author: "Magnus Ohle"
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
    - "workflow/scripts/genotyping/pileup_evidence.py"
    - "workflow/scripts/genotyping/build_consensus_map.py"
    - "workflow/scripts/genotyping/emit_consensus_gbk.py (optional)"
exports:
  - "output/genotyping/samples.normalized.tsv"
  - "output/genotyping/samples.filtered.tsv"
  - "output/genotyping/qc/raw_reads_qc.tsv"
  - "output/genotyping/mapping/alignment_manifest.tsv"
  - "output/genotyping/qc/mapping_qc.tsv"
  - "output/genotyping/qc/coverage_summary.tsv"
  - "output/genotyping/qc/repeat_regions.bed"
  - "output/genotyping/qc/callable_regions.bed"
  - "output/genotyping/evidence/pileup_by_pos.tsv.gz"
  - "output/genotyping/evidence/pileup_summary.tsv"
  - "output/genotyping/variants/raw_variants.tsv"
  - "output/genotyping/variants/variants.tsv"
  - "output/genotyping/outliers/outliers.tsv"
  - "output/genotyping/summary/genotyping_report.json"
  - "output/genotyping/consensus/consensus_map.tsv.gz (optional)"
  - "output/genotyping/consensus/iupac_map.tsv.gz (optional)"
  - "output/genotyping/consensus/contigs.fna (optional)"
  - "output/genotyping/consensus/contigs.tsv (optional)"
  - "output/genotyping/consensus/consensus.chain (optional)"
  - "output/genotyping/consensus/consensus.gbk (optional)"
  - "output/genotyping/effects/variant_effects.tsv (optional)"
  - "output/genotyping/proteome/proteome.faa (optional)"
  - "output/genotyping/proteome/proteome.tsv (optional)"
consumes:
  - "pipeline_core.output/provenance/run_manifest.json"
  - "input/genotyping/samples.tsv"
  - "input/genotyping/reference.fna"
  - "genome_ingest.output/genomes/contigs.fna (for optional effects/proteome projection)"
  - "cds_annotation.output/cds_annotation/reference/cds.catalog.tsv (for optional effects/proteome projection)"
verification:
  - "snakemake -n output/genotyping/summary/genotyping_report.json"
status: "active"
---

# Genotyping Domain (Authoritative)

## Scope
- Create an authoritative genotype layer from reads:
  - raw QC -> mapping -> post-map QC -> BAM evidence extraction -> variant candidates -> authoritative decision layer.
- Prefer established tools for core primitives, with deterministic wrappers:
  - read QC/filtering: `fastp`
  - mapping: `bwa mem` or `bowtie2`
  - post-map QC/depth: `samtools`
  - candidate discovery: `bcftools mpileup/call/norm/view`
- Add an explicit evidence seam from BAM (pileup) so we can:
  - compute base support across all mapped reads/candidates per position
  - count insertion/deletion support directly from CIGAR
  - derive a final IUPAC + indel-aware consensus model under pipeline policy.
- Track outliers explicitly instead of inferring hidden causes:
  - low mapping, high unmapped, coverage gaps, repeat-heavy regions, mixed population signals, indel noise.
- Optional seams:
  - consensus map + iupac map export
  - consensus contig emission in genome_ingest contract shape
  - consensus GBK export (feature lift/projection)
  - downstream effect/proteome projection using the upstream reference CDS catalog.
- Reference CDS discovery is explicitly upstream of this domain.

## Script Responsibilities (Authoritative Split)

### Inputs / manifests
- `normalize_samples.py`:
  - sample manifest normalization/validation only (`sample_id`, `fastq_r1`, `fastq_r2`), deterministic ordering.
  - no silent sample row dropping; empty required fields are validation errors.

### QC + mapping
- `qc_reads.py`:
  - raw read quality/filtering only (`fastp`), emits filtered FASTQs + read QC.
- `map_reads.py`:
  - mapping only (`bwa`/`bowtie2`), emits sorted/indexed BAM + alignment manifest.
- `qc_mapping.py`:
  - mapping/depth quality summarization only, emits `mapping_qc.tsv`, `coverage_summary.tsv`, and depth tracks.

### Evidence extraction (new)
- `pileup_evidence.py`:
  - authoritative read evidence extraction from BAM only:
    - per-position counts of A/C/G/T/N
    - per-position deletion counts (reads with D spanning the position)
    - per-position insertion counts (reads with I after the position), including top inserted sequence.
  - does not decide final calls; it only emits evidence tables.

### Candidate variant discovery
- `call_variants_bcftools.py`:
  - raw candidate variant extraction only, emits `raw_variants.tsv` (DP/AD/AF/qual/filter_raw).
  - normalization is explicit before export (split multiallelics, left-align indels).

### Masks + anomaly regions
- `coverage_anomalies.py`:
  - region-level repeat/callable mask derivation only.

### Authoritative site decision layer
- `filter_variants.py`:
  - authoritative decision layer:
    - consumes candidate sites from `raw_variants.tsv`.
    - when `pileup_by_pos.tsv.gz` is provided, recomputes SNP and simple indel support from BAM pileup counts before classification.
    - computes `call_state`, `filter_status`, region flags, conflict tags, outliers, and run summary.
    - owns conflict resolution policy (including overlap/conflict handling) before consensus.
  - baseline comparison must remain meaningful:
    - authoritative `genotyping` uses pileup evidence for site decisions.
    - `genotyping_baseline` keeps bcftools-derived DP/AD/AF decisions through the same output contract.

### Consensus model + exports
- `build_consensus_map.py`:
  - projection + consensus model layer:
    - consumes `variants.tsv`, reference, callable/repeat masks, and `pileup_by_pos.tsv.gz`
    - emits:
      - `consensus_map.tsv.gz` (base call + indel call decisions in reference coordinate space)
      - `iupac_map.tsv.gz` (minimal per-position base call map, one char per site)
      - optional `consensus.chain`.
  - must not reclassify variant quality/call states.
  - indel-adjusted consensus FASTA is the primary downstream sequence artifact; legacy GBK/CDS coordinate lift-over is intentionally not required for frameshifted regions. Downstream ORF harvesting should rediscover ORFs from the emitted consensus sequence.
- `emit_consensus_contigs.py`:
  - sequence emission only:
    - consumes `consensus_map.tsv.gz` (preferred) or `variants.tsv` (legacy)
    - emits consensus contigs in genome_ingest shape (`contigs.fna` + `contigs.tsv`).
  - must never reclassify calls.
- `emit_consensus_gbk.py` (optional):
  - exports a GBK for the consensus genome:
    - consumes reference CDS catalog (`cds_annotation.output/cds_annotation/reference/cds.catalog.tsv`)
    - consumes `consensus.chain` and/or consensus map calls
    - emits `consensus.gbk` and reports CDS made partial/frameshifted.
- `variant_to_proteome.py` (optional):
  - downstream consequence projection from final `variants.tsv` + consensus decisions.
  - consumes the upstream CDS catalog plus reference contigs instead of reparsing GBK.
  - emits `variant_effects.tsv` plus deterministic proteome FASTA (`proteome.faa`).

## Activation
- Enabled only when `genotyping.enabled=true`.
- Fully config-gated and must not break default GBK/FASTA-based DAGs.

### Modes
`genotyping.mode`:
- `variants_only` (default)
- `consensus_maps` (emit `consensus_map.tsv.gz` + `iupac_map.tsv.gz`)
- `emit_consensus_contigs` (emit contigs in genome_ingest shape)
- `emit_consensus_gbk` (requires consensus_maps; emits GBK)
- `full` (consensus_maps + contigs + effects/proteome)

## Evidence Model (new)
- Evidence is derived directly from BAM pileups and exported for auditability.
- Evidence extraction is deterministic, coordinate-bounded, and quality-filtered under config control.

## Invariants
- Deterministic outputs and sorting for all TSV/JSON artifacts.
- JSON handoffs are contract-validated in `workflow/contracts/json_contracts.py`.
- Haploid-aware calling with explicit mixed/uncertain states:
  - `call_state in {fixed_alt, mixed, ambiguous}`
  - authoritative AF values are pileup-derived when pileup evidence is available.
  - default authoritative AF semantics:
    - `fixed_alt` when `af > fixed_af_min`
    - `mixed` when `mixed_af_min <= af <= mixed_af_max`
    - otherwise `ambiguous`
- Indel semantics:
  - indels are first-class variants (`var_type in {ins, del, complex}`)
  - insertion support is taken from the pileup top inserted sequence at the VCF anchor position.
  - deletion support is taken from deletion counts across the deleted reference span.
  - indel application policy is explicit and config-driven (consensus section).
- No silent diagnosis for unmapped contamination/insertion scenarios:
  - evidence metrics + outlier records are mandatory.
- BED mask parsing is strict:
  - malformed `repeat_regions.bed` / `callable_regions.bed` rows are errors.
- Variant normalization is explicit before export.
- No silent overlap resolution in consensus projection:
  - `variants.tsv` rows with `filter_status=pass` must be non-overlapping within `(sample_id, contig_id)` coordinate space.
  - overlap/conflict handling is owned by `filter_variants.py` before consensus emission.

## Core Output Contracts

### `evidence/pileup_by_pos.tsv.gz` (new)
Required columns:
- `sample_id`, `contig_id`, `pos0`, `ref_base`
- `dp` (depth after filters)
- `a`, `c`, `g`, `t`, `n` (counts)
- `del` (deletion-supporting read count at this position)
- `ins` (insertion-supporting read count after this position)
- `ins_top_seq` (nullable), `ins_top_count` (nullable)

Notes:
- `ins_top_seq` is the most frequent inserted sequence observed at `(contig_id, pos0)` after filters.
- Inserted sequences are reported in reference-forward orientation.

### `variants/variants.tsv`
Required columns:
- `variant_id`, `sample_id`, `contig_id`, `pos0`, `ref`, `alt`
- `var_type in {snp, ins, del, mnp, complex}`
- `qual`, `dp`, `ad_ref`, `ad_alt`, `af` (nullable)
- `call_state in {fixed_alt, mixed, ambiguous}`
- `filter_status in {pass, filtered}`
- `in_repeat_region`, `in_low_coverage_region`
- `notes` (stable tags)

### `outliers/outliers.tsv`
Required columns:
- `sample_id`
- `outlier_type in {low_mapping_rate, high_unmapped_rate, large_coverage_gaps, repeat_heavy, mixed_population_signal, contamination_suspected}`
- `severity in {info, warn, critical}`
- `metric_name`, `metric_value`, `threshold`
- `evidence_ref` (nullable), `followup_hint`

### `summary/genotyping_report.json`
Required keys:
- `run_id`, `config_hash`, `reference_id`, `samples_n`
- `per_sample_summary` (mapping + variant counts + outlier counts)
- `totals` (variant_count_fixed, variant_count_mixed, variant_count_ambiguous)
- `warnings`
- evidence extraction summary stats.

## Optional Contracts

### Consensus maps (`mode=consensus_maps` or higher)
`output/genotyping/consensus/consensus_map.tsv.gz` required columns:
- `sample_id`, `contig_id`, `pos0`
- `ref_base`, `dp`
- `call_base` (single char: A/C/G/T/N or IUPAC)
- `call_base_state in {fixed, mixed, ambiguous, masked}`
- `call_del` (bool), `call_del_len` (int, nullable)
- `call_ins` (bool), `call_ins_seq` (nullable)
- `call_indel_state in {none, fixed, mixed, ambiguous}`
- `mask_reason` (nullable)
- `notes` (stable tags)

`output/genotyping/consensus/iupac_map.tsv.gz` required columns:
- `sample_id`, `contig_id`, `pos0`, `call_base`

`output/genotyping/consensus/consensus.chain`:
- optional coordinate transform artifact from reference to consensus.

### Consensus contigs (`mode=emit_consensus_contigs` or higher)
`output/genotyping/consensus/contigs.tsv` required columns:
- `genome_id` (`sample_id`)
- `contig_id` (`{sample_id}::{ref_contig_id}`)
- `contig_len_nt`
- `source_path`
- `contig_sha256`

`output/genotyping/consensus/contigs.fna`:
- deterministic contig ordering by `contig_id`.

### Consensus policies
`genotyping.consensus.base_policy`:
- `strict`: apply only `fixed_alt`; keep REF for mixed.
- `majority`: apply `fixed_alt`; for `mixed` apply ALT when `af>fixed_af_min`.
- `iupac`: apply `fixed_alt`; encode mixed SNPs as IUPAC ambiguity code.
- `N`: apply `fixed_alt`; encode mixed SNPs as `N`.

`genotyping.consensus.indel_policy`:
- `strict`: apply only `fixed_alt` indels; ignore mixed; mask ambiguous.
- `majority`: apply indels when `af>fixed_af_min`; otherwise ignore/mask by config.
- `mask`: never apply non-fixed indels; mask a configurable window around them.

Mask controls:
- `genotyping.consensus.mask_ambiguous_with_n=true` masks `call_state=ambiguous` loci with `N`.
- `genotyping.consensus.indel_mask_window_bp` default `10`.

### Variant effects + proteome (`genotyping.effects.enabled=true`)
`output/genotyping/effects/variant_effects.tsv` required columns:
- `variant_id`, `sample_id`, `contig_id`, `pos0`, `ref`, `alt`, `af`, `call_state`
- `effect_scope in {cds, six_frame, both}`
- `effect_kind in {synonymous, missense, stop_gained, stop_lost, start_lost, frameshift, inframe_indel, noncoding_or_no_orf_context, uncertain}`
- `frame`, `strand`, `aa_pos`, `aa_ref`, `aa_alt`, `orf_id`, `gene_id`, `notes`

Notes:
- overlapping CDS hits must emit one effect row per affected CDS/ORF context; `variant_id` is therefore not unique in `variant_effects.tsv`

`output/genotyping/proteome/proteome.tsv` required columns:
- `sample_id`, `orf_id`, `gene_id` (nullable), `contig_id`
- `cds_start0`, `cds_end0`, `strand`, `frame`
- `aa_len`, `aa_sha256`
- `is_partial` (bool), `has_frameshift` (bool)
- `notes`

## QC Validation Hooks
When genotyping is enabled:
- validate all genotyping contracts
- assert `variant_id` uniqueness
- assert all bed intervals and positions are within contig length
- assert mapping_qc rows exist for all samples
- assert pileup evidence row bounds and depth consistency tolerances
- expose summary counts in QC report:
  - `genotyping_samples_n`
  - `genotyping_outliers_n`
  - `genotyping_variants_fixed_n`
  - `genotyping_variants_mixed_n`
  - `genotyping_variants_ambiguous_n`
  - `genotyping_pileup_positions_n`
  - `genotyping_pileup_mean_dp`

## Test Strategy
- Unit tests:
  - normalization and deterministic sorting
  - call-state classification (SNP + indel)
  - pileup evidence determinism on fixed BAM fixture
  - IUPAC encoding table correctness
- Integration tests:
  - config-gated dry-run stability
  - fixture e2e producing deterministic report + contract-valid outputs
  - consensus_maps produces stable `iupac_map` + `consensus_map`
  - full mode produces deterministic proteome.
