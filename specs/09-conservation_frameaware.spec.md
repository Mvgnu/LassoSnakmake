---
name: "conservation_frameaware"
description: "Optional frame-aware translated survival/identity conservation metrics"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/conservation/check_conservation_frameaware.py"
  target:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/conservation/check_conservation_frameaware.py"
exports:
  - "output/conservation/conservation_frameaware_metrics.tsv"
consumes:
  - "ranking.output/scoring/retrieved_orfs.tsv (selection_source=ranking)"
  - "scoring.output/scoring/esm_orf_scores.tsv (selection_source=esm_orf_scores)"
  - "orf_harvesting.output/orfs/orf_index.sqlite"
  - "genome_ingest.output/genomes/contigs.fna"
  - "codon_usage.output/genomes/codon_usage.json (required when shuffle_mode=weighted_synonymous_replacement)"
verification:
  - "snakemake -n output/conservation/conservation_frameaware_metrics.tsv"
status: "active"
---

# Conservation Frameaware Domain

## Scope
- Optional, separate conservation analysis that evaluates translated peptide behavior per occurrence using occurrence coordinates.
- Computes:
  - observed translated survival rate (fraction of occurrences without in-frame stop codons)
  - observed translated pairwise identity
  - empirical null distributions under configured codon-shuffle mode

## Activation
- Enabled only when:
  - `conservation.enabled=true`
  - `conservation.frameaware_enabled=true`

## Invariants
- ORF selection source is explicit via `conservation.selection_source`:
  - `ranking` or `esm_orf_scores`.
- Candidate selection breadth is explicit:
  - `conservation.selection_scope=global` selects the global top `conservation.top_n`
  - `conservation.selection_scope=per_genome` selects the top `conservation.top_n` within each genome
- Uses real ORF coordinates from the ORF SQLite index and contig FASTA.
- Applies frame-aware translation with configured `genetic_table` (default 11).
- Frame semantics are explicit:
  - frame-aware conservation operates on ORF-local DNA slices.
  - the selected ORF frame is local frame `0`.
  - the alternative frames for null evaluation are local frames `1` and `2`.
- Deterministic per-candidate seeding:
  - seed = blake2b(orf_id) XOR config.seed
- Uses the same `conservation.shuffle_mode` contract as primary conservation.
  - includes `weighted_synonymous_replacement` with codon usage profiles selected by `conservation.codon_usage_scope`.
- Optional reference-family peptide baseline mirrors the primary conservation domain:
  - enabled by `conservation.reference_family_baseline_enabled=true`
  - uses the configured input-family source and metric
  - emits a separate family-relative z-score alongside frame-aware survival/identity metrics
- Optional reference-family null calibration mirrors the primary conservation domain:
  - enabled by `conservation.reference_family_null_baseline_enabled=true`
  - requires `conservation.reference_family_source=dataset`
  - calibrates against dataset-family ORFs using the same frame-aware null configuration:
    - same `conservation.shuffle_mode`
    - same `conservation.frameaware_null_basis`
    - same `conservation.frameaware_other_frame_selection`
    - same `conservation.shuffle_iterations`
    - same `genetic_table`
  - emits:
    - `reference_family_null_z_identity_baseline_mean`
    - `reference_family_null_z_identity_baseline_std`
    - `reference_family_null_z_identity_relative`
  - this interprets frame-aware `z_identity` against the known family under the same null, not instead of `z_identity`
- Null-model basis is explicit:
  - `conservation.frameaware_null_basis = translated_frame_synonymous`:
    - synonymous shuffling is applied in codons of the translated frame itself (after frame offset),
    - preserving amino-acid identity in that translated frame null basis.
    - in its current form this is usually low-information for within-genome/intra-candidate testing,
      but it is retained as a clean basis for future cross-genome (inter-genome) conservation analysis.
  - `conservation.frameaware_null_basis = frame_agnostic_other_frames` (default):
    - for an occurrence in frame `f`, null codon shuffling is applied in one of the other two frames
      `g in {0,1,2} \\ {f}`,
    - shuffled DNA is then translated/evaluated in the candidate frame `f`,
    - this provides a non-degenerate null in non-CDS contexts where protecting frame `f` is not desired.
  - `conservation.frameaware_other_frame_selection` controls frame-`g` selection for
    `frame_agnostic_other_frames`:
    - `cycle` (deterministic iteration alternation across the two other frames),
    - `random` (deterministic seeded random choice per null replicate).
- Stop handling is explicit and fixed:
  - translated peptides with internal `*` are rejected.
  - a terminal `*` is allowed and trimmed before survival/identity/null scoring.

## Output Contract: conservation_frameaware_metrics.tsv
Required columns:
- orf_id
- peptide_hash
- genome_id, contig_id
- observed_recurrence
- observed_survival
- observed_identity
- null_N
- null_survival_mean, null_survival_std
- null_identity_mean, null_identity_std
- p_survival, p_identity
- z_identity
- Notes field carries stable coercion tags when undefined identities are normalized:
  - `observed_identity=undefined_to_zero`
  - `null_identity_nan_to_zero=true`
Optional columns when `conservation.reference_family_baseline_enabled=true`:
- reference_family_identity_score
- reference_family_identity_baseline_mean
- reference_family_identity_baseline_std
- reference_family_identity_z
Optional columns when `conservation.reference_family_null_baseline_enabled=true`:
- reference_family_null_z_identity_baseline_mean
- reference_family_null_z_identity_baseline_std
- reference_family_null_z_identity_relative

## Test Strategy
- Determinism test with seed=42 on synthetic fixtures.
- Contract validation tests for p-value bounds and null_N constraints.
- Stop-handling tests assert terminal `*` is trimmed while internal `*` remains rejecting.
- Null-basis tests assert `translated_frame_synonymous` preserves translated-frame amino-acid sequence by construction.
- Null-basis tests assert `frame_agnostic_other_frames` shuffles only the two non-candidate frames.
- Weighted null tests assert codon_usage profile consumption and scope-tagged notes in outputs.
