---
name: "conservation_frameaware"
description: "Optional frame-aware translated survival/identity conservation metrics"
paths:
  current:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/check_conservation_frameaware.py"
  target:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/check_conservation_frameaware.py"
exports:
  - "output/conservation/conservation_frameaware_metrics.tsv"
consumes:
  - "ranking.output/scoring/ranked_candidates.tsv"
  - "peptide_mapping.output/mapping/candidate_occurrences.tsv"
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
- Uses real coordinates from `candidate_occurrences.tsv` and contig FASTA.
- Applies frame-aware translation with bacterial table 11.
- Frame semantics are explicit:
  - `frame` is consumed from occurrences contract and must be `0/1/2`.
  - translation offset is exactly that 0-based frame value (not `% 3` reinterpretation).
- Deterministic per-candidate seeding:
  - seed = blake2b(candidate_id) XOR config.seed
- Uses the same `conservation.shuffle_mode` contract as primary conservation.
  - includes `weighted_synonymous_replacement` with codon usage profiles selected by `conservation.codon_usage_scope`.
- Null-model basis is explicit:
  - `conservation.frameaware_null_basis = core_frame0` (default):
    - synonymous shuffling is applied in the canonical core codon frame (core DNA starting at index 0),
    - then translated in the occurrence frame offset for survival/identity scoring.
  - `conservation.frameaware_null_basis = translated_frame_synonymous`:
    - synonymous shuffling is applied in codons of the translated frame itself (after frame offset),
    - preserving amino-acid identity in that translated frame null basis.
- Stop handling is explicit and configurable:
  - `conservation.frameaware_stop_policy = strict_no_stop` (default): any `*` rejects that translated hit.
  - `conservation.frameaware_stop_policy = allow_terminal_stop`: allows a terminal `*` (trimmed), rejects internal `*`.

## Output Contract: conservation_frameaware_metrics.tsv
Required columns:
- candidate_id
- observed_recurrence
- observed_survival
- observed_identity
- null_N
- null_survival_mean, null_survival_std
- null_identity_mean, null_identity_std
- p_survival, p_identity
- z_identity

## Test Strategy
- Determinism test with seed=42 on synthetic fixtures.
- Contract validation tests for p-value bounds and null_N constraints.
- Stop-policy tests assert differing observed survival under `strict_no_stop` vs `allow_terminal_stop`.
- Null-basis tests assert `translated_frame_synonymous` preserves translated-frame amino-acid sequence by construction.
- Weighted null tests assert codon_usage profile consumption and scope-tagged notes in outputs.
