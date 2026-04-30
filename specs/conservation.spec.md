---
name: "conservation"
description: "Empirical codon-shuffle null distributions over retrieved ORFs using exact peptide-hash recurrence across the ORF universe"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/conservation/check_conservation.py"
    - "workflow/scripts/conservation/check_conservation_frameaware.py"
  target:
    - "workflow/rules/conservation.smk"
    - "workflow/scripts/conservation/check_conservation.py"
    - "workflow/scripts/conservation/check_conservation_frameaware.py"
exports:
  - "output/conservation/conservation_metrics.tsv"
  - "output/conservation/conservation_frameaware_metrics.tsv (optional)"
consumes:
  - "ranking.output/scoring/retrieved_orfs.tsv (selection_source=ranking)"
  - "scoring.output/scoring/esm_orf_scores.tsv (selection_source=esm_orf_scores)"
  - "orf_harvesting.output/orfs/orf_index.sqlite"
  - "genome_ingest.output/genomes/contigs.fna"
  - "codon_usage.output/genomes/codon_usage.json (required when shuffle_mode=weighted_synonymous_replacement)"
verification:
  - "snakemake -n output/conservation/conservation_metrics.tsv"
status: "active"
---

# Conservation Domain (v2)

## Scope
- For top retrieved ORFs selected by `conservation.selection_source`:
  - `ranking`: use `retrieved_orfs.tsv`
  - `esm_orf_scores`: use `esm_orf_scores.tsv` sorted by the configured ESM retrieval metric
  - selection breadth is explicit:
    - `conservation.selection_scope=global`: take the global top `conservation.top_n`
    - `conservation.selection_scope=per_genome`: take the top `conservation.top_n` within each genome
  1) gather all genomic occurrences across the harvested ORF universe by exact `peptide_hash`
  2) compute observed conservation/recurrence metrics
  3) compute empirical null distribution via synonymous codon shuffling
  4) optionally compute a reference-family peptide baseline from the input family sequences
  5) output p-values / z-scores with deterministic seeding
- Optional (`conservation.frameaware_enabled=true`):
  - run frame-aware translated survival+identity analysis in a separate script/output.
  - frame-aware stop handling is fixed: terminal `*` is trimmed; internal `*` is rejected.
  - frame-aware null basis is configurable via `conservation.frameaware_null_basis`:
    - `translated_frame_synonymous` (preserve translated-frame amino acids).
    - `frame_agnostic_other_frames` (default; shuffle in the two non-candidate frames and evaluate in the candidate frame).
  - frame-agnostic mode frame choice is configurable via:
    - `conservation.frameaware_other_frame_selection in {cycle, random}`.

## Invariants
- No mocking: all extraction must use real ORF coordinates from the ORF SQLite index.
- Reproducible RNG:
  - global seed from config.seed
  - per-selected-ORF seed = blake2b(orf_id) XOR config.seed
- Null model is documented and stable:
  - default `conservation.shuffle_mode=within_aa_permutation`:
    - keep codon 0 fixed
    - shuffle codons within amino-acid groups only (preserves per-AA codon multiset)
    - preserve trailing non-triplet remainder bases unchanged
  - optional `conservation.shuffle_mode=synonymous_replacement`:
    - replace each codon with any synonymous codon (AA-preserving, composition-changing)
  - optional `conservation.shuffle_mode=weighted_synonymous_replacement`:
    - replace each codon with synonymous choices weighted by codon_usage profile probabilities
    - profile selection is controlled by `conservation.codon_usage_scope`:
      - `per_genome` selects profile by `occurrence.genome_id`
      - `global` uses one global profile for all genomes
    - basis and smoothing are explicit:
      - `conservation.codon_usage_basis in {cds, six_frame_highconf}`
      - `conservation.codon_usage_pseudocount` controls smoothing in codon_usage artifact creation
  - emit N, mean, std, pvalue, zscore
- Selection is deterministic:
  - global selection sorts by the chosen source metric with stable tie-breaks
  - per-genome selection sorts within genome first, then emits the concatenated selected set in deterministic `(genome_id, source_rank, orf_id)` order
- Optional reference-family baseline is explicit and separate from the null model:
  - enabled by `conservation.reference_family_baseline_enabled=true`
  - source is config-driven:
    - `conservation.reference_family_source=dataset`: consume `precursor_dataset.tsv`
    - `conservation.reference_family_source=validated_faa`: consume `conservation.reference_family_faa`
  - metric is config-driven:
    - `best_identity`
    - `top_n_mean_identity`
  - the baseline uses peptide-sequence identity against the reference family and emits a separate z-score:
    - it does not replace the codon-shuffle null z-score
    - it exists to contextualize whether a retrieved ORF looks family-like relative to the internal spread of the input family
  - baseline generation is fail-fast:
    - requires at least 2 reference family peptides
    - requires explicit FASTA path when `reference_family_source=validated_faa`
- Optional reference-family null calibration is explicit and reuses the same null computation as selected retrieved ORFs:
  - enabled by `conservation.reference_family_null_baseline_enabled=true`
  - requires `conservation.reference_family_source=dataset`
  - requires `dataset.enabled=true`
  - calibration members are read from `precursor_dataset.tsv` in deterministic `candidate_id` order
  - calibration uses `source_locus_id` plus the dataset ORF index / contig source:
    - canonical `output/orfs/orf_index.sqlite` and `output/genomes/*` when `dataset.source_input_dir` is unset
    - auxiliary `output/dataset_source/orfs/orf_index.sqlite` and `output/dataset_source/genomes/*` when `dataset.source_input_dir` is set
  - calibration reuses the configured conservation null exactly:
    - same `conservation.shuffle_mode`
    - same codon-usage settings when applicable
    - same `conservation.shuffle_iterations`
    - same `genetic_table`
  - emitted values contextualize the selected ORF null z-score rather than replacing it:
    - `reference_family_null_z_baseline_mean`
    - `reference_family_null_z_baseline_std`
    - `reference_family_null_z_relative`

## Output Contract: conservation_metrics.tsv
Required columns:
- orf_id
- peptide_hash
- genome_id, contig_id
- observed_recurrence (e.g. #genomes with hit)
- observed_identity_metric(s)
- null_N, null_mean, null_std
- p_value, z_score
- notes/warnings (optional, but stable; currently includes shuffle mode tag)
  - includes explicit coercion tags when undefined identities are normalized for numeric contract stability:
    - `observed_identity=undefined_to_zero`
    - `null_identity_nan_to_zero=true`
Optional columns when `conservation.reference_family_baseline_enabled=true`:
- reference_family_identity_score
- reference_family_identity_baseline_mean
- reference_family_identity_baseline_std
- reference_family_identity_z
Optional columns when `conservation.reference_family_null_baseline_enabled=true`:
- reference_family_null_z_baseline_mean
- reference_family_null_z_baseline_std
- reference_family_null_z_relative

## Porting Notes vs Root Experimental Null
- Current primary conservation metric is full-ORF DNA pairwise identity + recurrence keyed by exact `peptide_hash` matches in the ORF SQLite index.
- Root experimental implementation (`experimental/constraint_conservation`) frame-aware translated survival/identity metrics are ported as an optional separate output:
  - `output/conservation/conservation_frameaware_metrics.tsv`
  - produced by `workflow/scripts/conservation/check_conservation_frameaware.py` when `conservation.frameaware_enabled=true`.
  - frame-aware assumptions are explicit: 0-based frame offsets from occurrences contract, and configurable null basis (`translated_frame_synonymous` vs `frame_agnostic_other_frames`).

## Test Strategy
- Fixture candidate with known repeated occurrence yields stable metrics and stable p-values under seed=42.
- Unit tests verify shuffle invariants for `within_aa_permutation` and reject unknown shuffle mode values.
- Weighted mode tests verify codon_usage profile consumption and per-genome scope enforcement.
