---
name: "conservation"
description: "Empirical codon-shuffle null distributions over retrieved ORFs using exact peptide-hash recurrence across the ORF universe"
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
  - "orf_harvesting.output/orfs/orfs.tsv"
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
  4) output p-values / z-scores with deterministic seeding
- Optional (`conservation.frameaware_enabled=true`):
  - run frame-aware translated survival+identity analysis in a separate script/output.
  - frame-aware stop handling is fixed: terminal `*` is trimmed; internal `*` is rejected.
  - frame-aware null basis is configurable via `conservation.frameaware_null_basis`:
    - `translated_frame_synonymous` (preserve translated-frame amino acids).
    - `frame_agnostic_other_frames` (default; shuffle in the two non-candidate frames and evaluate in the candidate frame).
  - frame-agnostic mode frame choice is configurable via:
    - `conservation.frameaware_other_frame_selection in {cycle, random}`.

## Invariants
- No mocking: all extraction must use real ORF coordinates from `orfs.tsv`.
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

## Porting Notes vs Root Experimental Null
- Current primary conservation metric is full-ORF DNA pairwise identity + recurrence keyed by exact `peptide_hash` matches in `orfs.tsv`.
- Root experimental implementation (`experimental/constraint_conservation`) frame-aware translated survival/identity metrics are ported as an optional separate output:
  - `output/conservation/conservation_frameaware_metrics.tsv`
  - produced by `workflow/scripts/conservation/check_conservation_frameaware.py` when `conservation.frameaware_enabled=true`.
  - frame-aware assumptions are explicit: 0-based frame offsets from occurrences contract, and configurable null basis (`translated_frame_synonymous` vs `frame_agnostic_other_frames`).

## Test Strategy
- Fixture candidate with known repeated occurrence yields stable metrics and stable p-values under seed=42.
- Unit tests verify shuffle invariants for `within_aa_permutation` and reject unknown shuffle mode values.
- Weighted mode tests verify codon_usage profile consumption and per-genome scope enforcement.
