---
name: "probe_validation"
description: "Optional stochastic probe benchmark (positives vs sampled ORF decoys) integrated in Snakemake"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/probe_validation.smk"
    - "workflow/scripts/evaluation/stochastic_probe_decoys.py"
    - "workflow/scripts/embeddings/embed_candidates.py"
  target:
    - "workflow/rules/probe_validation.smk"
    - "workflow/scripts/evaluation/stochastic_probe_decoys.py"
    - "workflow/scripts/embeddings/embed_candidates.py"
exports:
  - "output/probe/stochastic_probe_scores.tsv"
  - "output/probe/stochastic_probe_summary.json"
consumes:
  - "orf_harvesting.output/orfs/orfs.tsv"
  - "dataset.output/candidates/precursor_dataset.tsv (positive_source=dataset)"
  - "probe_validation.positive_faa (positive_source=fasta)"
verification:
  - "snakemake -n output/probe/stochastic_probe_summary.json"
status: "active"
---

# Probe Validation Domain

## Scope
- Optional domain that quantifies separation between positives and random ORF decoys.
- Produces deterministic probe metrics from sampled decoys and configured embedding backend.

## Activation
- Enabled only when `probe_validation.enabled=true`.
- `positive_source` controls positive set:
  - `dataset`: uses `precursor_dataset.tsv`
  - `fasta`: uses `probe_validation.positive_faa`

## Invariants
- Deterministic decoy sampling using `config.seed`.
- No dependency on `lasso_workbench`; all logic is local to this repo.
- Supports `aa_composition` and `esm2` backends.
- Probe output TSV follows contract (`type`, `seq_id`, `best_similarity`, `top_n_mean_similarity`).

## Test Strategy
- Unit tests validate script behavior with `aa_composition`.
- DAG dry-run tests validate optional domain gating.
