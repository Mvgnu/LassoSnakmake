---
name: "codon_usage"
description: "Optional organism-derived codon usage profiles for weighted synonymous conservation nulls"
paths:
  current:
    - "workflow/rules/codon_usage.smk"
    - "workflow/scripts/build_codon_usage.py"
  target:
    - "workflow/rules/codon_usage.smk"
    - "workflow/scripts/build_codon_usage.py"
exports:
  - "output/genomes/codon_usage.json"
consumes:
  - "input/*.gbk"
  - "genome_ingest.output/genomes/contigs.tsv"
  - "orf_harvesting.output/orfs/orfs.tsv (when basis=six_frame_highconf)"
verification:
  - "snakemake -n output/genomes/codon_usage.json"
status: "active"
---

# Codon Usage Domain

## Scope
- Build deterministic codon-usage probability profiles for bacterial table 11.
- Provide a reusable artifact consumed by conservation weighted null mode:
  - `conservation.shuffle_mode = weighted_synonymous_replacement`.

## Activation
- Optional domain (`codon_usage.enabled=true`).
- Required when weighted conservation null is selected.

## Invariants
- Deterministic outputs (stable profile ordering and JSON key ordering).
- Explicit basis and scope in artifact metadata:
  - `basis in {cds, six_frame_highconf}`
  - `scope in {per_genome, global}`
- Pseudocount smoothing is explicit and reproducible:
  - probability per amino acid codon set sums to 1.0 (within tolerance).

## Output Contract: codon_usage.json
Required root keys:
- schema_version
- genetic_table
- basis
- scope
- pseudocount
- profiles

Each profile must provide amino-acid codon probability maps with:
- valid codons for the configured genetic table
- probabilities in `[0,1]`
- per-AA codon probability sums constrained to 1.0 (tolerance)

## Test Strategy
- Unit tests validate probability mass and deterministic profile ordering.
- Integration test verifies weighted conservation mode consumes this artifact under config gating.
