---
name: "contracts"
description: "Typed contracts for TSV/FASTA/SQLite outputs and shared ID/coordinate conventions"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/contracts/"
    - "workflow/contracts/tsv.py"
    - "workflow/contracts/fasta.py"
    - "workflow/contracts/ids.py"
    - "workflow/contracts/coords.py"
    - "workflow/contracts/json_contracts.py"
    - "workflow/contracts/embeddings.py"
    - "workflow/contracts/orf_types.py"
  target:
    - "workflow/contracts/"
exports:
  - "validate_* functions for each TSV output schema"
  - "stable id constructors: candidate_id, orf_id, peptide_hash"
  - "coordinate helpers (0-based half-open enforcement)"
  - "embedding config contract: LongEmbeddingConfig"
  - "shared ORF transient type contract: TransientORF"
consumes:
  - "none (pure validation helpers)"
verification:
  - "pytest -q workflow/contracts/tests"
status: "active"
---

# Contracts Domain

## Scope
- Define the shared language between domains:
  - columns, types, required fields
  - stable ID derivations
  - coordinate conventions

## Invariants
- Contracts are pure (no IO beyond validating provided frames/paths).
- Contracts are versioned implicitly by repo commit; schema drift requires updating contract validators.
- Ranked outputs enforce contiguous ranks (`candidate_rank == 1..N`).
- Conservation outputs enforce `null_N >= 1` and `p_value in [0,1]`.
- JSON contracts enforce manifest/QC required keys (`software_versions.python`, `software_versions.snakemake`, `config_hash`, `run_id`).
- Probe outputs enforce stable schema and deterministic sort (`type`, `seq_id`).

## Required Contracts (minimum)
- `orf_index` (TSV + SQLite)
- `precursor_dataset.tsv`
- `candidate_embeddings.pt` + `candidate_ids.txt`
- `hmm_orf_scores.tsv`
- `esm_orf_scores.tsv`
- `retrieved_orfs.tsv`
- `retrieved_orf_regions.tsv`
- `probe/stochastic_probe_scores.tsv` (optional probe domain)
- `bench/holdout_cases.tsv` (optional evaluation_holdout domain)
- `bench/*/holdout_topk.tsv` + `bench/*/holdout_top_hits.tsv` + `bench/*/holdout_summary.json` (optional evaluation_holdout methods)
- `candidate_occurrences.tsv` (peptide mapping output)
- `mapping_queries.tsv` (`query_id + peptide_seq`, optional when `peptide_mapping.source=query`)
- `genomes/cds.tsv` (canonical CDS coordinate metadata from genome_ingest)
- `genotyping/samples.normalized.tsv` (optional genotyping domain)
- `genotyping/qc/mapping_qc.tsv` (optional genotyping domain)
- `genotyping/variants/variants.tsv` (optional genotyping domain)
- `genotyping/outliers/outliers.tsv` (optional genotyping domain)
- `genotyping/effects/variant_effects.tsv` (optional genotyping domain)
- `genotyping/summary/genotyping_report.json` (optional genotyping domain)
- `genomes/codon_usage.json` (optional codon_usage domain; required for weighted conservation null)
- `conservation_metrics.tsv`
- `conservation_frameaware_metrics.tsv` (optional)
- `qc_report.json`
- `run_manifest.json`

## Ranking CDS-Backmap Extension
- `retrieved_orfs.tsv` is allowed to carry ranking-side CDS annotation columns in addition to the core retrieval columns:
  - `maps_to_cds` (bool)
  - `mapped_cds_id` (nullable string)
  - `mapped_protein_id` (nullable string)
  - `mapped_cds_product` (nullable string)
- Semantics:
  - `maps_to_cds=true` means the ranked ORF maps to a CDS in the same genome by:
    - same `contig_id`
    - same `strand`
    - same `frame`
    - same numerical stop coordinate
  - the mapping contract does not require ORF start equality with the CDS
  - if multiple CDS rows satisfy the same stop-codon key, deterministic tie-break rules must be specified in the owning ranking spec/implementation

## Test Strategy
- Golden fixtures: small TSV rows validated by the contract functions.
- Coordinate enforcement tests: reject 1-based, reject end<start, reject missing strand/frame.
- Negative contract tests for per-genome retrieval rank contiguity, conservation p-value bounds, and manifest/QC required fields.
