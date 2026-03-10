---
name: "qc_validation"
description: "Cross-domain correctness checks + determinism checks + pipeline sanity assertions"
paths:
  current:
    - "workflow/rules/qc_validation.smk"
    - "workflow/scripts/qc/qc_validate.py"
  target:
    - "workflow/rules/qc_validation.smk"
    - "workflow/scripts/qc/qc_validate.py"
exports:
  - "output/qc/qc_report.json"
consumes:
  - "dataset.output/candidates/precursor_dataset.tsv"
  - "embeddings.output/embeddings/candidate_ids.txt (if embeddings enabled)"
  - "scoring outputs (if enabled)"
  - "ranking output"
  - "mapping outputs (if enabled)"
  - "conservation output (if enabled)"
  - "conservation frameaware output (if enabled)"
  - "codon_usage output (if weighted conservation null enabled)"
  - "genotyping outputs (if enabled)"
  - "probe output (if enabled)"
  - "evaluation holdout outputs (if enabled)"
verification:
  - "snakemake -n output/qc/qc_report.json"
status: "active"
---

# QC Validation Domain

## Scope
- Provide a single place that proves the run is “not lying”.
- Validates contracts across domain boundaries and produces a machine-readable report.

## Invariants (must check)
- candidate_id uniqueness in dataset
- join integrity:
  - ORF retrieval scoring TSVs cover subset of ORFs from `orfs.tsv`
  - ranking output only references ORFs present in retrieval score TSVs
  - merged ranking rows preserve per-genome rank contiguity (`orf_retrieval_rank_within_genome == 1..N` within each genome)
- embeddings integrity:
  - len(candidate_ids.txt) == embeddings tensor M (if enabled)
- mapping integrity:
  - if peptide_mapping enabled, all top-N ranked candidates or retrieval-selected candidates either:
    - have >=1 occurrence, or
    - are explicitly marked as “unmapped” with reason
- conservation integrity:
  - if enabled, metrics rows correspond to conservation candidate source set:
    - ranked retrieval ORFs/candidate-mapped peptides when `conservation.candidate_source=ranking`
    - ESM retrieval-selected ORF set when `conservation.candidate_source=esm_scores`
  - if frameaware enabled, frameaware metrics rows follow the same source rule
  - if weighted null enabled, codon usage artifact passes contract validation and contains required genome profiles
- genotyping integrity:
  - if enabled, genotyping contracts pass validation (`mapping_qc`, `variants`, `outliers`, report)
  - authoritative + baseline + bench genotyping JSON reports pass `json_contracts` validators
  - `variant_id` uniqueness enforced
  - per-sample mapping rows cover normalized sample manifest
  - genotyping `pos0` coordinates stay within per-sample contig bounds
  - repeat/callable BED intervals stay within per-sample contig bounds
- probe integrity:
  - if enabled, probe score TSV passes contract validation
- evaluation integrity:
  - if enabled, holdout cases/topk/summary artifacts pass contract validation
  - holdout summary `run_id` + `config_hash` match pipeline provenance

## Output Contract: qc_report.json
- ok: bool
- failures: list[str]
- summary counts (dataset_n, ranked_n, occurrences_n, conservation_n)
- summary may include optional counts such as:
  - `conservation_frameaware_n`
  - `probe_n`
  - `bench_cases_n`
  - `codon_usage_profiles_n`
  - `genotyping_samples_n`
  - `genotyping_outliers_n`
  - `genotyping_variants_fixed_n`
  - `genotyping_variants_mixed_n`
  - `genotyping_variants_ambiguous_n`
- config hash + run_id reference

## Test Strategy
- Run QC against fixture pipeline outputs and assert ok=true.
- Negative tests: intentionally drop a column or duplicate candidate_id and ensure ok=false.
