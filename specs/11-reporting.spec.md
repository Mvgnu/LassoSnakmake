---
name: "reporting"
description: "Generate human-facing report bundle from ranked, conservation, and QC outputs"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/reporting.smk"
    - "workflow/scripts/reporting/generate_report.py"
  target:
    - "workflow/rules/reporting.smk"
    - "workflow/scripts/reporting/generate_report.py"
exports:
  - "output/reporting/report_summary.tsv"
  - "output/reporting/report.html"
consumes:
  - "ranking.output/scoring/retrieved_orfs.tsv"
  - "conservation.output/conservation/conservation_metrics.tsv (optional)"
  - "qc_validation.output/qc/qc_report.json (optional)"
verification:
  - "snakemake -n output/reporting/report.html"
status: "active"
---

# Reporting Domain

## Scope
- Produce a deterministic human-readable bundle from machine outputs.
- Keep reporting as a pure consumer domain (no biological inference here).

## Invariants
- Input joins are keyed by `orf_id`.
- Output row ordering follows retrieval order within genome (`genome_id`, `orf_retrieval_rank_within_genome`, `orf_id`).
- HTML rendering must include QC status when available.

## Output Contract
- `report_summary.tsv` carries ranking columns plus available conservation columns.
- optional rule-prediction columns are propagated when present.
- optional conservation family-baseline columns are propagated when present.
- optional conservation family null-calibration columns are propagated when present.
- `report.html` includes run summary, optional QC banner, and retrieved ORF table.

## Test Strategy
- Fixture ranked/conservation/qc files produce stable TSV and HTML with expected row count and QC status markers.
