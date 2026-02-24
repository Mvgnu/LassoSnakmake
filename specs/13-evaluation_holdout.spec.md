---
name: "evaluation_holdout"
description: "Optional deterministic leave-one-accession-out holdout benchmarking harness"
paths:
  current:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/make_holdout_cases.py"
    - "workflow/scripts/run_holdout_identity.py"
    - "workflow/scripts/compare_holdout.py"
  target:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/make_holdout_cases.py"
    - "workflow/scripts/run_holdout_identity.py"
    - "workflow/scripts/compare_holdout.py"
exports:
  - "output/bench/holdout/holdout_cases.tsv"
  - "output/bench/holdout/identity/holdout_topk.tsv"
  - "output/bench/holdout/identity/holdout_summary.json"
  - "output/bench/holdout/bench_compare.json"
consumes:
  - "input/validated_precursors.faa"
  - "genome_ingest.output/genomes/contigs.tsv"
  - "orf_harvesting.output/orfs/orfs.tsv"
  - "pipeline_core.output/provenance/run_manifest.json"
verification:
  - "snakemake -n output/bench/holdout/bench_compare.json"
status: "active"
---

# Evaluation Holdout Domain

## Scope
- Provide a deterministic, config-gated model-quality benchmark domain (not runtime profiling).
- Build explicit holdout cases from genome loci and validated accession-linked precursor sequences.
- Run one or more methods that emit method-comparable Top-K artifacts.
- Aggregate method summaries into a stable comparison artifact.

## Activation
- Enabled only when `evaluation_holdout.enabled=true`.
- Must be optional and excluded from default core analysis targets unless explicitly enabled.

## Invariants
- Deterministic case generation:
  - case rows are sorted deterministically
  - case_id is stable hash over accession + locus coordinates + contig context
- Method outputs are deterministic:
  - sorted by `(case_id, method)`
  - `top1/top5/top10/top50` are integer 0/1 indicators
- Optional hit clustering is deterministic and config-driven:
  - `evaluation_holdout.cluster_hits=true` clusters candidate hits by normalized peptide sequence (`I/L`-normalized uppercase)
  - representative per cluster is selected by stable rule: highest score, tie-break by `orf_id` lexical order
  - `cluster_hits=false` preserves per-ORF ranking behavior
- Contracts first:
  - cases/topk/summary artifacts are validated before write
- Reproducibility:
  - summary includes `run_id` + `config_hash`
  - summary includes method version tag + key config knobs

## Legacy Behavior Alignment (scoring-and-benching)
- Aligned:
  - peptidase-accession leave-one-accession-out evaluation protocol
  - deterministic locus/case extraction from GBK CDS features
  - Top-K locus success metrics (`top1/top5/top10/top50`) and holdout match counts
  - accession normalization behavior (`pep=` accession and version suffix stripping)
- Intentionally different in v2 core:
  - v2 `identity_loo` method is fully in-project and contract-validated; it does not invoke external `lasso_workbench` runtime objects
  - v2 currently standardizes one method output contract; legacy HMM threshold metrics (`tp/fp/fn/tn`, e-value sweeps) remain outside this method contract
  - v2 case generation is first-class (`holdout_cases.tsv`) to guarantee reproducible sharding and deterministic limit behavior
- Planned extension surface:
  - additional holdout methods can be added as new method outputs under the same `holdout_topk.tsv` + `holdout_summary.json` contracts

## Output Contracts

### holdout_cases.tsv
Required columns:
- case_id
- peptidase_accession
- genome_id, contig_id
- record_id
- locus_start, locus_end
- window_start, window_end
- truth_seqs_hash

### holdout_topk.tsv
Required columns:
- case_id
- method
- peptidase_accession
- rank
- top1, top5, top10, top50
- candidate_count
- holdout_match_count

### holdout_summary.json
Required keys:
- method
- run_id
- config_hash
- cases_evaluated
- ranking_topk (`top1/top5/top10/top50`)
- cluster_hits (bool)

## Test Strategy
- Unit tests for case generator determinism and stable case_id.
- Unit tests for clustered vs non-clustered ranking behavior under fixed inputs.
- Contract tests for cases/topk/summary validators.
- Gating test (`snakemake -n`) proving DAG resolves when enabled/disabled.
