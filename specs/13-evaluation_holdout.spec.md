---
name: "evaluation_holdout"
description: "Optional deterministic leave-one-accession-out holdout benchmarking harness"
paths:
  current:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/evaluation/make_holdout_cases.py"
    - "workflow/scripts/evaluation/run_holdout_identity.py"
    - "workflow/scripts/evaluation/compare_holdout.py"
  target:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/evaluation/make_holdout_cases.py"
    - "workflow/scripts/evaluation/run_holdout_identity.py"
    - "workflow/scripts/evaluation/compare_holdout.py"
exports:
  - "output/bench/holdout/holdout_cases.tsv"
  - "output/bench/holdout/identity/holdout_topk.tsv"
  - "output/bench/holdout/identity/holdout_top_hits.tsv"
  - "output/bench/holdout/identity/holdout_summary.json"
  - "output/bench/holdout/bench_compare.json"
consumes:
  - "input/validated_precursors.faa"
  - "genome_ingest.output/genomes/contigs.tsv"
  - "genome_ingest.output/genomes/cds.tsv"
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
- Fail-fast truth parsing:
  - `truth_source=validated_faa` requires parseable `pep=...` accession headers for all records
  - fallback accession parsing (when `pep=` token is absent) matches generic accession-like tokens
    of the form `{prefix}_{digits}` without hard-coded prefix-length restrictions
  - unresolved accession parsing is an error (no silent record drops)
- Method outputs are deterministic:
  - sorted by `(case_id, method)`
  - `top1/top5/top10/top50` are integer 0/1 indicators
  - per-case top-hit rows are deterministically sorted by `(case_id, method, hit_rank, candidate_orf_id)`
- Optional hit clustering is deterministic and config-driven:
  - `evaluation_holdout.cluster_hits=true` clusters candidate hits by exact peptide sequence
  - representative per cluster is selected by stable rule: highest score, tie-break by `orf_id` lexical order
  - `cluster_hits=false` preserves per-ORF ranking behavior
- Contracts first:
  - cases/topk/summary artifacts are validated before write
- Empty-case guard:
  - holdout case generation must produce at least one case row; empty outputs are treated as configuration/input mismatch errors
- Case generation consumes ingest contracts (`contigs.tsv`, `cds.tsv`) and does not reparse GBK directly.
- Search scope is explicit and config-driven:
  - `evaluation_holdout.search_scope=oracle_window`: recompute `[locus_start-window_nt, locus_end+window_nt]` (clipped to contig bounds)
    using locus coordinates derived from bench truth inputs
  - `evaluation_holdout.search_scope=genome_wide`: evaluate all ORFs in the case genome (window columns still emitted for traceability)
- Reproducibility:
  - summary includes `run_id` + `config_hash`
  - `run_manifest.json` is contract-validated before summary emission (no fallback defaults)
  - summary includes method version tag + key config knobs

## Legacy Behavior Alignment (scoring-and-benching)
- Aligned:
  - peptidase-accession leave-one-accession-out evaluation protocol
  - deterministic locus/case extraction from canonical ingest CDS features (`output/genomes/cds.tsv`)
  - Top-K locus success metrics (`top1/top5/top10/top50`) and holdout match counts
  - accession normalization behavior (`pep=` accession and version suffix stripping)
- Intentionally different in v2 core:
  - v2 `identity_loo` method is fully in-project and contract-validated; it does not invoke external `lasso_workbench` runtime objects
  - v2 currently standardizes one method output contract; legacy HMM threshold metrics (`tp/fp/fn/tn`, e-value sweeps) remain outside this method contract
  - v2 case generation is first-class (`holdout_cases.tsv`) to guarantee reproducible sharding and deterministic limit behavior
- Planned extension surface:
  - additional holdout methods can be added as new method outputs under the same `holdout_topk.tsv` + `holdout_top_hits.tsv` + `holdout_summary.json` contracts

## Config Surface
- `evaluation_holdout.top_k_candidates` controls how many highest-ranked candidates are emitted per case in `holdout_top_hits.tsv` (default `10`, minimum `1`).
- `evaluation_holdout.search_scope` controls retrieval breadth:
  - `oracle_window` (default): use `evaluation_holdout.window_nt` around each locus
  - `genome_wide`: search all ORFs in `case.genome_id`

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

### holdout_top_hits.tsv
Required columns:
- case_id
- method
- peptidase_accession
- hit_rank
- candidate_orf_id
- candidate_peptide_seq
- candidate_score
- is_holdout (0/1)

### holdout_summary.json
Required keys:
- method
- run_id
- config_hash
- cases_evaluated
- search_scope
- ranking_topk (`top1/top5/top10/top50`)
- cluster_hits (bool)

## Test Strategy
- Unit tests for case generator determinism and stable case_id.
- Unit tests for clustered vs non-clustered ranking behavior under fixed inputs.
- Contract tests for cases/topk/summary validators.
- Gating test (`snakemake -n`) proving DAG resolves when enabled/disabled.
