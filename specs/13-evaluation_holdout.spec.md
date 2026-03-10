---
name: "evaluation_holdout"
description: "Optional deterministic leave-one-accession-out ESM cosine retrieval benchmark"
paths:
  current:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/evaluation/make_holdout_cases.py"
    - "workflow/scripts/evaluation/run_holdout_esm.py"
    - "workflow/scripts/evaluation/compare_holdout.py"
  target:
    - "workflow/rules/evaluation_holdout.smk"
    - "workflow/scripts/evaluation/make_holdout_cases.py"
    - "workflow/scripts/evaluation/run_holdout_esm.py"
    - "workflow/scripts/evaluation/compare_holdout.py"
exports:
  - "output/bench/holdout/holdout_cases.tsv"
  - "output/bench/holdout/esm/holdout_topk.tsv"
  - "output/bench/holdout/esm/holdout_top_hits.tsv"
  - "output/bench/holdout/esm/holdout_summary.json"
  - "output/bench/holdout/bench_compare.json"
consumes:
  - "input/validated_precursors.faa"
  - "dataset.output/candidates/precursor_dataset.tsv"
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
- Build explicit holdout cases from candidate coordinates or validated accession-linked precursor sequences.
- Run in-project ESM cosine retrieval against ORFs with leave-one-accession-out exclusion.
- Aggregate method summaries into a stable comparison artifact.

## Activation
- Enabled only when `evaluation_holdout.enabled=true`.
- Must be optional and excluded from default core analysis targets unless explicitly enabled.

## Invariants
- Deterministic case generation:
  - case rows are sorted deterministically
  - case_id is stable hash over accession + locus coordinates + contig context
- Truth bank and retrieval behavior are explicit:
  - `evaluation_holdout.truth_source=dataset` is the default, so cases come from `precursor_dataset.tsv`
  - each case excludes every validated truth embedding with the held-out accession/anchor from its reference bank
  - search candidates come from `orfs.tsv` in either the oracle window or all ORFs from the case genome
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
  - `evaluation_holdout.cluster_hits=true` clusters candidate hits by ORF coordinate overlap, not by peptide identity
  - two hits belong to the same cluster when their ORF intervals overlap by more than `80%`
    of the shorter interval length
  - clustering is evaluated within a case on genomic coordinates and is deterministic
  - representative per cluster is selected by stable rule: highest score, tie-break by `orf_id` lexical order
  - `cluster_hits=false` preserves per-ORF ranking behavior
- Retrieval scoring is explicit and deterministic:
  - the method embeds the validation bank once with the configured ESM2 model
  - for each case, the held-out accession is removed from the validation bank before similarity is computed
  - ORFs in the selected search scope are embedded and ranked by `best_similarity` cosine score
  - `candidate_top_n_mean_similarity` is computed from the same grouped Top-N logic used by ESM scoring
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
  - summary includes method version tag + key config knobs (`model`, `layer`, `reference_top_n`, `search_scope`)

## Legacy Behavior Alignment (scoring-and-benching)
- Aligned:
  - leave-one-accession-out evaluation protocol
  - deterministic case extraction from canonical candidate coordinates or ingest CDS features
  - ORF retrieval from the held-out genome/window rather than ranking only validated peptides
  - cosine similarity against all validated embeddings except the held-out accession
  - Top-K locus success metrics (`top1/top5/top10/top50`) and holdout match counts
  - accession normalization behavior (`pep=` accession and version suffix stripping)
- Intentionally different in v2 core:
  - v2 `esm_cosine_loo` is fully in-project and contract-validated; it does not invoke external `lasso_workbench` runtime objects
  - v2 uses canonical ORF TSV input rather than reparsing GBK files inside the benchmark method
  - v2 currently standardizes one method output contract; legacy HMM threshold metrics (`tp/fp/fn/tn`, e-value sweeps) remain outside this method contract
  - v2 case generation is first-class (`holdout_cases.tsv`) to guarantee reproducible sharding and deterministic limit behavior
- Planned extension surface:
  - additional holdout methods can be added as new method outputs under the same `holdout_topk.tsv` + `holdout_top_hits.tsv` + `holdout_summary.json` contracts

## Current Limitation
- Dataset-truth exclusion is currently keyed by `anchor_id`, not `source_locus_id`.
- This means holdout prevents same-anchor leakage into the reference bank, but does not yet enforce strict same-locus exclusion for all candidates derived from a single source ORF/locus.
- The current benchmark is therefore accession/anchor-level leave-one-out, not full locus-level leave-one-out.

## Config Surface
- `evaluation_holdout.method=esm_cosine_loo` is the current supported method.
- `evaluation_holdout.top_k_candidates` controls how many highest-ranked candidates are emitted per case in `holdout_top_hits.tsv` (default `10`, minimum `1`).
- `evaluation_holdout.reference_top_n` controls the grouped Top-N mean similarity emitted for each hit (default `5`, minimum `1`).
- `evaluation_holdout.search_scope` controls retrieval breadth:
  - `oracle_window` (default): use `evaluation_holdout.window_nt` around each locus
  - `genome_wide`: search all ORFs in `case.genome_id`
- `evaluation_holdout.model`, `layer`, `device`, `max_residues`, and `chunk_overhang` configure the ESM2 embedding pass used by the benchmark.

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
- candidate_top_n_mean_similarity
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
- reference_top_n
- model
- layer

## Test Strategy
- Unit tests for case generator determinism and stable case_id.
- Unit tests for clustered vs non-clustered ranking behavior under fixed overlap-driven inputs.
- Unit tests for cosine retrieval ordering under a fixed embedding stub with held-out accession exclusion.
- Unit tests assert duplicate peptide sequence alone does not trigger clustering when coordinates do not overlap enough.
- Contract tests for cases/topk/summary validators.
- Gating test (`snakemake -n`) proving DAG resolves when enabled/disabled.
