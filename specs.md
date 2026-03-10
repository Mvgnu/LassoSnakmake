---
name: "snakemake-workflow-v2"
description: "Authoritative mini-readme/spec index for the LabRotation-2026 Snakemake Pipeline v2"
paths:
  snakefile: "LabRotation-2026/Snakefile"
  config: "LabRotation-2026/workflow/config.yaml"
  config_schema: "LabRotation-2026/workflow/config.schema.yaml"
  domains: "LabRotation-2026/specs/00-domains.md"
  contracts: "LabRotation-2026/workflow/contracts/"
  tests:
    - "LabRotation-2026/tests/config.smoke.yaml"
    - "LabRotation-2026/tests/fixtures/"
    - "LabRotation-2026/tests/"
exports:
  - "tests/tmp/smoke_output/provenance/run_manifest.json"
  - "tests/tmp/smoke_output/qc/qc_report.json"
verification:
  dry_run: ".venv/bin/python -m snakemake -n --configfile tests/config.smoke.yaml -- all"
  e2e: ".venv/bin/python -m snakemake --cores 1 --configfile tests/config.smoke.yaml -- tests/tmp/smoke_output/qc/qc_report.json"
  tests: ".venv/bin/python -m pytest -q"
status: "active"
---

# LabRotation-2026 Pipeline v2 (Mini Readme)

This file is the authoritative top-level index for the Snakemake pipeline specs.
Domain-level truth lives in `specs/*.spec.md`, with execution/dependency order in `specs/00-domains.md`.

## What This Pipeline Is
- End-to-end, config-gated Snakemake workflow for reproducible family-guided ORF discovery and validation.
- Enumerates 6-frame ORFs beyond CDS, builds validated peptide reference families, retrieves similar ORFs genome by genome, and evaluates conservation with empirical null models.
- Supports optional genotyping branches:
  - authoritative policy-owned branch (`genotyping`)
  - usual-toolchain baseline branch (`genotyping_baseline`)
  - comparison harness (`genotyping_bench`).
- Enforces typed contracts, provenance manifests, and QC assertions to prevent silent drift.

## Core Domains (Execution Spine)
1. `pipeline_core`: config normalization + manifest/provenance
2. `contracts`: shared schemas/validators/ID+coordinate conventions
3. `genotyping` (optional): authoritative read-based truth layer with BAM evidence, explicit decision states, and optional consensus maps/contigs/GBK/proteome seams
4. `genotyping_baseline` (optional): baseline branch using `bcftools` + `setGT` + `bcftools consensus`, optional Prodigal/snpEff seams
5. `genotyping_bench` (optional): concordance and diff harness between authoritative and baseline genotyping outputs
6. `genome_ingest`: canonical contig FASTA + contig metadata TSV + canonical CDS metadata TSV (`output/genomes/cds.tsv`)
7. `orf_harvesting`: 6-frame ORFs + SQLite index + peptide recurrence + ORF summary/report artifacts
8. `peptide_mapping`: AA -> ORF/DNA occurrences + windows
9. `dataset`: stable candidate set from lab anchors/motifs
10. `embeddings`: deterministic embedding tensor + metadata
11. `scoring`: deterministic HMM/ESM retrieval scoring of ORFs against the validated reference family
12. `ranking`: per-genome ORF retrieval ranking plus overlap-clustered genomic regions
13. `conservation`: recurrence/identity + codon-shuffle empirical nulls
14. `qc_validation`: cross-domain contract and consistency checks
15. `reporting`: human-readable report bundle

## Optional Domains
- `conservation_frameaware`: translated survival+identity metrics on occurrence frames
- `probe_validation`: stochastic positive-vs-decoy probe checks
- `evaluation_holdout`: leave-one-accession-out holdout benchmark with deterministic optional hit clustering
- `codon_usage`: organism-derived codon usage profiles for weighted conservation nulls
- `genotyping`: authoritative branch with BAM pileup evidence + policy-owned consensus decisions
- `genotyping_baseline`: usual-toolchain branch for comparable consensus/effect outputs
- `genotyping_bench`: comparison harness for variant/consensus/proteome concordance metrics

## Non-Negotiable Invariants
- Config gating must not break DAG resolution.
- IDs are stable:
- `candidate_id` across dataset and embeddings
- `orf_id` across retrieval scoring, retrieval ranking, and conservation selection
  - `orf_id` / `peptide_hash` across ORF harvesting, peptide mapping, retrieval scoring, and retrieval ranking
- Coordinates are 0-based half-open (`[start,end)`), strand stored separately.
- Outputs are deterministically sorted.
- Null-model RNG is deterministic (`config.seed` + derived per-candidate/per-iteration seeds).
- Domain interfaces are contract-validated (TSV/FASTA/SQLite/JSON).
- Rules are conda-bound for reproducible execution (`snakemake --use-conda`).
- Genetic code usage is config-driven via `genetic_table` (default 11) and propagated across ORF/codon/conservation/effects domains.
- `peptide_mapping` source selection is explicit (`dataset` or `query`); there is no implicit auto-detection fallback.

## Environment Contracts
- `workflow/envs/core.yaml`: baseline pipeline Python stack for non-embedding domains.
- `workflow/envs/embeddings.yaml`: torch + transformers stack for embeddings/probe/ESM scoring + QC with embedding checks.
- `workflow/envs/genotyping.yaml`: genotyping toolchain (`fastp`, `bwa`/`bowtie2`, `samtools`, `bcftools`) plus Python stack.
- `workflow/envs/genotyping_baseline.yaml`: baseline-branch toolchain env (`bcftools`, consensus helpers, optional Prodigal/snpEff).
- `workflow/envs/genotyping_bench.yaml`: comparison harness env for deterministic concordance/diff jobs.
- When `embeddings.enabled=true`, manifest capture fails fast if required HF stack deps (`torch`, `transformers`, `huggingface_hub`) are unavailable.

## Conservation Null Modes
- ORF selection source into null analysis is explicit:
  - `conservation.selection_source=ranking` uses the ranked retrieval output.
  - `conservation.selection_source=esm_orf_scores` uses the ESM ORF retrieval output ordered by configured retrieval metric.
  - `conservation.selection_scope=global` applies `conservation.top_n` globally.
  - `conservation.selection_scope=per_genome` applies `conservation.top_n` within each genome before null analysis.
- `within_aa_permutation` (default): preserves per-AA codon multiset.
- `synonymous_replacement`: uniform synonymous replacement.
- `weighted_synonymous_replacement` (opt-in): weighted synonymous replacement from `codon_usage.json`.
  - CDS-based codon usage is sourced from `genome_ingest` `cds.tsv` (single source of truth), not per-domain GBK parsing.
  - Requires: `codon_usage.enabled=true`
  - Key knobs:
    - `conservation.codon_usage_scope`: `per_genome` | `global`
    - `conservation.codon_usage_basis`: `cds` | `six_frame_highconf`
    - `conservation.codon_usage_pseudocount`: smoothing

## Retrieval Notes
- Discovery retrieval is ORF-scoped:
  - validated/dataset peptides define the family reference bank
  - ORFs are the scored search space
  - scoring emits ORF-keyed modality TSVs
  - ranking surfaces the best ORFs per genome for downstream wet-lab follow-up
- HMM retrieval:
  - the profile is either provided or built deterministically from the validated family
  - every ORF in each genome is scored with `hmmsearch`
- ESM retrieval:
  - every ORF is embedded and scored against the reference embedding bank
  - primary metrics are `esm_similarity_score` (best cosine hit) and `esm_top_n_mean_similarity`
  - grouped Top-N mean follows the original `locus=` grouping logic from the legacy scoring scripts
- Clustering happens after scoring:
  - `retrieved_orf_regions.tsv` collapses hits that overlap by more than 80% of the shorter interval
  - clustering does not alter the underlying ORF score tables

## Embeddings Notes
- `embeddings.backend=esm2` uses masked-residue pooling and requires HuggingFace `transformers`.
- Long sequence embedding is native (`workflow/scripts/embeddings/esm_long_embedder.py`).
- ESM scoring defaults to in-DAG dataset reference mode (`scoring.esm_reference_mode=dataset_reference`) using generated candidate embeddings as the validated family bank.
- Optional external reference mode (`scoring.esm_reference_mode=external`) consumes `scoring.esm_reference_pt` + `scoring.esm_reference_ids` and fails fast if artifacts are missing.

## Holdout Evaluation Notes
- Enabled with `evaluation_holdout.enabled=true`.
- Method: `evaluation_holdout.method=esm_cosine_loo`
- Retrieval breadth is explicit via `evaluation_holdout.search_scope`:
  - `oracle_window` (recompute around locus using `evaluation_holdout.window_nt`)
  - `genome_wide` (all ORFs in `case.genome_id`)
- Produces deterministic cases and ESM retrieval artifacts:
  - `output/bench/holdout/holdout_cases.tsv`
  - `output/bench/holdout/esm/holdout_topk.tsv`
  - `output/bench/holdout/esm/holdout_top_hits.tsv`
  - `output/bench/holdout/esm/holdout_summary.json`
  - `output/bench/holdout/bench_compare.json`
- Optional deterministic dedupe-by-sequence ranking behavior:
  - `evaluation_holdout.cluster_hits=true`

## Genotyping Notes
- `genotyping` authoritative branch:
  - Enabled with `genotyping.enabled=true`.
  - Tooling: `fastp`, `bwa|bowtie2`, `samtools`, `bcftools`.
  - Adds explicit BAM evidence exports (`pileup_by_pos.tsv.gz`, `pileup_summary.tsv`) before final call decisions.
  - Final policy-owned site decisions remain in `filter_variants.py` (`call_state`, `filter_status`, conflicts, outliers).
  - Optional consensus modes:
    - `variants_only`
    - `consensus_maps`
    - `emit_consensus_contigs`
    - `emit_consensus_gbk`
    - `full`
  - Supports explicit base/indel policies:
    - `genotyping.consensus.base_policy`
    - `genotyping.consensus.indel_policy`
    - `genotyping.consensus.indel_mask_window_bp`.
- `genotyping_baseline` branch:
  - Enabled with `genotyping_baseline.enabled=true`.
  - Uses usual baseline chain: `bcftools mpileup/call/norm` -> `+setGT` -> `bcftools consensus`.
  - Optional baseline seams: Prodigal and snpEff.
- `genotyping_bench` branch:
  - Enabled with `genotyping_bench.enabled=true`.
  - Compares authoritative vs baseline variants first, then optional consensus/proteome diffs.
  - Emits deterministic `variant_diff.tsv`, `variant_metrics.tsv`, and `genotyping_bench_report.json`.

## Quick Verification
- Canonical command wrappers (repo root):
  - `make dryrun`
  - `make smoke-dryrun`
  - `make smoke-run`
  - `make test`
  - `make typecheck`
- Dry-run full smoke DAG:
  - `.venv/bin/python -m snakemake -n --configfile tests/config.smoke.yaml -- all`
- Run smoke target to QC:
  - `.venv/bin/python -m snakemake --cores 1 --configfile tests/config.smoke.yaml -- tests/tmp/smoke_output/qc/qc_report.json`
- Run full test suite:
  - `.venv/bin/python -m pytest -q`

## Where To Change What
- Domain map/order: `specs/00-domains.md`
- Domain contracts/behavior: `specs/*.spec.md`
- Workflow wiring: `Snakefile` + `workflow/rules/*.smk`
- Contract validators: `workflow/contracts/*`
- End-to-end and domain tests: `tests/*`
