---
name: "domains"
description: "Authoritative domain list for the LabRotation-2026 Pipeline (v2)"
status: "active"
---

# Domains

LabRotation-2026 is structured into decoupled Snakemake modules governed by `config.yaml` activation gates.
v2 introduces **contracts**, **DNA/ORF mapping**, **QC**, and **provenance** as first-class domains to make the
pipeline e2e verifiable and reproducible.

## Domain List (Ordered By Execution / Dependency)

0. `pipeline_core` (`workflow/Snakefile`, `workflow/rules/pipeline_core.smk`):
   - Loads/validates config, includes gated domains, writes run manifest + provenance.
1. `contracts` (`workflow/contracts/*`):
   - Typed schemas + validators for TSV/FASTA/SQLite contracts; shared IDs/coordinate conventions.
2. `genotyping` (`workflow/rules/genotyping.smk`, optional):
   - Authoritative read-based QC -> mapping -> post-map QC -> BAM evidence -> variant decision layer.
   - Integrates `fastp`, `bwa|bowtie2`, `samtools`, and `bcftools` via deterministic wrappers.
   - Exposes explicit evidence and decision seams (`pileup_by_pos.tsv.gz`, `variants.tsv`, `outliers.tsv`).
   - Optional consensus map/contig/GBK/proteome exports for downstream use.
3. `genotyping_baseline` (`workflow/rules/genotyping_baseline.smk`, optional):
   - Usual-toolchain baseline branch: `bcftools mpileup/call/norm` + `setGT` + `bcftools consensus`.
   - Optional baseline outputs via Prodigal and snpEff for effects/proteome comparison.
   - Produces baseline `variants.tsv` in comparable contract shape to authoritative genotyping.
4. `genotyping_bench` (`workflow/rules/genotyping_bench.smk`, optional):
   - Domain-isolated comparison harness for authoritative vs baseline outputs.
   - Emits concordance metrics and actionable diffs (`variant_diff.tsv`, `variant_metrics.tsv`, bench report).
5. `genome_ingest` (`workflow/rules/genome_ingest.smk`):
   - Canonicalizes inputs (GBK/FASTA) into stable contig FASTA + metadata for downstream coordinate extraction.
   - Runs one ingest job per GBK and a deterministic merge step to reduce memory pressure and isolate malformed files.
   - Emits `output/genomes/ingest_status.tsv` with per-GBK ingest status/error details.
   - Emits canonical CDS feature metadata (`output/genomes/cds.tsv`) as shared CDS truth for downstream domains.
   - When genotyping consensus mode is enabled, projects `output/genotyping/consensus/contigs.*` into canonical genome ingest outputs.
6. `orf_harvesting` (`workflow/rules/orf_harvesting.smk`):
   - Enumerates ORFs beyond CDS (6 frames) + optional CDS extraction from ingest `cds.tsv`, indexes in SQLite, emits recurrence tables.
7. `peptide_mapping` (`workflow/rules/peptide_mapping.smk`):
   - Given AA sequences (queries or candidate peptides), finds all encoding ORFs + DNA windows in the start-to-stop ORF universe.
8. `dataset` (`workflow/rules/dataset.smk`):
   - Anchors around lab motifs, emits precursor candidates with stable IDs + coordinate pointers into genomes/ORFs.
   - Supports configurable N/C-term extension gating (`0` or configured min/max AA range per side).
9. `embeddings` (`workflow/rules/embeddings.smk`):
   - Computes ESM embeddings with deterministic ordering + metadata.
   - Includes native long-sequence chunking/masking utility (`workflow/scripts/embeddings/esm_long_embedder.py`).
10. `scoring` (`workflow/rules/scoring.smk`):
   - Multi-modal scoring (HMM / rules / ESM similarity) emitting contract TSVs keyed by candidate_id.
   - ESM supports optional ORF-universe retrieval mode with Top-K hit export (`output/scoring/esm_retrieval_top_hits.tsv`).
   - Supports optional deterministic HMM profile construction from dataset candidates or external FASTA before HMM scoring.
   - ESM scoring includes grouped Top-N mean by `locus=` reference metadata.
   - Rules scoring supports profile-driven constraints (`scoring.rules_profile` / `scoring.rules_profile_path`).
11. `ranking` (`workflow/rules/ranking.smk`):
   - Joins scoring tables, applies configurable weights/filters, emits ranked candidates with stable tie-breaks.
12. `codon_usage` (`workflow/rules/codon_usage.smk`, optional):
   - Builds organism-derived codon-usage probability profiles from configured basis (`cds` via ingest `cds.tsv` or `six_frame_highconf` via ORFs).
   - Exports deterministic `codon_usage.json` consumed by weighted conservation nulls.
13. `conservation` (`workflow/rules/conservation.smk`):
   - Empirical null distributions (codon shuffles) + cross-genome mapping from peptide_mapping outputs.
   - Candidate selection source is config-driven (`conservation.candidate_source`): ranking output or ESM score Top-N.
   - Default null shuffle mode preserves per-AA codon multisets (`within_aa_permutation`), with explicit fallback mode (`synonymous_replacement`).
   - Optional weighted null (`weighted_synonymous_replacement`) consumes codon usage profiles with explicit scope (`per_genome` or `global`).
14. `conservation_frameaware` (`workflow/scripts/conservation/check_conservation_frameaware.py`, optional):
   - Optional frame-aware translated survival/identity metrics in a separate output contract.
   - Uses explicit 0-based frame offsets, fixed terminal-stop trimming (internal stops rejected), and configurable null basis (`conservation.frameaware_null_basis`).
15. `probe_validation` (`workflow/rules/probe_validation.smk`, optional):
   - Optional stochastic probe benchmark (positives vs sampled ORF decoys) with pluggable embedding backend.
16. `evaluation_holdout` (`workflow/rules/evaluation_holdout.smk`, optional):
   - Optional leave-one-accession-out holdout benchmarking domain producing deterministic case tables and method-comparable Top-K artifacts.
   - Supports deterministic optional hit clustering via `evaluation_holdout.cluster_hits`.
   - Must remain config-gated and excluded from default core analysis targets unless explicitly enabled.
17. `qc_validation` (`workflow/rules/qc_validation.smk`):
   - Cross-domain assertions: IDs unique, join keys consistent, dims match, determinism checks, manifest completeness.
18. `reporting` (`workflow/rules/reporting.smk`):
   - Human-facing report bundle (HTML/TSV summaries) derived from ranked + conservation outputs.

## Cross-Domain Rules (v2)

### R1: Config-gated modules
- A domain is included only if `config.<domain>.enabled` is true (or implicitly required by downstream enabled domains).
- Disabling a domain must not break DAG resolution; instead:
  - its downstream consumers must either also be gated off, or
  - accept missing inputs explicitly (e.g. ranking can run with 0 score TSVs).

### R2: Contracts as API
- Every domain output is defined by a contract:
  - TSV schema (columns + types)
  - FASTA header schema
  - SQLite tables (if applicable)
- Scripts must validate inputs/outputs using `contracts` helpers.

### R3: Stable IDs
- `candidate_id` is a stable primary key across dataset → embeddings → scoring → ranking → conservation.
- `orf_id` and `peptide_hash` are stable across orf_harvesting + peptide_mapping.

### R4: Coordinate conventions (non-negotiable)
- Nucleotide coordinates are **0-based, half-open**: `[nt_start, nt_end)`, in **forward contig coordinates**.
- Strand is recorded separately (`+` or `-`).
- Frame is 0/1/2 within the strand translation.

### R5: Determinism & reproducibility
- All scripts must:
  - sort outputs deterministically (tie-break by candidate_id / orf_id)
  - seed RNG from `config.seed` + derived per-candidate/per-iteration seeds
  - write a run manifest that includes:
    - config hash
    - input checksums
    - tool versions
    - rule benchmarks (optional but recommended)

### R6: E2E verification
- Repo must include:
  - `tests/fixtures/` minimal GBKs (or FASTA+GFF) with known truth
  - `tests/config.smoke.yaml`
  - a smoke DAG target that runs end-to-end and validates QC outputs

### R7: Environment reproducibility
- Rules must declare `conda:` environments for reproducible execution under `snakemake --use-conda`.
- Shared environment contracts:
  - `workflow/envs/core.yaml` for non-embedding Python domains
  - `workflow/envs/embeddings.yaml` for torch/transformers-dependent domains
  - `workflow/envs/genotyping.yaml` for read-mapping/variant-calling toolchain domains
  - `workflow/envs/genotyping_baseline.yaml` for baseline-branch genotyping toolchain
  - `workflow/envs/genotyping_bench.yaml` for deterministic comparison/benchmark tooling
