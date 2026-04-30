# LabRotation-2026 Pipeline DAG Walkthrough

This document describes how the pipeline currently works in `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026` as a family-guided ORF discovery engine.

It reflects the current spec state, including:
- separate dataset-source genomes and target retrieval genomes
- per-genome genome ingest and ORF harvesting
- per-genome rules, HMM, and ESM retrieval scoring
- ORF-centric ranking and regional clustering
- conservation on retrieved ORFs with weighted codon-usage nulls and family baselines
- dataset-backed holdout evaluation against the target ORF universe

This is not a closed loop that re-ranks the known family against itself. The known family defines the reference bank. The ORFs from the target genomes are the search space.

## Source Order Used

The walkthrough below follows the current specs in dependency order:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/00-domains.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/01-pipeline_core.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/02-contracts.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/03-genome_ingest.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/orf_harvesting.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/dataset.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/embeddings.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/scoring.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/ranking.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/14-codon_usage.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/conservation.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/09-conservation_frameaware.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/13-evaluation_holdout.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/10-qc_validation.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/11-reporting.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs.md`

## The Core Idea

The pipeline has two distinct genome sets and two distinct roles:

1. Dataset-source genomes:
   - used only to build the validated family reference
   - configured via `dataset.source_input_dir`
2. Target genomes:
   - used as the search space for discovery, conservation, and holdout evaluation
   - come from the main `input_dir`

The main discovery spine is therefore:

`pipeline_core -> contracts -> genome_ingest -> orf_harvesting -> dataset -> embeddings -> scoring -> ranking -> conservation -> qc_validation -> reporting`

The benchmark branch is:

`dataset + target orfs -> evaluation_holdout -> qc_validation`

Optional domains such as `genotyping`, `genotyping_baseline`, `genotyping_bench`, and `probe_validation` remain separate and are not part of the default non-genotyping discovery spine described here.

## Output Root

All paths below are relative to the configured `output_dir`.

In the current full evaluation configuration the output root is:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/e2e_dataset_source_full`

Canonical spec paths still refer to `output/...`; the actual root is whatever `output_dir` is set to.

## 0. Pipeline Core

Domain: `pipeline_core`

What it does:
- loads `workflow/config.yaml` plus any overriding config file
- validates and normalizes the merged config
- includes only the enabled domains in `Snakefile`
- writes provenance outputs first

Key outputs:
- `provenance/config.normalized.yaml`
- `provenance/run_manifest.json`

Why it matters:
- this is where DAG gating happens
- every downstream artifact is tied to one explicit config and one manifest
- there are no hidden domain activations beyond the declared config rules

## 1. Contracts

Domain: `contracts`

This is the shared API layer for the pipeline.

What it owns:
- stable IDs such as `candidate_id`, `orf_id`, `peptide_hash`, and region cluster IDs
- coordinate conventions: nucleotide coordinates are `0`-based, half-open, strand explicit
- validators for TSV, FASTA, JSON, SQLite, and embedding artifacts

Why it matters:
- scripts are supposed to compute, not re-validate everything ad hoc
- cross-domain coherency lives here
- the whole pipeline depends on these contracts staying stable

## 2. Target Genome Ingest

Domain: `genome_ingest`

This is the canonical ingest path for the target search-space genomes.

What it does:
- parses GenBank files from `input_dir`
- runs one ingest job per GBK
- merges the per-genome shards deterministically afterward
- emits namespaced contigs and canonical CDS metadata
- logs ingest success and failure explicitly

Key outputs:
- `genomes/contigs.fna`
- `genomes/contigs.tsv`
- `genomes/cds.tsv`
- `genomes/ingest_status.tsv`

Why it matters:
- `contigs.tsv` and `cds.tsv` are the shared coordinate truth
- downstream domains should consume these outputs, not reparse GBK files
- per-genome shard jobs isolate malformed GenBank inputs and avoid one giant ingest process

## 3. Target ORF Harvesting

Domain: `orf_harvesting`

This builds the ORF universe that will be searched.

What it does:
- enumerates start-to-stop ORFs in six reading frames from canonical contigs
- optionally overlays CDS-backed ORFs
- runs one ORF extraction job per genome
- merges the ORF shards deterministically
- builds ORF recurrence and index artifacts
- emits reporting artifacts about interesting ORFs

Key outputs:
- `orfs/orfs.faa`
- `orfs/orfs.tsv`
- `orfs/orf_index.sqlite`
- `orfs/peptide_recurrence.tsv`
- `orfs/orf_summary.tsv`
- `orfs/interesting_orfs.tsv`

Why it matters:
- the search space is the ORF universe, not just annotated CDS
- all downstream retrieval happens against these ORFs

## 4. Dataset-Source Branch

Domain: `dataset`

This branch is logically separate from the target search-space branch when `dataset.source_input_dir` is set.

What it does:
- scans the dataset-source directory recursively for `.gbk`, `.gb`, and `.gbff`
- derives dataset genome IDs from folder names when files are nested
- groups multiple GenBank files under the same dataset genome folder into one dataset genome
- runs an auxiliary ingest branch under `output/dataset_source/genomes/*`
- runs an auxiliary ORF branch under `output/dataset_source/orfs/*`

Key internal outputs:
- `dataset_source/genomes/contigs.fna`
- `dataset_source/genomes/contigs.tsv`
- `dataset_source/genomes/cds.tsv`
- `dataset_source/orfs/orfs.faa`
- `dataset_source/orfs/orfs.tsv`

Why it matters:
- this allows the validated family to be built from one genome set while discovery and evaluation run on another
- it prevents leakage from dataset construction into the target search space by keeping both branches explicit

## 5. Dataset Generation

Domain: `dataset`

This domain builds the validated family reference bank.

What it does:
- reads the validated lab core file
- matches the core peptides against ORF peptides from the dataset-source ORF universe if present, otherwise the canonical ORF universe
- enumerates allowed N-terminal and C-terminal extensions
- emits stable candidate sequences and metadata

Current intended use:
- these candidates are the trusted family members used to:
  - build the HMM profile
  - build the ESM embedding reference bank
  - define the dataset-backed holdout truth set
  - calibrate family-relative conservation baselines

Key public outputs:
- `candidates/precursor_dataset.faa`
- `candidates/precursor_dataset.tsv`

Important semantics:
- candidates are generated from ORF peptide space, not direct nucleotide motif scanning
- candidate windows are the exact peptide interval implied by core plus configured N/C extensions
- the public output is the family bank, not the discovery result

## 6. Candidate Embeddings

Domain: `embeddings`

This domain embeds the validated family peptides.

What it does:
- sorts dataset candidates deterministically
- runs ESM2 on the family peptides
- masks special tokens before pooling
- uses in-project long-sequence chunking logic when needed
- stores only the reference family embeddings, not ORF embeddings

Key outputs:
- `embeddings/candidate_embeddings.pt`
- `embeddings/candidate_ids.txt`
- `embeddings/embeddings_meta.json`

Why it matters:
- the dataset family embeddings are reused repeatedly in retrieval and benchmark steps
- ORF embeddings are intentionally ephemeral and are not written as pipeline artifacts

## 7. ORF Retrieval Scoring

Domain: `scoring`

This is the core discovery step.

The scored entity is the ORF. The reference bank is the validated family.

### 7.1 Rules Scoring

What it does:
- treats each ORF peptide as a precursor candidate
- applies the configured ruleset from `scoring.rules_json`
- evaluates possible cleavage/core hypotheses
- exports the best prediction per ORF

Key output:
- `scoring/rules_orf_scores.tsv`

Important exported fields:
- `rule_score`
- `predicted_core_seq`
- `predicted_leader_seq`
- `predicted_cleavage_position`
- `predicted_orientation`
- `rule_confidence`
- `rule_reasons`

### 7.2 HMM Retrieval

What it does:
- builds a reference HMM from the dataset family when `hmm_profile_mode=build_from_dataset`
- runs one `hmmsearch` job per target genome against ORF peptides
- exports per-ORF HMM hit status and score statistics

Key outputs:
- `scoring/reference_profile.hmm`
- `scoring/hmm_orf_scores.tsv`

Important fields:
- `hmm_hit`
- `hmm_evalue`
- `hmm_bitscore`

### 7.3 ESM Retrieval

What it does:
- runs one ESM scoring job per target genome
- embeds ORF peptides in memory only for that genome job
- compares every ORF against the dataset-family embedding bank
- records both best-hit cosine similarity and grouped Top-N mean similarity

Key output:
- `scoring/esm_orf_scores.tsv`

Important fields:
- `esm_similarity_score`
- `esm_best_match_id`
- `esm_top_n_mean_similarity`

Important semantics:
- grouped Top-N mean follows the original locus-grouped logic from the legacy scripts
- the reference bank is the known family, not the ORFs
- the output is ORF-keyed, not candidate-keyed

## 8. Retrieval Ranking

Domain: `ranking`

This is the domain that turns modality-specific retrieval scores into lab-facing discovery outputs.

What it does:
- joins the enabled ORF score tables
- picks the configured primary retrieval score
- ranks ORFs within each genome
- emits a direct ORF list and a clustered region list

Key outputs:
- `scoring/retrieved_orfs.tsv`
- `scoring/retrieved_orf_regions.tsv`

How to read them:
- `retrieved_orfs.tsv` is the direct ranked ORF shortlist per genome
- `retrieved_orf_regions.tsv` is a second-stage clustering artifact that collapses overlapping ORFs into fewer genomic regions

Clustering rule:
- ORFs cluster only after scoring
- two ORFs are in the same region if they overlap by more than `80%` of the shorter interval
- clustering input can be limited explicitly, for example to the top `50` ranked ORFs per genome

Why it matters:
- this is the actual discovery output for wet-lab follow-up
- it answers: which ORFs in each target genome look most like the validated family?

## 9. Codon Usage

Domain: `codon_usage`

This domain supports weighted null models for conservation.

What it does:
- builds codon-usage probability profiles from target genomes
- by default uses CDS-derived codon usage from canonical `genomes/cds.tsv`
- can also build the matching dataset-family codon-usage artifact when dataset-source genomes are used and family-null calibration is enabled

Key outputs:
- `genomes/codon_usage.json`
- `dataset_source/genomes/codon_usage.json` when the dataset-source branch is active and required

Why it matters:
- weighted synonymous replacement needs explicit codon-usage profiles
- family-null calibration should use the correct genome set instead of silently borrowing the target profile

## 10. Conservation on Retrieved ORFs

Domain: `conservation`

This domain operates on selected retrieved ORFs, not on dataset candidates.

What it does:
- selects ORFs from the retrieval outputs
- in the current full configuration, selection is:
  - `selection_source=ranking`
  - `selection_scope=per_genome`
  - `top_n=10`
- gathers exact peptide-hash recurrences across the target ORF universe
- computes observed recurrence and identity metrics
- builds empirical null distributions by synonymous shuffling
- optionally computes family-relative baselines from the dataset family

Key output:
- `conservation/conservation_metrics.tsv`

Null model in the current full configuration:
- `shuffle_mode=weighted_synonymous_replacement`
- `codon_usage_scope=per_genome`
- `codon_usage_basis=cds`

Additional interpretation layers in the current full configuration:
- `reference_family_baseline_enabled=true`
  - shows how family-like a retrieved ORF is relative to the input family spread
- `reference_family_null_baseline_enabled=true`
  - shows what null-model z-scores are typical for the known family itself under the same configured null

Why it matters:
- this turns retrieval hits into something more interpretable than raw similarity alone
- it separates family-likeness from codon-shuffle conservation evidence

## 11. Frame-Aware Conservation

Domain: `conservation_frameaware`

This is an optional second conservation view.

What it does:
- runs on the same selected retrieved ORFs
- evaluates translated survival and identity in frame-aware fashion
- trims terminal stops and rejects internal stops
- builds a separate null distribution for translated-frame behavior

Key output:
- `conservation/conservation_frameaware_metrics.tsv`

Current full configuration:
- `frameaware_enabled=true`
- `frameaware_null_basis=frame_agnostic_other_frames`
- `frameaware_other_frame_selection=cycle`

Why it matters:
- it provides a translated-frame view of conservation that is separate from the main ORF recurrence/identity view
- it is especially useful where protecting the candidate frame itself would make the null degenerate

## 12. Holdout Benchmarking

Domain: `evaluation_holdout`

This is not part of the main discovery loop. It is the evaluation harness.

What it does:
- builds deterministic holdout cases
- uses the dataset family as the truth source
- instantiates benchmark cases only where those truth peptides exist in the target ORF universe
- removes the held-out accession or anchor from the reference bank per case
- embeds and ranks target ORFs inside the selected search scope
- emits Top-K metrics and per-case hit tables

Key outputs:
- `bench/holdout/holdout_cases.tsv`
- `bench/holdout/esm/holdout_topk.tsv`
- `bench/holdout/esm/holdout_top_hits.tsv`
- `bench/holdout/esm/holdout_summary.json`
- `bench/holdout/bench_compare.json`

Current full configuration:
- `truth_source=dataset`
- `method=esm_cosine_loo`
- `search_scope=oracle_window`
- `window_nt=20000`
- `cluster_hits=true`

Important semantics:
- dataset genomes and target genomes may differ
- truth peptides come from the dataset family
- the actual evaluated loci come from exact peptide matches in target `orfs.tsv`
- this keeps the benchmark anchored in the target retrieval space

Current limitation:
- exclusion is still anchor-level, not strict source-locus-level
- that limitation is documented in the holdout spec

## 13. QC Validation

Domain: `qc_validation`

This is the cross-domain consistency gate.

What it does:
- validates contract shape and join-key coherency across the selected domains
- checks embeddings alignment, retrieval outputs, conservation outputs, codon usage, and holdout outputs
- summarizes problems in one QC artifact

Key output:
- `qc/qc_report.json`

Why it matters:
- this is the last machine-readable guardrail before the human-facing report

## 14. Reporting

Domain: `reporting`

This is the human-facing final bundle.

What it does:
- combines ranked retrieval outputs, conservation outputs, and QC summary
- emits compact tabular and HTML summaries

Key outputs:
- `reporting/report_summary.tsv`
- `reporting/report.html`

Why it matters:
- this is the final artifact layer for inspection after the run
- it is downstream of retrieval and conservation, not an independent analysis branch

## Optional but Not Central in This Discovery Configuration

### Peptide Mapping

Domain: `peptide_mapping`

Purpose:
- map explicit peptide queries back into the ORF universe
- useful for separate mapping tasks or downstream query workflows

Status in the current full discovery config:
- disabled

Reason:
- the main discovery engine no longer depends on peptide-mapping candidates as the driver for conservation or retrieval

### Probe Validation

Domain: `probe_validation`

Purpose:
- stochastic positive-vs-decoy probe benchmark

Status in the current full discovery config:
- disabled

### Genotyping Domains

Domains:
- `genotyping`
- `genotyping_baseline`
- `genotyping_bench`

Purpose:
- read-based truth and comparison workflows

Status here:
- excluded from this walkthrough because the current run is the non-genotyping discovery/evaluation spine

## One Full Run, Conceptually

With the current full evaluation configuration, the pipeline does this:

1. Ingest and harvest ORFs from the target genomes.
2. Ingest and harvest ORFs from the separate dataset-source genomes.
3. Build the validated family candidate set from the dataset-source ORFs plus the lab core definitions.
4. Build the HMM and ESM reference bank from that validated family.
5. Score every ORF in every target genome with:
   - rules
   - HMM
   - ESM
6. Rank ORFs within each target genome and cluster overlapping hits into candidate regions.
7. Measure conservation for the selected top retrieved ORFs using weighted CDS-based nulls.
8. Measure frame-aware conservation for the same selected ORFs.
9. Evaluate retrieval quality with a dataset-backed holdout benchmark on the target ORF universe.
10. Validate the whole run and emit the final report bundle.

## Practical Reading Guide

If the goal is discovery efficacy, the main files to inspect are:
- `candidates/precursor_dataset.tsv`
- `scoring/rules_orf_scores.tsv`
- `scoring/hmm_orf_scores.tsv`
- `scoring/esm_orf_scores.tsv`
- `scoring/retrieved_orfs.tsv`
- `scoring/retrieved_orf_regions.tsv`
- `conservation/conservation_metrics.tsv`
- `conservation/conservation_frameaware_metrics.tsv`
- `bench/holdout/esm/holdout_top_hits.tsv`
- `bench/holdout/bench_compare.json`
- `qc/qc_report.json`
- `reporting/report.html`

If the goal is diagnosing upstream search-space or family-definition issues, inspect:
- `genomes/ingest_status.tsv`
- `orfs/orf_summary.tsv`
- `orfs/interesting_orfs.tsv`
- `dataset_source/genomes/ingest_status.tsv` when a separate dataset source is active

## Current Non-Negotiable Semantics

- The validated family is upstream truth, not the ranked output.
- The ORF universe is the discovery search space.
- Retrieval is per genome.
- ORF embeddings are ephemeral and are not written as pipeline artifacts.
- Clustering happens after scoring, not before.
- Conservation is downstream of retrieval and now operates on ORF-selected hits rather than old candidate-keyed assumptions.
- Holdout benchmarking is separate from discovery scoring and is only there to measure retrieval quality.
