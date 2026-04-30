---
name: "evaluation_holdout"
description: "Optional deterministic per-genome holdout benchmark domain for ESM, HMM, and BLAST-style retrieval"
author: "Magnus Ohle"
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
    - "workflow/scripts/evaluation/run_holdout_hmm.py"
    - "workflow/scripts/evaluation/run_holdout_blast.py"
    - "workflow/scripts/evaluation/compare_holdout.py"
exports:
  - "output/bench/holdout/holdout_cases.tsv"
  - "output/bench/holdout/esm/holdout_topk.tsv"
  - "output/bench/holdout/esm/holdout_top_hits.tsv"
  - "output/bench/holdout/esm/holdout_summary.json"
  - "output/bench/holdout/hmm/holdout_topk.tsv (planned)"
  - "output/bench/holdout/hmm/holdout_top_hits.tsv (planned)"
  - "output/bench/holdout/hmm/holdout_summary.json (planned)"
  - "output/bench/holdout/blast/holdout_topk.tsv (planned)"
  - "output/bench/holdout/blast/holdout_top_hits.tsv (planned)"
  - "output/bench/holdout/blast/holdout_summary.json (planned)"
  - "output/bench/holdout/bench_compare.json"
consumes:
  - "input/validated_precursors.faa"
  - "dataset.output/candidates/precursor_dataset.tsv"
  - "genome_ingest.output/genomes/contigs.tsv"
  - "genome_ingest.output/genomes/cds.tsv"
  - "orf_harvesting.output/orfs/orf_index.sqlite"
  - "orf_harvesting.output/orfs/shards/*.tsv"
  - "pipeline_core.output/provenance/run_manifest.json"
verification:
  - "snakemake -n output/bench/holdout/bench_compare.json"
status: "active"
---

# Evaluation Holdout Domain

## Scope
- Provide a deterministic, config-gated model-quality benchmark domain.
- Build holdout cases at the genome level, not at the single-locus level.
- For each held-out genome:
  - identify every truth peptide found in that genome
  - remove every such truth peptide from the reference bank
  - run retrieval over all ORFs in that genome
  - record where each held-out truth peptide lands in the final ranking
  - emit the highest-ranked non-truth and truth hits for inspection
- Benchmark multiple retrieval methods against the same held-out case table:
  - current: ESM cosine retrieval
  - planned: HMM retrieval
  - planned: BLAST retrieval
- Aggregate method summaries into a stable comparison artifact.

## Activation
- Enabled only when `evaluation_holdout.enabled=true`.
- Must be optional and excluded from default core analysis targets unless explicitly enabled.

## Invariants
- Deterministic case generation:
  - case rows are sorted deterministically
  - one logical case exists per held-out `genome_id`
  - `case_id` is a stable hash over `genome_id`
- Truth-bank and retrieval behavior are explicit:
  - `evaluation_holdout.truth_source=dataset` is the default:
    - truth peptides come from `precursor_dataset.tsv`
    - truth peptides are mapped into target genomes by exact peptide matches in the ORF SQLite index
  - `evaluation_holdout.truth_source=validated_faa` maps truth peptides into target genomes via CDS `protein_id`
  - each genome holdout excludes all truth peptides found in that genome from the reference bank before scoring
  - for `truth_source=dataset`, exclusion is group-aware:
    - dataset truth rows are held out by `source_locus_id` when present
    - fallback is `candidate_id` when `source_locus_id` is empty
    - this prevents sibling variants from the same locus from remaining in the reference bank as near-direct matches
  - for `truth_source=validated_faa`, exclusion remains truth-record driven because no stronger shared-locus key exists in the FASTA contract today
- Search scope is genome-wide for this benchmark shape:
  - retrieval candidates are all ORFs in the held-out genome
  - `evaluation_holdout.search_scope` must therefore be `genome_wide`
- Method outputs are deterministic:
  - `holdout_topk.tsv` is sorted by `(case_id, method, truth_ref_id)`
  - `holdout_top_hits.tsv` is sorted by `(case_id, method, hit_rank, candidate_orf_id)`
  - `top1/top5/top10/top50` are integer `0/1` indicators per held-out truth peptide
- Optional hit clustering is deterministic and config-driven:
  - `evaluation_holdout.cluster_hits=true` clusters candidate hits by shared stop-codon geometry, not by peptide identity
  - two hits belong to the same cluster when they share:
    - the same `strand`
    - the same `frame`
    - the same numerical stop coordinate
  - stop coordinate means:
    - `nt_end_orf` on `+`
    - `nt_start_orf` on `-`
  - representative per cluster is selected by stable rule: highest score, tie-break by `orf_id` lexical order
  - scoring must happen on all ORFs before clustering
  - clustering is an interpretation/ranking layer, not a retrieval-pruning step
  - when clusters are used for evaluation:
    - a collapsed locus counts as a truth hit if any member ORF in the cluster matches the held-out truth peptide
    - this avoids false misses where the true ORF is present inside a cluster but is not the chosen representative sequence
- Retrieval scoring is explicit and deterministic:
  - current ESM method:
    - embeds the validation bank once with the configured ESM2 model
    - for each held-out genome, the held-out truth group set is removed from the validation bank before similarity is computed
    - ORFs in the held-out genome are loaded from that genome's ORF shard, embedded, and ranked by cosine `best_similarity`
    - `candidate_top_n_mean_similarity` is computed from the same grouped Top-N logic used by ESM scoring
  - planned HMM method:
    - builds a holdout-specific profile from the non-held-out reference family using the same deterministic HMM build logic as the discovery scorer
    - scores all ORFs in the held-out genome with the existing HMM retrieval logic
    - ranks by HMM retrieval signal (`hmm_hit`, `hmm_bitscore`, deterministic tie-breaks)
    - emits method-specific top-k and top-hit artifacts in `bench/holdout/hmm/`
  - planned BLAST method:
    - builds a holdout-specific peptide reference FASTA from the non-held-out truth bank
    - scores all ORFs in the held-out genome by peptide-sequence local alignment against that bank
    - ranks by explicit BLAST-derived retrieval metrics (bitscore primary, then evalue, then stable tie-breaks)
    - exists as the simple alignment baseline answering whether HMM/PLM retrieval is doing more than expensive sequence alignment
    - emits method-specific top-k and top-hit artifacts in `bench/holdout/blast/`
- Contracts first:
  - cases/topk/summary artifacts are validated before write
- Empty-case guard:
  - holdout case generation must produce at least one case row; empty outputs are treated as configuration/input mismatch errors
- Case generation consumes ingest contracts and does not reparse GBK directly.
- Reproducibility:
- summary includes `run_id` + `config_hash`
- `run_manifest.json` is contract-validated before summary emission
- summary includes key method config knobs (`model`, `reference_top_n`, and `layer` where applicable)

## Legacy Behavior Alignment
- Aligned:
  - leave-out retrieval benchmark against held-out truth peptides
  - cosine similarity against a reference bank with held-out truth removed
  - highest-ranked ORFs in the evaluated genome are surfaced explicitly
  - grouped Top-N mean similarity is reused from the ESM retrieval scorer
- Intentionally different in this revision:
  - holdout is genome-scoped instead of locus-scoped
  - all truth peptides found in the held-out genome are excluded together
  - evaluation is genome-wide over the currently ingested ORF search space rather than oracle-window based

## Config Surface
- `evaluation_holdout.methods` is the target method surface:
  - current supported value set effectively contains only `esm_cosine_loo`
  - target supported methods:
    - `esm_cosine_loo`
    - `hmm_loo`
    - `blastp_loo`
  - implementation may continue to expose a single-method shortcut during migration, but the intended domain shape is multi-method
- `evaluation_holdout.top_k_candidates` controls how many highest-ranked ORFs are emitted per held-out genome in `holdout_top_hits.tsv`.
- `evaluation_holdout.reference_top_n` controls the grouped Top-N mean similarity emitted for each hit.
- `evaluation_holdout.search_scope` must be `genome_wide`.
- `evaluation_holdout.model`, `layer`, `device`, `max_residues`, and `chunk_overhang` configure the ESM2 embedding pass used by the benchmark.
- Planned HMM-specific knobs:
  - `evaluation_holdout.hmm_profile_mode`
  - `evaluation_holdout.hmmbuild_bin`
  - `evaluation_holdout.hmmsearch_bin`
  - `evaluation_holdout.mafft_bin`
  - `evaluation_holdout.hmm_evalue_cutoff`
- Planned BLAST-specific knobs:
  - `evaluation_holdout.blastp_bin`
  - `evaluation_holdout.blast_db_mode` (temporary FASTA/db per fold)
  - `evaluation_holdout.blast_evalue_cutoff`
  - `evaluation_holdout.blast_max_target_seqs`
- `evaluation_holdout.limit_gbks` limits the number of held-out genomes after deterministic sorting.
- `evaluation_holdout.limit_loci` limits the number of held-out truth peptides retained per held-out genome after deterministic sorting.

## Output Contracts

### holdout_cases.tsv
Required columns:
- case_id
- genome_id
- peptidase_accession
- truth_ref_id
- truth_peptide_seq
- truth_peptide_hash
- recommended/target current-state extension:
  - `truth_group_id`

Semantics:
- multiple rows with the same `case_id` belong to the same held-out genome
- each row is one held-out truth peptide evaluated against the genome-level ranking
- `truth_group_id` is the canonical holdout-exclusion key when available:
  - for dataset truth this should be `source_locus_id` when present, else `candidate_id`
  - for validated FASTA truth this is currently the truth record identity unless a stronger shared-locus contract is introduced later

### holdout_topk.tsv
Required columns:
- case_id
- method
- genome_id
- peptidase_accession
- truth_ref_id
- truth_peptide_seq
- rank
- top1, top5, top10, top50
- candidate_count
- candidate_count_orf_raw
- holdout_match_count

Semantics:
- `candidate_count` is the final ranked candidate count after optional clustering
- `candidate_count_orf_raw` is the pre-clustering ORF count actually scored for the held-out genome
- both counts are required because clustering can otherwise hide how large the evaluated search space really was

### holdout_top_hits.tsv
Required columns:
- case_id
- method
- genome_id
- hit_rank
- candidate_orf_id
- candidate_peptide_seq
- candidate_score
- candidate_top_n_mean_similarity
- is_holdout

Semantics:
- `is_holdout=1` means the emitted ranked item corresponds to or contains a held-out truth peptide
- when clustering is enabled, `is_holdout` must propagate from any ORF in the cluster, not only the representative ORF sequence

### holdout_summary.json
Required keys:
- method
- run_id
- config_hash
- cases_evaluated
- heldout_truths_evaluated
- ranking_topk (`top1/top5/top10/top50`)
- cluster_hits (bool)
- search_scope
- reference_top_n
- model
- layer (ESM methods only)
- candidate_count:
  - mean
  - min
  - max

Target compare-domain extension:
- each method summary should remain independently valid under the same contract
- `compare_holdout.py` must consume a list of method summaries and emit:
  - all method payloads
  - method count
  - best method by configured primary comparison metric
  - explicit method-to-method metric table for `top1/top5/top10/top50`
  - enough metadata to compare ESM vs HMM vs BLAST on the same held-out case table

## Test Strategy
- Unit tests for case generator determinism and stable case grouping by genome.
- Unit tests for dataset-truth holdout-group exclusion by `source_locus_id`.
- Unit tests for clustered vs non-clustered ranking behavior under fixed stop-codon-driven inputs.
- Unit tests ensuring cluster truth membership propagates from any member ORF to the collapsed locus.
- Unit tests for cosine retrieval ordering under a fixed embedding stub.
- Planned tests:
  - HMM holdout ranking under deterministic fold-specific profile builds
  - BLAST holdout ranking under deterministic temporary database generation
  - compare-holdout aggregation across multiple method summaries
- Contract tests for cases/topk/summary validators.
- Gating test (`snakemake -n`) proving DAG resolves when enabled/disabled.
