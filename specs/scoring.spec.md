---
name: "scoring"
description: "Reference-family retrieval scoring over genome ORFs using HMM, ESM, BLASTP, and rules"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/scoring/common.py"
    - "workflow/scripts/scoring/list_scoring_genomes.py"
    - "workflow/scripts/scoring/merge_score_shards.py"
    - "workflow/scripts/scoring/build_hmm.py"
    - "workflow/scripts/scoring/score_rules.py"
    - "workflow/scripts/scoring/score_hmm.py"
    - "workflow/scripts/scoring/score_esm.py"
    - "workflow/scripts/scoring/score_blast.py"
  target:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/scoring/common.py"
    - "workflow/scripts/scoring/list_scoring_genomes.py"
    - "workflow/scripts/scoring/merge_score_shards.py"
    - "workflow/scripts/scoring/build_hmm.py"
    - "workflow/scripts/scoring/score_rules.py"
    - "workflow/scripts/scoring/score_hmm.py"
    - "workflow/scripts/scoring/score_esm.py"
    - "workflow/scripts/scoring/score_blast.py"
exports:
  - "output/scoring/reference_profile.hmm (optional; when scoring.hmm_profile_mode != provided)"
  - "output/scoring/rules_orf_scores.tsv"
  - "output/scoring/hmm_orf_scores.tsv"
  - "output/scoring/esm_orf_scores.tsv"
  - "output/scoring/blast_orf_scores.tsv"
consumes:
  - "dataset TSV/FASTA"
  - "embeddings outputs (if enabled)"
  - "orf_harvesting.output/orfs/orfs.tsv"
  - "orf_harvesting.output/orfs/shards/{genome_id}.tsv (rules retrieval)"
  - "input/classifier.hmm (provided mode)"
  - "config.scoring.hmm_build_faa (build_from_fasta mode)"
  - "config.scoring.rules_json (rules mode)"
verification:
  - "snakemake -n output/scoring/esm_orf_scores.tsv"
status: "active"
---

# Scoring Domain (v2)

## Scope
- Build a validated reference family from known peptides:
  - dataset candidates and/or validated FASTA
- Score every ORF in each genome against that reference family.
- Emit modality-specific retrieval scores over the ORF search space.
- Do not rank known candidates here; the scored entity in this domain is the ORF.

## Invariants
- HMM profile source is explicit and config-gated:
  - `scoring.hmm_profile_mode=provided`: consume `scoring.hmm_profile`
  - `scoring.hmm_profile_mode=build_from_dataset`: build profile from `output/candidates/precursor_dataset.tsv`
  - `scoring.hmm_profile_mode=build_from_fasta`: build profile from `scoring.hmm_build_faa`
- HMM profile builds are deterministic:
  - candidate ordering is stable (`candidate_id` sort for dataset mode)
  - MAFFT/HMMER calls are run in single-thread deterministic mode.
- Retrieval scoring is genome-scoped:
  - one scoring job is emitted per `genome_id` for rules retrieval
  - one scoring job is emitted per `genome_id` for HMM retrieval
  - one scoring job is emitted per `genome_id` for ESM retrieval
  - canonical merged TSVs are concatenated deterministically after per-genome jobs complete
- Rule-based precursor/core prediction is optional and config-driven:
  - `scoring.rules_enabled=true` activates ORF-side rule scoring
  - rule configuration is loaded from `scoring.rules_json`
  - rule scoring consumes per-genome ORF shard TSVs directly and must not rescan the merged global ORF table per genome
  - each ORF is treated as a precursor candidate and scored by the best predicted cleavage/core hypothesis
  - rule scoring emits:
    - `rule_score`
    - `predicted_core_seq`
    - `predicted_leader_seq`
    - `predicted_core_len`
    - `predicted_leader_len`
    - `predicted_cleavage_position`
    - `predicted_orientation`
    - `rule_confidence`
    - `rule_reasons`
  - the number of retained hypotheses is explicit via `scoring.rules_top_n_predictions`
  - default downstream retrieval uses the best prediction only; additional hypotheses are optional debug/report payload
- HMM retrieval uses real `hmmsearch` against ORF peptide FASTA for each genome:
  - each HMM retrieval job consumes the per-genome ORF shard for that genome, not the merged global ORF table
  - every ORF in the genome is scored against the reference-family HMM
  - per-ORF best full-sequence hit (`--tblout`) is selected deterministically (bitscore desc, evalue asc tie-break)
  - `hmm_hit` is thresholded by `scoring.hmm_evalue_cutoff`
  - `hmm_evalue` and `hmm_bitscore` carry the best hit statistics when present
- BLAST retrieval uses local `blastp` against ORF peptide FASTA for each genome:
  - each BLAST retrieval job consumes the per-genome ORF shard for that genome, not the merged global ORF table
  - reference peptides come from the same family source used elsewhere:
    - `scoring.reference_source=dataset`: query FASTA is built from `output/candidates/precursor_dataset.tsv`
    - `scoring.reference_source=validated_faa`: query FASTA is built from the validated FASTA
  - BLAST runs reference peptides as queries and genome ORFs as subjects
  - per-ORF best per-reference-family scores are collapsed deterministically:
    - first keep the best hit per `(orf_id, locus_group)` by bitscore desc, evalue asc
    - then compute:
      - `blast_bitscore` = best single bitscore across all references
      - `blast_best_match_id` = reference ID for that best hit
      - `blast_top_n_mean_similarity` = mean of the top `scoring.blast_top_n` per-locus best bitscores
  - grouped Top-N collapse follows the same family/locus logic as ESM retrieval:
    - dataset mode groups by `source_locus_id` when present, else `candidate_id`
    - validated FASTA mode groups by parsed accession token
  - BLAST scoring is deterministic:
    - `blastp` is single-threaded
    - ties are resolved by `orf_id` and reference ID
- ESM retrieval uses the validated/dataset family as the reference bank and ORFs as queries:
  - each ESM retrieval job consumes the per-genome ORF shard for that genome, not the merged global ORF table
  - each ORF receives:
    - `esm_similarity_score` (best single cosine hit against the reference bank)
    - `esm_best_match_id`
    - `esm_top_n_mean_similarity`
  - `esm_top_n_mean_similarity` must match the original grouped Top-N mean logic from `scoring-and-benching/embedding_scoring.py`:
    - requires `locus=`-groupable reference IDs
    - collapses multiple variants from the same locus by per-query max before averaging top-N groups
  - score matrix batching is explicit via `scoring.esm_score_batch_size` (no hidden script fallback)
  - ORF embeddings are ephemeral:
    - candidate/reference embeddings may be stored and reused upstream
    - genome ORF embeddings must not be written as pipeline artifacts
    - per-genome retrieval jobs may batch/embed ORFs in memory only for the lifetime of that job
- Every emitted TSV is ORF-keyed and deterministic:
  - primary key is `orf_id`
  - merged outputs are sorted by `(genome_id, contig_id, nt_start_orf, orf_id)`
- Scoring does not perform region clustering:
  - clustering of overlapping hits is a downstream ranking concern
- Gating:
  - scoring submodules can be independently disabled
  - if disabled, the corresponding modality columns are absent from downstream retrieval ranking

## Config Surface
- `scoring.reference_source`:
  - `dataset` (default): build the reference family from `precursor_dataset.tsv` / embeddings
  - `validated_faa`: build the reference family from an explicit FASTA
- `scoring.hmm_profile_mode` controls how the HMM reference is built or provided.
- `scoring.rules_json` points to the rule configuration JSON.
- `scoring.rules_top_n_predictions` controls how many cleavage/core hypotheses are retained internally per ORF before exporting the best rule call.
- `scoring.rules_allow_inverted` controls whether `core_leader` orientation is considered alongside `leader_core`.
- `scoring.rules_min_leader_aa` is the minimum leader length scanned during rule prediction.
- `scoring.esm_score_mode` selects the primary ESM retrieval metric recorded for downstream ranking:
  - `best_similarity`
  - `top_n_mean`
- `scoring.esm_top_n` controls grouped Top-N mean computation.
- `scoring.esm_score_batch_size` controls batched cosine computation against the reference bank.
- `scoring.blast_enabled` activates BLASTP retrieval scoring.
- `scoring.blastp_bin` selects the `blastp` executable.
- `scoring.blast_top_n` controls grouped Top-N mean bitscore computation.
- `scoring.blast_max_target_seqs` controls `blastp -max_target_seqs`.

## Test Strategy
- Fixture run produces at least one scored ORF row per genome when scoring enabled.
- Rule tests assert that a configured ruleset produces deterministic best-core predictions and per-ORF scores.
- ESM tests assert grouped Top-N locus scoring behavior against ORF queries.
- HMM tests assert ORF-universe scoring against a reference-family profile.
- BLAST tests assert grouped Top-N locus bitscore aggregation against ORF queries.
- Merge tests assert per-genome score shards concatenate into deterministically sorted canonical TSVs.
