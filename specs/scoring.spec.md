---
name: "scoring"
description: "Multi-modal scoring (HMM, rules, ESM similarity) emitting candidate_id-keyed TSVs"
paths:
  current:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/scoring/build_hmm.py"
    - "workflow/scripts/scoring/score_hmm.py"
    - "workflow/scripts/scoring/score_rules.py"
    - "workflow/scripts/scoring/score_esm.py"
  target:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/scoring/build_hmm.py"
    - "workflow/scripts/scoring/score_hmm.py"
    - "workflow/scripts/scoring/score_rules.py"
    - "workflow/scripts/scoring/score_esm.py"
exports:
  - "output/scoring/candidate_profile.hmm (optional; when scoring.hmm_profile_mode != provided)"
  - "output/scoring/hmm_scores.tsv"
  - "output/scoring/rules_scores.tsv"
  - "output/scoring/esm_scores.tsv"
  - "output/scoring/esm_retrieval_top_hits.tsv"
consumes:
  - "dataset TSV/FASTA"
  - "embeddings outputs (if enabled)"
  - "orf_harvesting.output/orfs/orfs.tsv (when scoring.esm_similarity_mode=orf_retrieval)"
  - "input/classifier.hmm (provided mode)"
  - "config.scoring.hmm_build_faa (build_from_fasta mode)"
  - "input/holdout.pt + holdout_ids.txt (only when scoring.esm_reference_mode=external)"
  - "optional rules profile: scoring.rules_profile_path (JSON/YAML)"
verification:
  - "snakemake -n output/scoring/rules_scores.tsv"
status: "active"
---

# Scoring Domain (v2)

## Invariants
- HMM profile source is explicit and config-gated:
  - `scoring.hmm_profile_mode=provided`: consume `scoring.hmm_profile`
  - `scoring.hmm_profile_mode=build_from_dataset`: build profile from `output/candidates/precursor_dataset.tsv`
  - `scoring.hmm_profile_mode=build_from_fasta`: build profile from `scoring.hmm_build_faa`
- HMM profile builds are deterministic:
  - candidate ordering is stable (`candidate_id` sort for dataset mode)
  - MAFFT/HMMER calls are run in single-thread deterministic mode.
- HMM scoring uses real `hmmsearch` against candidate peptide FASTA:
  - per-candidate best full-sequence hit (`--tblout`) is selected deterministically (bitscore desc, evalue asc tie-break)
  - `hmm_hit` is thresholded by `scoring.hmm_evalue_cutoff`
  - `hmm_evalue` and `hmm_bitscore` carry the best hit statistics when present
- Every emitted TSV includes:
  - candidate_id (primary key)
  - score columns with stable names
- ESM scoring emits:
  - `esm_similarity_score` (best single cosine hit)
  - `esm_best_match_id`
  - `esm_top_n_mean_similarity` (grouped by `locus=` when present in reference IDs)
  - score matrix batching is explicit via `scoring.esm_score_batch_size` (no hidden script fallback)
  - `scoring.esm_similarity_mode=candidate_reference`:
    - `scoring.esm_reference_mode=dataset_reference`: reference bank is in-DAG from dataset/embeddings, self-match excluded
    - `scoring.esm_reference_mode=external`: hard-fail when reference artifacts are missing; zero-score fallback is forbidden
  - `scoring.esm_similarity_mode=orf_retrieval`:
    - reference bank is ORF universe from `output/orfs/orfs.tsv`
    - retrieval scope is explicit via `scoring.esm_retrieval_scope in {same_genome, all_orfs}`
    - per-candidate Top-K retrieval rows are emitted in `esm_retrieval_top_hits.tsv`
    - `esm_scores.tsv` is derived from retrieval hits (`best` and `top_n` mean)
- Scripts must never reorder candidates nondeterministically:
  - output sorted by candidate_id
- Gating:
  - scoring submodules can be independently disabled
  - if disabled, file is not required by ranking (ranking must tolerate missing inputs)
- Rules scoring remains deterministic and now supports profile-driven constraints via:
  - `scoring.rules_profile` (inline dict)
  - `scoring.rules_profile_path` (JSON/YAML file)
  - output contract unchanged: `candidate_id`, `rule_score`, `rule_failed_constraints`, `rule_pass`

## Porting Notes vs Root Rule Engine
- Root code (`scoring-and-benching/prediction.py`) uses a richer cleavage-site rule engine with orientation-aware scoring.
- Current pipeline `score_rules.py` is intentionally lightweight/portable and profile-driven; it does not yet replicate full predictor orientation logic.
- Keep this difference explicit in downstream interpretation; ranking currently consumes `rule_score` as a scalar filter/signal.

## Test Strategy
- Fixture run produces at least one row per candidate when scoring enabled.
- ESM tests assert grouped Top-N locus scoring behavior.
- Rules tests assert profile constraints and pass/fail semantics.
- HMM build tests assert both dataset and external FASTA modes produce deterministic profile artifacts and are consumed by `score_hmm`.
