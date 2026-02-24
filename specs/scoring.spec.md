---
name: "scoring"
description: "Multi-modal scoring (HMM, rules, ESM similarity) emitting candidate_id-keyed TSVs"
paths:
  current:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/score_hmm.py"
    - "workflow/scripts/score_rules.py"
    - "workflow/scripts/score_esm.py"
  target:
    - "workflow/rules/scoring.smk"
    - "workflow/scripts/score_hmm.py"
    - "workflow/scripts/score_rules.py"
    - "workflow/scripts/score_esm.py"
exports:
  - "output/scoring/hmm_scores.tsv"
  - "output/scoring/rules_scores.tsv"
  - "output/scoring/esm_scores.tsv"
consumes:
  - "dataset TSV/FASTA"
  - "embeddings outputs (if enabled)"
  - "input/classifier.hmm"
  - "input/holdout.pt + holdout_ids.txt"
  - "optional rules profile: scoring.rules_profile_path (JSON/YAML)"
verification:
  - "snakemake -n output/scoring/rules_scores.tsv"
status: "active"
---

# Scoring Domain (v2)

## Invariants
- Every emitted TSV includes:
  - candidate_id (primary key)
  - score columns with stable names
- ESM scoring emits:
  - `esm_similarity_score` (best single cosine hit)
  - `esm_best_match_id`
  - `esm_top_n_mean_similarity` (grouped by `locus=` when present in reference IDs)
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
