---
name: "ranking"
description: "Join scoring tables to dataset and rank deterministically with configurable weights/filters"
paths:
  current:
    - "workflow/rules/ranking.smk"
    - "workflow/scripts/ranking/rank_candidates.py"
  target:
    - "workflow/rules/ranking.smk"
    - "workflow/scripts/ranking/rank_candidates.py"
exports:
  - "output/scoring/ranked_candidates.tsv"
consumes:
  - "dataset.output/candidates/precursor_dataset.tsv"
  - "scoring outputs (optional by gate)"
verification:
  - "snakemake -n output/scoring/ranked_candidates.tsv"
status: "active"
---

# Ranking Domain (v2)

## Invariants
- Ranking is deterministic:
  - sort keys defined
  - tie-break always candidate_id
- Missing scores are allowed (NaN) and handled explicitly.
- Output includes:
  - candidate_rank (1..N)
  - composite_score (if weights enabled)
  - per-score columns carried through

## Test Strategy
- Fixture: verify row count changes when min thresholds applied.
