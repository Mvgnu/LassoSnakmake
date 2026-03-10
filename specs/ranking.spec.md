---
name: "ranking"
description: "Join ORF retrieval scoring tables and emit ranked ORF hits plus clustered regions"
paths:
  current:
    - "workflow/rules/ranking.smk"
    - "workflow/scripts/ranking/rank_orf_retrieval.py"
  target:
    - "workflow/rules/ranking.smk"
    - "workflow/scripts/ranking/rank_orf_retrieval.py"
exports:
  - "output/scoring/retrieved_orfs.tsv"
  - "output/scoring/retrieved_orf_regions.tsv"
consumes:
  - "scoring.output/scoring/hmm_orf_scores.tsv"
  - "scoring.output/scoring/esm_orf_scores.tsv"
verification:
  - "snakemake -n output/scoring/retrieved_orfs.tsv"
status: "active"
---

# Ranking Domain (v2)

## Invariants
- Ranking is retrieval-centric:
  - the ranked entity is the ORF, not the known candidate/reference peptide
  - known candidates define the family reference bank upstream; they are not ranked here
- Ranking is deterministic:
  - sort keys defined
  - tie-break always `orf_id`
- Missing modality scores are allowed only when the corresponding modality is disabled by config.
- `retrieved_orfs.tsv` includes:
  - `orf_retrieval_rank_within_genome` (`1..N` within each genome)
  - configurable primary retrieval score (`best_similarity` or `top_n_mean`)
  - optional composite retrieval score when HMM + ESM are combined
  - ORF coordinates and peptide sequence carried through for downstream inspection
- `retrieved_orf_regions.tsv` is a second-stage clustering artifact:
  - cluster ORFs after ranking, never before scoring
  - ORFs cluster when they overlap by more than `80%` of the shorter interval
  - clustering is done within `(genome_id, contig_id)` coordinate space
  - representative per cluster is chosen by the same stable rule used elsewhere:
    - highest retrieval score
    - tie-break by `orf_id`
- Per-genome ranking is first-class:
  - the canonical wet-lab facing view is “best retrieval hits per genome”
  - global merged output is deterministic but must preserve per-genome ranks

## Test Strategy
- Fixture: verify ORFs are ranked within genome by configured primary ESM score mode.
- Fixture: verify HMM can act as an additional filter/signal without changing deterministic tie-break rules.
- Fixture: verify overlap clustering reduces ranked ORFs into fewer genomic regions in `retrieved_orf_regions.tsv`.
