---
name: "ranking"
description: "Join ORF retrieval scoring tables and emit ranked ORF hits plus clustered regions"
author: "Magnus Ohle"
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
  - "scoring.output/scoring/rules_orf_scores.tsv"
  - "scoring.output/scoring/hmm_orf_scores.tsv"
  - "scoring.output/scoring/esm_orf_scores.tsv"
  - "genome_ingest.output/genomes/cds.tsv"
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
- Retrieval score precision is preserved from upstream scorers:
  - ranking does not widen ESM/HMM/BLAST numeric columns to float64 during aggregation
- `retrieved_orfs.tsv` includes:
  - `orf_retrieval_rank_within_genome` (`1..N` within each genome)
  - configurable primary retrieval score (`best_similarity` or `top_n_mean`)
  - optional `rule_score` and predicted core metadata when rules scoring is enabled
  - optional composite retrieval score when HMM + ESM are combined
  - optional BLAST retrieval metadata when BLAST scoring is enabled:
    - `blast_bitscore`
    - `blast_best_match_id`
    - `blast_top_n_mean_similarity`
  - ORF coordinates and peptide sequence carried through for downstream inspection
  - optional CDS-backmapping enrichment for the ranked ORF itself:
    - `maps_to_cds` (bool)
    - `mapped_cds_id` (nullable)
    - `mapped_protein_id` (nullable)
    - `mapped_cds_product` (nullable)
  - CDS backmapping is a post-ranking annotation concern, not a scoring concern
  - CDS backmapping uses ORF/CDS coordinate geometry, not peptide-family recurrence logic:
    - same `genome_id`
    - same `contig_id`
    - same `strand`
    - same `frame`
    - same numerical stop coordinate
  - CDS backmapping explicitly does not require identical start coordinates:
    - the ranked ORF may extend relative to the annotated CDS start
    - stop-match + strand/frame identity is treated as the decisive equivalence relation
  - CDS backmapping is distinct from `peptide_mapping`:
    - `peptide_mapping` answers “where does peptide P occur in the ORF universe?”
    - ranking-side CDS backmapping answers “does this already-ranked ORF correspond to an annotated CDS in the same genome?”
- `retrieved_orf_regions.tsv` is a second-stage clustering artifact:
  - cluster ORFs after ranking, never before scoring
  - ORFs cluster when they share:
    - the same `strand`
    - the same `frame`
    - the same numerical stop coordinate
  - stop coordinate means:
    - `nt_end_orf` on `+`
    - `nt_start_orf` on `-`
  - clustering is done within `(genome_id, contig_id)` coordinate space
  - clustering input scope is explicit and config-driven:
    - `ranking.cluster_input_mode=all_ranked`: cluster every ranked ORF retained for that genome
    - `ranking.cluster_input_mode=hmm_positive_only`: cluster only ORFs with `hmm_hit=true`
    - `ranking.cluster_input_mode=top_n_per_genome`: cluster only the top `ranking.cluster_top_n_per_genome` ORFs within each genome
  - representative per cluster is chosen by the same stable rule used elsewhere:
    - highest retrieval score
    - tie-break by `orf_id`
- Per-genome ranking is first-class:
  - the canonical wet-lab facing view is “best retrieval hits per genome”
  - global merged output is deterministic but must preserve per-genome ranks

## Intended Implementation Shape
- Keep retrieval scoring/ranking ORF-centric.
- Implement CDS backmapping as a small ranking-side enrichment step after ORF ranking is finalized.
- Reuse the canonical `genomes/cds.tsv` ingest contract as the annotation source.
- Prefer a dedicated helper script under `workflow/scripts/ranking/` rather than overloading `workflow/scripts/mapping/map_peptides_to_orfs.py`:
  - peptide mapping is peptide-sequence driven
  - CDS backmapping is ranked-ORF driven
  - conservation uses CDS in a different evaluative role and should remain independent of this layer

## Test Strategy
- Fixture: verify ORFs are ranked within genome by configured primary ESM score mode.
- Fixture: verify HMM can act as an additional filter/signal without changing deterministic tie-break rules.
- Fixture: verify BLAST can drive ranking by `blast_bitscore` or `blast_top_n_mean_similarity`.
- Fixture: verify `rule_score` can drive ranking and optional `ranking.min_rule_score` cutoff when enabled.
- Fixture: verify stop-codon clustering reduces ranked ORFs into fewer genomic regions in `retrieved_orf_regions.tsv`.
- Fixture: verify ranked ORFs are backmapped to CDS rows only when `(genome_id, contig_id, strand, frame, stop)` match.
- Fixture: verify CDS backmapping does not require identical ORF/CDS start coordinates.
