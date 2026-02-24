---
name: "peptide_mapping"
description: "Given AA sequences, find all encoding ORFs across genomes (alt starts/leaders/fragments), emit occurrences + DNA windows"
paths:
  current:
    - "workflow/rules/peptide_mapping.smk"
    - "workflow/scripts/map_peptides_to_orfs.py"
  target:
    - "workflow/rules/peptide_mapping.smk"
    - "workflow/scripts/map_peptides_to_orfs.py"
exports:
  - "output/mapping/candidate_occurrences.tsv"
  - "output/mapping/candidate_windows.fna"
consumes:
  - "orf_harvesting.output/orf_index.sqlite"
  - "genome_ingest.output/genomes/contigs.fna"
  - "dataset.output/candidates/precursor_dataset.tsv (optional source of peptides)"
verification:
  - "snakemake -n output/mapping/candidate_occurrences.tsv"
status: "active"
---

# Peptide Mapping Domain

## Scope
- This domain answers: “given a peptide sequence P, where does it occur in the genomic ORF universe?”
- It must support:
  - 6-frame ORFs (beyond CDS)
  - alt starts (ATG/GTG/TTG/etc. configurable)
  - leader/tail context extraction
  - fragment hits (contig edge, missing stop) without dropping them

## Invariants
- Complete: no exact AA matches are missed for the indexed ORF set.
- Deterministic: same inputs/config -> identical occurrences TSV (sorted).
- Coordinate-correct: occurrences output must allow re-fetching DNA windows exactly.

## Output Contract: candidate_occurrences.tsv
Required columns:
- candidate_id (if mapping from dataset; else query_id)
- peptide_seq
- peptide_hash
- genome_id, contig_id
- strand (+/-), frame (0/1/2)
- nt_start_core, nt_end_core
- nt_start_orf, nt_end_orf
- orf_type in {full, fragment_leader, fragment_tail, internal_peptide}
- has_start_codon (bool), start_codon_triplet (nullable), start_codon_nt_pos (nullable)

## Output Contract: candidate_windows.fna
FASTA headers must include at minimum:
- candidate_id
- contig_id
- strand/frame
- nt_start_orf/nt_end_orf
- nt_start_core/nt_end_core

## Test Strategy
- Synthetic fixture genome containing known peptide hits in:
  - forward frame, reverse frame
  - internal peptide
  - contig-edge fragment
  - alt-start ORF
- Assert all hits recovered and classified correctly.
