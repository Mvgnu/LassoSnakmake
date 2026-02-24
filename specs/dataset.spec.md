---
name: "dataset"
description: "Anchor around lab motifs/loci and emit precursor candidate set with stable candidate_id + coordinate pointers"
paths:
  current:
    - "workflow/rules/dataset.smk"
    - "workflow/scripts/generate_dataset.py"
  target:
    - "workflow/rules/dataset.smk"
    - "workflow/scripts/generate_dataset.py"
exports:
  - "output/candidates/precursor_dataset.faa"
  - "output/candidates/precursor_dataset.tsv"
consumes:
  - "input/lab_core.csv"
  - "genome_ingest outputs"
  - "orf_harvesting outputs (optional; for recurrence-aware filtering)"
verification:
  - "snakemake -n output/candidates/precursor_dataset.tsv"
status: "active"
---

# Dataset Domain (v2)

## Scope
- Generate precursor candidates anchored to lab-defined motifs/loci.
- Emit both:
  - peptide sequences (FASTA)
  - rich metadata (TSV) including coordinate pointers for downstream mapping/conservation.

## Invariants
- candidate_id is stable and reproducible:
  - candidate_id = blake2b(genome_id, contig_id, strand, frame, nt_start_core, nt_end_core, peptide_seq, anchor_id)
- TSV must include coordinate anchors:
  - enough to re-fetch DNA windows later without re-parsing GBK features
- N/C-term extension gating is explicit and deterministic:
  - `nterm_extension_aa = core_match_start_aa`
  - `cterm_extension_aa = peptide_len_aa - (core_match_start_aa + core_len_aa)`
  - each side passes if extension is either `0` or within configured `[min, max]`
  - config knobs:
    - `dataset.nterm_extension_min_aa`
    - `dataset.nterm_extension_max_aa`
    - `dataset.cterm_extension_min_aa`
    - `dataset.cterm_extension_max_aa`
- Output ordering deterministic (sort by candidate_id)

## Output Contract: precursor_dataset.tsv
Required columns:
- candidate_id
- peptide_seq
- genome_id, contig_id, strand, frame
- nt_start_core, nt_end_core
- nterm_extension_aa, cterm_extension_aa
- anchor_id (from lab_core.csv) + anchor metadata fields you rely on
- window_up_nt, window_down_nt (or explicit nt_start_window/nt_end_window)
- cds_length (if relevant), source_locus_id (optional)

## Test Strategy
- Fixture lab_core.csv + tiny genome fixture produces:
  - expected number of candidates
  - deterministic candidate_ids
  - FASTA headers align with TSV rows
  - explicit extension-range tests: only ORFs with 0-extension or extension within the configured per-side range are emitted
