---
name: "dataset"
description: "Anchor around lab motifs/loci and emit precursor candidate set with stable candidate_id + coordinate pointers"
paths:
  current:
    - "workflow/rules/dataset.smk"
    - "workflow/scripts/dataset/generate_dataset.py"
  target:
    - "workflow/rules/dataset.smk"
    - "workflow/scripts/dataset/generate_dataset.py"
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
- Match core AA motifs against ORF AA outputs from `orf_harvesting` on a per-genome basis.
- Provide deterministic candidate sequences that can optionally seed HMM profile construction in `scoring` (`hmm_profile_mode=build_from_dataset`).
- Emit both:
  - peptide sequences (FASTA)
  - rich metadata (TSV) including coordinate pointers for downstream mapping/conservation.

## Invariants
- candidate_id is stable and reproducible:
  - candidate_id = blake2b(genome_id, contig_id, strand, frame, nt_start_core, nt_end_core, peptide_seq, anchor_id)
- TSV must include coordinate anchors:
  - enough to re-fetch DNA windows later without re-parsing GBK features
- Candidate windows are peptide-derived:
  - `nt_start_window/nt_end_window` must cover the full candidate peptide interval
    (core + configured N/C extensions) and are emitted as the exact candidate span.
- ORF-driven matching is authoritative:
  - candidates are generated from `orfs.tsv` peptide sequences (not direct genome NT motif search)
  - processing is deterministic per genome (`genome_id`) and per ORF ordering
- Lab core input is explicit and fail-fast:
  - `lab_core.csv` must provide both anchor identifier and core peptide columns
  - core peptides must contain only amino-acid letters (`A-Z`) after trimming
  - invalid/empty/missing anchor/core rows are rejected (no silent row dropping or auto-generated anchor IDs)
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
- nt_start_window, nt_end_window (exact candidate interval; no additional dataset-level window offsets)
- cds_length (if relevant), source_locus_id (optional)

## Test Strategy
- Fixture lab_core.csv + tiny genome fixture produces:
  - expected number of candidates
  - deterministic candidate_ids
  - FASTA headers align with TSV rows
  - explicit extension-range tests: only ORFs with 0-extension or extension within the configured per-side range are emitted
