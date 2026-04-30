---
name: "dataset"
description: "Anchor around lab motifs/loci and emit precursor candidate set with stable candidate_id + coordinate pointers"
author: "Magnus Ohle"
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
- Generate ORF-level precursor candidates anchored to lab-defined motifs/loci.
- Match core AA motifs against ORF AA outputs from `orf_harvesting` on a per-genome basis.
- Support an explicit dataset-only genome source distinct from the main retrieval/evaluation genome set.
- Support region-targeted dataset-source ingest:
  - dataset-source GBKs may be reduced upstream to accession-anchored windows before ORF harvesting
  - candidate generation then operates only on ORFs harvested from those anchored regions
- Provide deterministic candidate sequences that can optionally seed HMM profile construction in `scoring` (`hmm_profile_mode=build_from_dataset`).
- Emit both:
  - peptide sequences (FASTA)
  - rich metadata (TSV) including coordinate pointers for downstream mapping/conservation.

## Invariants
- candidate_id is stable and reproducible:
  - candidate_id = blake2b(genome_id, contig_id, strand, frame, nt_start_core, nt_end_core, peptide_seq, anchor_id)
- TSV must include coordinate anchors:
  - enough to re-fetch DNA windows later without re-parsing GBK features
- Candidates are full ORFs, not sub-ORF synthetic precursors:
  - core matching plus configured N/C extension bounds is an inclusion filter only
  - when an ORF passes the extension gate, the emitted candidate peptide is the full ORF peptide
  - `nt_start_window/nt_end_window` remain the public coordinate columns for compatibility, but they now equal the full ORF span exactly
- ORF-driven matching is authoritative:
  - candidates are generated from ORF index peptide sequences (not direct genome NT motif search)
  - processing is deterministic per genome (`genome_id`) and per ORF ordering
  - ORFs are streamed from the SQLite index cursor; dataset generation must not materialize the full ORF table via `fetchall()`
  - core matching is single-pass per ORF via `pyahocorasick`, not an anchor-by-anchor nested string-search loop
- Dataset genome source is explicit and config-driven:
  - default: consume canonical `output/genomes/*` + `output/orfs/*`
  - optional alternate source: when `dataset.source_input_dir` is set, dataset builds an auxiliary ingest/ORF branch under `output/dataset_source/*`
  - alternate dataset-source artifacts are workflow internals; only `precursor_dataset.tsv` / `.faa` remain public exports
- Alternate dataset source must not leak into retrieval/evaluation:
  - main `output/genomes/*` and `output/orfs/*` remain the search space for scoring, ranking, evaluation, and conservation unless those domains are independently reconfigured
  - dataset-only source exists solely to define the validated/reference family upstream
- Lab core input is explicit and fail-fast:
- `lab_core.csv` must provide both anchor identifier and core peptide columns
  - core peptides must contain only amino-acid letters (`A-Z`) after trimming
  - invalid/empty/missing anchor/core rows are rejected (no silent row dropping or auto-generated anchor IDs)
- N/C-term extension gating is explicit and deterministic:
  - `nterm_extension_aa = core_match_start_aa`
  - `cterm_extension_aa = peptide_len_aa - (core_match_start_aa + core_len_aa)`
  - each side passes if extension is either `0` or within configured `[min, max]`
  - passing the gate selects the full ORF; it does not carve out a shorter candidate interval
- config knobs:
  - `dataset.nterm_extension_min_aa`
  - `dataset.nterm_extension_max_aa`
  - `dataset.cterm_extension_min_aa`
  - `dataset.cterm_extension_max_aa`
- Alternate dataset-source knobs:
  - `dataset.source_input_dir` (nullable): alternate GBK folder for dataset generation
  - `dataset.source_limit_gbks` (0 = all): limit applied only to the alternate dataset-source ingest branch
  - `dataset.source_region_filter`: optional ingest-time region restriction for the dataset-source branch
    - supports accession-window targeting from an external anchor CSV
    - supports feature-qualified region selection when dataset-source GBKs already carry region annotations
  - alternate dataset-source ingest scans recursively for `.gbk`, `.gb`, and `.gbff`
  - when nested files are used, dataset-source `genome_id` is derived from the immediate parent folder name rather than the contig-file stem
  - multiple GenBank files under the same dataset-source genome folder are ingested together as one dataset genome
  - dataset-source genome IDs are normalized away from NA-like sentinel tokens (`nan`, `null`, `none`, `na`, `n/a`) so they remain stable strings across TSV round-trips
- Output ordering deterministic (sort by candidate_id)

## Output Contract: precursor_dataset.tsv
Required columns:
- candidate_id
- peptide_seq
- genome_id, contig_id, strand, frame
- nt_start_core, nt_end_core
- nterm_extension_aa, cterm_extension_aa
- anchor_id (from lab_core.csv) + anchor metadata fields you rely on
- nt_start_window, nt_end_window (exact full-ORF interval; retained as compatibility columns)
- cds_length (if relevant), source_locus_id (optional)

## Test Strategy
- Fixture lab_core.csv + tiny genome fixture produces:
  - expected number of candidates
  - deterministic candidate_ids
  - FASTA headers align with TSV rows
  - explicit extension-range tests: only ORFs with 0-extension or extension within the configured per-side range are emitted
- Workflow test:
  - when `dataset.source_input_dir` is set, the DAG resolves through `output/dataset_source/genomes/*` and `output/dataset_source/orfs/*` while retrieval/evaluation still use canonical `output/genomes/*` and `output/orfs/*`
