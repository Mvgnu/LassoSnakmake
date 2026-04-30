---
name: "genome_ingest"
description: "Canonicalize GBK inputs into stable contig FASTA + ingest-normalized CDS feature metadata via per-GBK ingest + deterministic merge"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/genomes/ingest_genomes.py"
  target:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/genomes/ingest_genomes.py"
exports:
  - "output/genomes/contigs.fna"
  - "output/genomes/contigs.tsv"
  - "output/genomes/cds.tsv"
  - "output/genomes/ingest_status.tsv"
consumes:
  - "input/*.gbk (or input/*.fna + input/*.gff as future)"
  - "genotyping.output/genotyping/consensus/contigs.fna (optional when genotyping consensus mode enabled)"
  - "genotyping.output/genotyping/consensus/contigs.tsv (optional when genotyping consensus mode enabled)"
verification:
  - "snakemake -n output/genomes/contigs.tsv"
status: "active"
---

# Genome Ingest Domain

## Scope
- Parse GenBank files and emit:
  - one canonical FASTA of contigs
  - one TSV mapping contig_id -> genome_id, length, source file
  - one TSV of CDS feature coordinates/metadata (`cds.tsv`) as ingest-normalized structural input for `cds_annotation`
- Optionally constrain ingest to biologically anchored subregions before any downstream ORF work:
  - feature-qualified regions already present in GenBank annotation (for example antiSMASH `region` features with `product=lassopeptide`)
  - accession-anchored windows around matched CDS features (for example `+-20 kb` around peptidase accessions from a lab anchor table)
- Execution model:
  - one ingest job per GBK file (memory-bounded, fault-isolated)
  - one deterministic streaming merge job over per-GBK artifacts
  - both rule entrypoints dispatch into the same owned implementation script (`ingest_genomes.py`)
- This becomes the universal coordinate reference for ORF enumeration and DNA window extraction.
- When `genotyping.enabled=true` and `genotyping.mode=emit_consensus_contigs`, ingest uses
  `output/genotyping/consensus/contigs.{fna,tsv}` as authoritative source and projects them to
  `output/genomes/contigs.{fna,tsv}` for downstream domains.

## Invariants
- `genome_id` is stable (derived from file stem or explicit metadata).
- `contig_id` is stable within genome and unique across whole pipeline by namespacing:
  - `contig_id := {genome_id}::{contig_local_id}`
  - when region-constrained ingest is enabled, emitted contigs are stable slices:
    - `contig_id := {genome_id}::{contig_local_id}::{region_label}::{start}_{end}`
- FASTA emission is deterministic (contig order sorted by contig_id).
- TSV contains contig length and a checksum for sanity.
- CDS feature output is deterministic and coordinates are 0-based half-open in forward contig space.
- When region-constrained ingest is enabled:
  - only matched/sliced regions are emitted to `contigs.fna` / `contigs.tsv`
  - CDS rows are emitted only when fully contained inside the retained slice
  - emitted CDS coordinates are rebased to the sliced contig coordinate system
  - downstream domains must treat the sliced contig as the authoritative coordinate space and must not re-expand to the parent whole-record interval
- `frame` in ingest `cds.tsv` is the repo-wide contig-relative 0-based translation frame offset `0|1|2`.
- CDS start/stop codon triplets are emitted from observed input sequence slices (no hard-coded codon classification in ingest).
- CDS metadata in `cds.tsv` is an ingest-normalized structural handoff, not the final reference CDS catalog.
- `cds_annotation` owns the richer canonical CDS catalog/proteome seam; legacy consumers may still read ingest `cds.tsv` during migration.
- Source selection is deterministic and config-driven:
  - default source: input GBKs
  - consensus source: genotyping consensus outputs when explicitly enabled
- Malformed GBK handling is explicit and logged:
  - per-GBK ingest writes status metadata (`ok|failed`) with error message
  - merge continues over successful GBKs
  - if all GBKs fail, ingest fails fast
- `genome_ingest.fail_on_malformed_gbk` controls whether individual per-GBK failures should immediately fail that job.
- Region targeting is explicit and config-driven:
  - `genome_ingest.region_filter.enabled=false` keeps whole-record ingest behavior
  - `genome_ingest.region_filter.mode=feature_qualifier` selects annotated regions by feature type plus qualifier/value match
  - `genome_ingest.region_filter.mode=accession_window` selects windows around CDS-like features whose qualifiers match accession tokens from an external anchor CSV
  - dataset-source ingest may override the main ingest filter via `dataset.source_region_filter`
- Merge memory model is explicit:
  - merge consumes per-GBK part artifacts in deterministic path order
  - FASTA, contig TSV, and CDS TSV outputs are written by streaming concatenation
  - merge must not materialize all part TSV dataframes and FASTA records in memory simultaneously

## Output Contract (contigs.tsv)
Required columns:
- genome_id
- contig_id
- contig_len_nt
- source_path
- contig_sha256

## Output Contract (cds.tsv)
Required columns:
- cds_id
- genome_id
- contig_id
- record_id
- strand, frame
- nt_start_cds, nt_end_cds
- start_codon_triplet
- stop_codon_triplet
- protein_id
- locus_tag
- gene
- source_path

## Output Contract (ingest_status.tsv)
Required columns:
- genome_id
- source_path
- status in {ok, failed}
- contigs_n
- cds_n
- skipped_cds_n
- error_message

## Test Strategy
- Fixture GBK with 2 contigs, ensure deterministic output and stable ids.
- Fixture with CDS annotations emits deterministic `cds.tsv` rows with unique `cds_id`.
- Mixed valid+malformed GBKs: valid outputs are preserved and malformed file is captured in `ingest_status.tsv`.
