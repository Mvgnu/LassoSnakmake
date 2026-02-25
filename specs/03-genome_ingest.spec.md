---
name: "genome_ingest"
description: "Canonicalize GBK inputs into stable contig FASTA + metadata for coordinate extraction"
paths:
  current:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/ingest_genomes.py"
  target:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/ingest_genomes.py"
exports:
  - "output/genomes/contigs.fna"
  - "output/genomes/contigs.tsv"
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
- This becomes the universal coordinate reference for ORF enumeration and DNA window extraction.
- When `genotyping.enabled=true` and `genotyping.mode=emit_consensus_contigs`, ingest uses
  `output/genotyping/consensus/contigs.{fna,tsv}` as authoritative source and projects them to
  `output/genomes/contigs.{fna,tsv}` for downstream domains.

## Invariants
- `genome_id` is stable (derived from file stem or explicit metadata).
- `contig_id` is stable within genome and unique across whole pipeline by namespacing:
  - `contig_id := {genome_id}::{contig_local_id}`
- FASTA emission is deterministic (contig order sorted by contig_id).
- TSV contains contig length and a checksum for sanity.
- Source selection is deterministic and config-driven:
  - default source: input GBKs
  - consensus source: genotyping consensus outputs when explicitly enabled

## Output Contract (contigs.tsv)
Required columns:
- genome_id
- contig_id
- contig_len_nt
- source_path
- contig_sha256

## Test Strategy
- Fixture GBK with 2 contigs, ensure deterministic output and stable ids.
