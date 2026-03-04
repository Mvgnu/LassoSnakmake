---
name: "genome_ingest"
description: "Canonicalize GBK inputs into stable contig FASTA + metadata for coordinate extraction via per-GBK ingest + deterministic merge"
paths:
  current:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/genomes/ingest_genomes.py"
    - "workflow/scripts/genomes/ingest_genome_gbk.py"
    - "workflow/scripts/genomes/merge_ingested_genomes.py"
  target:
    - "workflow/rules/genome_ingest.smk"
    - "workflow/scripts/genomes/ingest_genomes.py"
    - "workflow/scripts/genomes/ingest_genome_gbk.py"
    - "workflow/scripts/genomes/merge_ingested_genomes.py"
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
  - one TSV of CDS feature coordinates/metadata (`cds.tsv`) as canonical CDS truth for downstream domains
- Execution model:
  - one ingest job per GBK file (memory-bounded, fault-isolated)
  - one deterministic merge job over per-GBK artifacts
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
- CDS feature output is deterministic and coordinates are 0-based half-open in forward contig space.
- CDS start/stop codon triplets are emitted from observed input sequence slices (no hard-coded codon classification in ingest).
- CDS metadata in `cds.tsv` is the single source of truth for downstream CDS-aware logic (no direct GBK re-parsing in consumers).
- Source selection is deterministic and config-driven:
  - default source: input GBKs
  - consensus source: genotyping consensus outputs when explicitly enabled
- Malformed GBK handling is explicit and logged:
  - per-GBK ingest writes status metadata (`ok|failed`) with error message
  - merge continues over successful GBKs
  - if all GBKs fail, ingest fails fast
- `genome_ingest.fail_on_malformed_gbk` controls whether individual per-GBK failures should immediately fail that job.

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
