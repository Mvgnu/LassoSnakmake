---
name: "orf_harvesting"
description: "Enumerate ORFs beyond CDS (6 frames), index in SQLite, and compute recurrence mapping"
paths:
  current:
    - "workflow/rules/orf_harvesting.smk"
    - "workflow/scripts/orfs/extract_orfs.py"
    - "workflow/scripts/orfs/index_orfs.py"
    - "workflow/scripts/orfs/summarize_orfs.py"
    - "workflow/scripts/orfs/report_orfs.py"
  target:
    - "workflow/rules/orf_harvesting.smk"
    - "workflow/scripts/orfs/extract_orfs.py"
    - "workflow/scripts/orfs/index_orfs.py"
    - "workflow/scripts/orfs/summarize_orfs.py"
    - "workflow/scripts/orfs/report_orfs.py"
exports:
  - "output/orfs/orfs.faa"
  - "output/orfs/orfs.tsv"
  - "output/orfs/orf_index.sqlite"
  - "output/orfs/peptide_recurrence.tsv"
  - "output/orfs/orf_summary.tsv"
  - "output/orfs/interesting_orfs.tsv"
consumes:
  - "genome_ingest.output/genomes/contigs.fna"
  - "genome_ingest.output/genomes/contigs.tsv"
  - "genome_ingest.output/genomes/cds.tsv (for include_cds mode)"
verification:
  - "snakemake -n output/orfs/orf_index.sqlite"
status: "active"
---

# ORF Harvesting Domain (v2)

## Scope
- Enumerate all ORFs (6 frames) between min/max AA lengths (config).
- Optionally include annotated CDS ORFs, but **the domain is not limited to CDS**.
- CDS inclusion must consume `genome_ingest` CDS contract output (`output/genomes/cds.tsv`) rather than reparsing GBK directly.
- Index ORFs into SQLite for fast peptide identity lookups.
- Compute exact peptide recurrence across genomes using peptide_hash.
- Emit deterministic ORF summary and recurrence-focused report artifacts for inspection.

## Invariants
- Deterministic enumeration:
  - ORFs are emitted sorted by (contig_id, strand, frame, nt_start_orf)
- Stable hashing:
  - peptide_hash = blake2b(aa_seq) (hex)
  - orf_id = blake2b(genome_id, contig_id, strand, frame, nt_start_orf, nt_end_orf, peptide_hash)
- Coordinate correctness:
  - nt coords are 0-based half-open in forward contig coordinates
- SQLite schema versioned:
  - table definitions must be stable and validated by contracts
- CDS overlay fail-fast semantics:
  - `include_cds=true` requires all CDS contig references to exist in ingest FASTA
  - invalid CDS rows are surfaced as explicit errors (no silent row drops)

## Output Contract: orfs.tsv
Required columns:
- orf_id, peptide_hash
- genome_id, contig_id, strand, frame
- nt_start_orf, nt_end_orf
- aa_len
- start_codon_triplet (nullable), has_start_codon (bool)
- stop_codon_present (bool)
- source in {six_frame, cds} (at minimum)

## Test Strategy
- Fixture contig with a known alt-frame ORF and known CDS.
- Assert:
  - both are captured (if enabled)
  - coords stable
  - SQLite row counts match TSV
