---
name: "orf_harvesting"
description: "Enumerate ORFs beyond CDS (6 frames), index in SQLite, and compute recurrence mapping"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/orf_harvesting.smk"
    - "workflow/scripts/orfs/list_orf_genomes.py"
    - "workflow/scripts/orfs/merge_orf_shards.py"
    - "workflow/scripts/orfs/extract_orfs.py"
    - "workflow/scripts/orfs/index_orfs.py"
    - "workflow/scripts/orfs/summarize_orfs.py"
    - "workflow/scripts/orfs/report_orfs.py"
    - "workflow/scripts/orfs/blast_recurrence_peptides.py"
  target:
    - "workflow/rules/orf_harvesting.smk"
    - "workflow/scripts/orfs/list_orf_genomes.py"
    - "workflow/scripts/orfs/merge_orf_shards.py"
    - "workflow/scripts/orfs/extract_orfs.py"
    - "workflow/scripts/orfs/index_orfs.py"
    - "workflow/scripts/orfs/summarize_orfs.py"
    - "workflow/scripts/orfs/report_orfs.py"
    - "workflow/scripts/orfs/blast_recurrence_peptides.py"
exports:
  - "output/orfs/orfs.faa"
  - "output/orfs/orfs.tsv"
  - "output/orfs/orf_index.sqlite"
  - "output/orfs/peptide_recurrence.tsv"
  - "output/orfs/orf_summary.tsv"
  - "output/orfs/interesting_orfs.tsv"
  - "output/orfs/peptide_recurrence_blast_queries.tsv (optional)"
  - "output/orfs/peptide_recurrence_blast_hits.tsv (optional)"
consumes:
  - "genome_ingest.output/genomes/parts/{genome_id}.contigs.fna"
  - "genome_ingest.output/genomes/parts/{genome_id}.contigs.tsv"
  - "genome_ingest.output/genomes/parts/{genome_id}.cds.tsv (for include_cds mode)"
  - "genome_ingest.output/genomes/ingest_status.tsv"
verification:
  - "snakemake -n output/orfs/orf_index.sqlite"
status: "active"
---

# ORF Harvesting Domain (v2)

## Scope
- Enumerate all ORFs (6 frames) between min/max AA lengths (config).
- Optionally include annotated CDS ORFs, but **the domain is not limited to CDS**.
- CDS inclusion must consume `genome_ingest` CDS contract output (`output/genomes/cds.tsv`) rather than reparsing GBK directly.
- Respect any upstream ingest-region restriction exactly:
  - when `genome_ingest` emits only anchored/region-sliced contigs, ORF harvesting must enumerate only within those emitted slices
  - ORF harvesting must not re-open GBK files or reconstruct whole-contig context outside the ingest contract
- Index ORFs into SQLite for fast peptide identity lookups.
- Compute exact peptide recurrence across genomes using peptide_hash.
- Emit deterministic ORF summary and recurrence-focused report artifacts for inspection.
- Optionally collapse high-recurrence near-duplicate peptides and query the deduplicated representatives against NCBI BLASTP.
- ORF extraction is genome-scoped:
  - one extraction job is emitted per `genome_id`
  - each extraction job consumes only the matching genome-ingest part files, not the merged global contig/CDS tables
  - canonical `orfs.tsv` / `orfs.faa` are deterministic streaming merges of per-genome shard outputs
  - local concurrency of extraction jobs is explicitly controlled by `orf_harvesting.scheduler_cores`
    via Snakemake scheduler tokens; this exists to cap RAM pressure on workstation-class machines
  - this is required to keep RAM bounded on multi-genome runs and to isolate malformed single-genome inputs
- ORF indexing and summary generation are shard-driven:
  - SQLite indexing and per-genome summary aggregation consume shard TSVs directly
  - they must not require loading the merged `orfs.tsv` back into memory just to rebuild derivative artifacts
  - `orf_index.sqlite` and `peptide_recurrence.tsv` are emitted atomically as a paired completion boundary
  - downstream consumers like `interesting_orfs.tsv` must depend on the full ORF index artifact set, not only the SQLite path
  - optional BLAST recurrence reporting consumes `interesting_orfs.tsv`, never the raw ORF SQLite directly
  - BLAST recurrence deduplication is representative-based:
    - only peptides with `occurrence_count >= orf_harvesting.recurrence_blast.min_occurrence_count` are eligible
    - candidates are sorted longest-first, then by recurrence support
    - a shorter peptide is collapsed into an already-selected longer representative when the best ungapped window identity of the shorter against the longer is at least `containment_identity_fraction`
    - the selected representative remains the longest available sequence for that collapsed family
  - NCBI BLAST recurrence querying is batch-oriented:
    - up to `batch_size` peptide FASTA queries are submitted per BLAST request
    - submit spacing defaults to `10` seconds to respect NCBI BLAST service guidance
    - polling of a submitted RID defaults to `60` seconds between checks
    - `tool` and `email` identifiers must be provided in config when this mode is enabled

## Invariants
- Deterministic enumeration:
  - ORFs are emitted sorted by (contig_id, strand, frame, nt_start_orf)
- Stable hashing:
  - peptide_hash = blake2b(aa_seq) (hex)
  - orf_id = blake2b(genome_id, contig_id, strand, frame, nt_start_orf, nt_end_orf, peptide_hash)
- Coordinate correctness:
  - nt coords are 0-based half-open in forward contig coordinates
  - when ingest produced sliced region contigs, ORF coordinates are relative to the sliced contig contract emitted by ingest
- Start codon semantics are config-driven:
  - ORF start-codon classification comes from `orf_harvesting.start_codons`
  - shared translation helpers must not inject hidden fallback start-codon sets
- SQLite schema versioned:
  - table definitions must be stable and validated by contracts
  - bulk SQLite index builds must insert ORF rows before creating secondary indexes
  - one-shot index builds must not use WAL journaling; build-time SQLite pragmas may be used only to accelerate this disposable pre-validation artifact
- CDS overlay fail-fast semantics:
  - `include_cds=true` requires all CDS contig references to exist in ingest FASTA
  - invalid CDS rows are surfaced as explicit errors (no silent row drops)
- Per-genome extraction outputs are not final public artifacts:
  - shard files exist only as workflow internals
  - merged canonical outputs remain the only cross-domain contract surface
- Extraction memory model is explicit:
  - when `include_cds=false`, genome contig sequences are streamed through ORF enumeration and must not be retained beyond the current contig
  - when `include_cds=true`, contig sequence retention is allowed only for the current genome and only to support CDS overlay
- Merge memory model is explicit:
  - merging shard TSV/FASTA outputs must be streaming and deterministic
  - the merge step must not materialize the full ORF universe in pandas and FASTA-record lists simultaneously

## Output Contract: orfs.tsv
Required columns:
- orf_id, peptide_hash
- genome_id, contig_id, strand, frame
- nt_start_orf, nt_end_orf
- aa_len
- start_codon_triplet (nullable), has_start_codon (bool)
- stop_codon_present (bool)
- source in {six_frame, cds} (at minimum)

## Optional Output Contract: peptide_recurrence_blast_queries.tsv
Required columns:
- peptide_hash, peptide_seq
- aa_len, genome_count, occurrence_count, recurrence_score
- blast_query_selected (bool)
- blast_representative_peptide_hash
- blast_representative_peptide_seq

## Optional Output Contract: peptide_recurrence_blast_hits.tsv
Required columns:
- query_peptide_hash, query_peptide_seq, query_aa_len
- hit_rank
- subject_id, subject_accession, subject_description
- evalue, bitscore
- identities, positives, gaps, align_len
- query_start, query_end
- subject_start, subject_end

## Test Strategy
- Fixture contig with a known alt-frame ORF and known CDS.
- Assert:
  - both are captured (if enabled)
  - coords stable
  - SQLite row counts match TSV
