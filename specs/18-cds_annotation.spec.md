---
name: "cds_annotation"
description: "Config-driven bacterial CDS structural import/calling seam that builds a canonical reference CDS catalog and deterministic reference proteome for downstream projection, effects, GBK export, and conservation"
author: "Magnus Ohle"
paths:
  current: []
  target:
    - "workflow/rules/cds_annotation.smk"
    - "workflow/envs/cds_annotation.yaml"
    - "workflow/scripts/cds_annotation/common.py"
    - "workflow/scripts/cds_annotation/normalize_cds_sources.py"
    - "workflow/scripts/cds_annotation/import_structural_tsv.py"
    - "workflow/scripts/cds_annotation/import_structural_genbank.py"
    - "workflow/scripts/cds_annotation/import_structural_gff3.py"
    - "workflow/scripts/cds_annotation/merge_structural_candidates.py"
    - "workflow/scripts/cds_annotation/call_cds_pyrodigal.py"
    - "workflow/scripts/cds_annotation/enrich_cds_bakta.py"
    - "workflow/scripts/cds_annotation/import_pgap_annotation.py"
    - "workflow/scripts/cds_annotation/rescue_cds_with_diamond.py"
    - "workflow/scripts/cds_annotation/scan_domains_hmmer.py"
    - "workflow/scripts/cds_annotation/build_cds_catalog.py"
    - "workflow/scripts/cds_annotation/finalize_cds_catalog.py"
    - "workflow/scripts/cds_annotation/emit_reference_proteome.py"
    - "workflow/scripts/cds_annotation/cluster_proteins_mmseqs.py"
exports:
  - "output/cds_annotation/reference/cds.catalog.tsv"
  - "output/cds_annotation/reference/proteome.faa"
  - "output/cds_annotation/reference/proteome.tsv"
  - "output/cds_annotation/reference/cds_qc.tsv"
  - "output/cds_annotation/reference/summary/cds_annotation_report.json"
  - "output/cds_annotation/reference/homology_hits.tsv (optional)"
  - "output/cds_annotation/reference/domain_hits.tsv (optional)"
  - "output/cds_annotation/reference/orthogroups.tsv (optional)"
consumes:
  - "pipeline_core.output/provenance/run_manifest.json"
  - "genome_ingest.output/genomes/contigs.fna"
  - "genome_ingest.output/genomes/cds.tsv (optional ingest-normalized structural rows)"
  - "input/genotyping/reference.gbk (optional)"
  - "resources/cds/*.gbk|*.gff3|*.tsv|*.faa|*.hmm (optional)"
verification:
  - "snakemake -n output/cds_annotation/reference/summary/cds_annotation_report.json"
status: "active"
---

# CDS Annotation Domain

## Scope
- Own the upstream reference-side CDS seam:
  - structural CDS import/calling
  - optional annotation enrichment
  - provenance-aware reconciliation into one canonical reference catalog
  - deterministic reference proteome emission
- Separate structural CDS discovery from sample-side genotype realization:
  - `cds_annotation` builds the reference CDS substrate
  - `genotyping` projects that substrate through final consensus/variant decisions
  - downstream conservation/family logic consumes projected proteomes and optional orthogroup/domain enrichments

## Current Implementation Boundary
- Implemented now:
  - deterministic source normalization
  - format-split structural ingestion for ingest TSV, GenBank, and GFF3 sources
  - optional PGAP import via dedicated domain seam reusing the format-specific importers
  - optional Pyrodigal structural calling for `call_only` and `hybrid` modes
  - optional Bakta enrichment seeded from pre-merged structural regions and parsed from Bakta JSON outputs
  - shared sequence/translation utility layer consumed by both import and catalog build
  - canonical catalog reconciliation with provenance-ranked structural vs functional fields
  - start-site drift clustering on shared 3' anchor + frame bucket
  - explicit equal-rank tie handling with deterministic source-id/source-cds-id fallback
  - raw-catalog to evidence to finalized-catalog flow so homology/domain evidence can enrich the canonical CDS contract
  - deterministic reference proteome FASTA/TSV emission
  - optional homology rescue/naming hits from configured protein libraries
  - optional HMMER domain-hit emission from configured HMM libraries
  - optional orthogroup clustering over the reference proteome
  - actual `diamond`/`mmseqs2` runner paths with explicit fail-fast behavior when the binaries are unavailable or fail at runtime
- Still scaffolded:
  - no additional CDS discovery/rescue caller beyond Pyrodigal + library/domain seams

## Design Rules
- Reference CDS discovery is upstream; per-sample CDS realization is downstream of consensus.
- Structural provenance and functional provenance are separate fields:
  - higher-trust imported/PGAP coordinates can stay locked
  - lower-risk enrichment layers may add product/family metadata without silently moving coordinates
- Caller/import disagreement is handled as provenance-ranked evidence, not as ground truth.
- The domain must be deterministic and config-driven.
- Tool execution is fail-fast:
  - if `diamond`, `mmseqs`, `bakta`, or `hmmsearch` cannot execute successfully, the CDS domain must fail rather than switching to a slower heuristic fallback
- Temporary working state must be ephemeral:
  - large tool work directories belong in process-scoped temporary directories, not hidden persistent folders beside final outputs
- Structural importers may skip malformed annotation rows, but they must only catch row-local parse/validation errors:
  - broad catch-all exception handlers are not allowed in the format import seams

## Script Responsibilities
- `normalize_cds_sources.py`:
  - validate and normalize configured CDS sources
  - assign source IDs, source kinds, and precedence ranks
  - no structural reconciliation
- `import_structural_tsv.py`:
  - parse TSV structural inputs into canonical candidate rows
  - per-row logging + skip accounting for malformed rows only
  - unexpected structural/runtime failures must abort the script
- `import_structural_genbank.py`:
  - parse GenBank structural inputs into canonical candidate rows
  - per-feature logging + skip accounting for malformed features only
  - unexpected structural/runtime failures must abort the script
- `import_structural_gff3.py`:
  - parse GFF3 CDS features into canonical candidate rows
  - per-row logging + skip accounting for malformed rows only
  - unexpected structural/runtime failures must abort the script
- `merge_structural_candidates.py`:
  - deterministic merge only
  - no reconciliation decisions
- `call_cds_pyrodigal.py`:
  - structural prediction only
  - raw coordinates, partial flags, translation table, and caller provenance
- `enrich_cds_bakta.py`:
  - optional Bakta enrichment only
  - may annotate or add candidates, but does not finalize precedence
  - consumes pre-merged structural regions when configured
  - uses temporary work directories that are cleaned automatically
- `import_pgap_annotation.py`:
  - PGAP structural/functional import only
  - reuse format-specific GenBank/GFF3 parser seams under PGAP provenance
- `rescue_cds_with_diamond.py`:
  - trusted-library rescue/naming only
  - does not alter locked coordinates by itself
  - uses the configured `diamond`/`mmseqs2` search engine directly
  - if the selected tool is unavailable or fails, the script fails; there is no Python overlap-search fallback
  - uses temporary work directories that are cleaned automatically
- `scan_domains_hmmer.py`:
  - domain/family assignment only
  - uses temporary work directories that are cleaned automatically
- `build_cds_catalog.py`:
  - authoritative CDS decision layer for the reference
  - owns precedence, structural deduplication, provenance fields, and final stable IDs
  - emits the raw structural-first catalog layer
- `finalize_cds_catalog.py`:
  - overlays homology/domain evidence onto the raw catalog
  - updates report counts and preserves deterministic final ordering
- `emit_reference_proteome.py`:
  - deterministic FASTA/TSV only
  - never reclassifies CDS structure
- `cluster_proteins_mmseqs.py`:
  - optional orthogroup/clustering layer for conservation over novel/unanchored CDS sets
  - activated only when `cds_annotation.orthogroups.enabled=true`
  - requires `mmseqs easy-cluster`
  - if `mmseqs` is unavailable or fails, the script fails; there is no Python clustering fallback
  - uses temporary work directories that are cleaned automatically

## Canonical Catalog Contract
`output/cds_annotation/reference/cds.catalog.tsv` required columns:
- `genome_id`, `contig_id`, `cds_id`
- `start0`, `end0`, `strand`, `frame`
- `translation_table`
- `start_codon`, `stop_codon`
- `is_partial_5p`, `is_partial_3p`, `has_internal_stop`
- `cds_len_nt`, `cds_sha256`
- `aa_len`, `aa_sha256`
- `structure_source`, `structure_rank`
- `annotation_source`, `annotation_rank`
- `parent_cds_id` (nullable)
- `gene_id`, `gene_symbol`, `product`, `family_id` (nullable)
- `notes`

Notes:
- `frame` uses the repo-wide internal translation-frame semantics: contig-relative 0-based frame offset `0|1|2` in forward contig space.
- Imported format-native fields such as GFF3 `phase` and GenBank `codon_start` are provenance only and must not overwrite the canonical internal `frame`.
- `aa_sequence` may be carried as an additional column for deterministic proteome emission.
- `parent_cds_id` is nullable on the reference catalog and becomes the stable projection anchor downstream.

## Reference Proteome Contract
`output/cds_annotation/reference/proteome.tsv` must be deterministic and keyed by `cds_id`.

Recommended fields:
- `genome_id`, `contig_id`, `cds_id`
- `gene_id`, `gene_symbol`, `product`
- `aa_len`, `aa_sha256`, `aa_sequence`
- `structure_source`, `annotation_source`, `notes`

## Reconciliation Policy
- Structural rows with identical coordinate keys are reconciled into one canonical CDS:
  - exact duplicates collapse into one canonical CDS
- Structural rows with the same contig, strand, translation table, 3' anchor, and frame bucket are treated as one start-site-variant cluster:
  - structure winner comes from the best `structure_rank`
  - annotation winner comes from the best `annotation_rank`
  - equal-rank structure ties are resolved deterministically using:
    - non-partial 5' starts before partial starts
    - no-internal-stop candidates before internal-stop candidates
    - modal start-site support within the cluster before singleton start sites
    - shorter upstream extension before longer extension when support is otherwise tied
    - lexical source/source_cds_id order only as the final deterministic fallback
  - equal-rank annotation ties are resolved deterministically using annotation quality, not mere field presence:
    - descriptive product/family annotations beat vague strings such as `hypothetical protein`
    - family identifiers beat plain free-text-only annotations
    - curated-looking gene symbols beat placeholder-style names
    - lexical source/source_cds_id order is only the final deterministic fallback
  - tie-resolution reasons must be surfaced in catalog notes and QC/report outputs
- Functional evidence from `diamond`/`hmmer` sidecar steps may fill empty annotation fields during catalog finalization:
  - structure is never altered during this phase
  - transferred annotations are surfaced in `notes` and report counters
- Overlap handling belongs here, not in downstream consumers.
- Lower-rank duplicate structures are retained only in QC/provenance outputs, not as parallel catalog rows.

## Downstream Contract With Genotyping
- `genotyping` must consume `output/cds_annotation/reference/cds.catalog.tsv`, not raw ingest `cds.tsv`, for:
  - effect calling
  - proteome emission
  - consensus GBK export
- Sample-aware projection belongs downstream of final consensus decisions.
- Novel consensus-side CDS discovery is optional fallback behavior, not the canonical proteome path.

## Test Strategy
- Unit tests:
  - contract validation for `cds.catalog.tsv`
  - deterministic source normalization
  - import of ingest-style CDS rows and GenBank CDS features
  - structural deduplication and provenance-rank selection
- Integration tests:
  - config-gated dry-run stability
  - reference catalog, proteome, homology-hit, domain-hit, and orthogroup emission from fixture ingest inputs
