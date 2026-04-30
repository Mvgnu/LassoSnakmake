---
name: "cds_nt_conservation"
description: "Optional codon-aware nucleotide conservation maps over matched CDS groups downstream of cds_annotation"
author: "Magnus Ohle"
paths:
  current: []
  target:
    - "workflow/rules/cds_nt_conservation.smk"
    - "workflow/envs/cds_nt_conservation.yaml"
    - "workflow/scripts/cds_nt_conservation/build_cds_groups.py"
    - "workflow/scripts/cds_nt_conservation/extract_group_sequences.py"
    - "workflow/scripts/cds_nt_conservation/align_group_codons.py"
    - "workflow/scripts/cds_nt_conservation/summarize_group_conservation.py"
    - "workflow/scripts/cds_nt_conservation/project_conservation_windows.py"
exports:
  - "output/cds_nt_conservation/group_members.tsv"
  - "output/cds_nt_conservation/group_summary.tsv"
  - "output/cds_nt_conservation/window_metrics.tsv"
  - "output/cds_nt_conservation/genome_cds_conservation_windows.tsv"
  - "output/cds_nt_conservation/summary/cds_nt_conservation_report.json"
  - "output/cds_nt_conservation/alignments/*.codon.fna (optional)"
  - "output/cds_nt_conservation/alignments/*.aa.faa (optional)"
consumes:
  - "pipeline_core.output/provenance/run_manifest.json"
  - "cds_annotation.output/cds_annotation/reference/cds.catalog.tsv"
  - "cds_annotation.output/cds_annotation/reference/proteome.tsv"
  - "cds_annotation.output/cds_annotation/reference/proteome.faa"
  - "genome_ingest.output/genomes/contigs.fna"
  - "cds_annotation.output/cds_annotation/reference/orthogroups.tsv (optional)"
  - "cds_annotation.output/cds_annotation/reference/homology_hits.tsv (optional)"
verification:
  - "snakemake -n output/cds_nt_conservation/summary/cds_nt_conservation_report.json"
status: "proposed"
---

# CDS NT Conservation Domain

## Scope
- Optional downstream domain after `cds_annotation` for cross-genome CDS-level nucleotide conservation analysis.
- Match CDS calls across genomes using stable anchors or protein-space homology groups.
- Extract coding nucleotide sequences in coding orientation and align them on a codon-aware scaffold.
- Emit:
  - CDS-group membership
  - codon-aware group alignments
  - amino-acid and nucleotide conservation tracks
  - per-genome conserved CDS windows projected back to genome coordinates
  - dual-constraint windows where nucleotide conservation exceeds what amino-acid conservation alone would predict

## Activation
- Enabled only when `cds_nt_conservation.enabled=true`.
- Must remain fully optional and excluded from default core discovery targets unless explicitly enabled.
- Depends on successful `cds_annotation`; it must not run from raw ingest `cds.tsv`.

## Design Position
- This is not an extension of the current ORF retrieval/conservation null domain.
- This is a separate CDS-homology alignment domain with a different unit of analysis:
  - current `conservation`: retrieved ORFs, recurrence, codon-shuffle nulls
  - `cds_nt_conservation`: matched CDS groups, codon-aware multiple alignment, per-column/window conservation maps

## Grouping Modes
- `protein_homology_group` (default for current reference-side multi-genome catalogs):
  - group CDS across genomes using protein homology
  - preferred source order:
    - `cds_annotation/reference/orthogroups.tsv` when available
    - otherwise a domain-owned protein grouping step over `proteome.faa`
- `reference_anchor` (preferred when stable projection anchors exist):
  - group CDS by `parent_cds_id`
  - intended for future projected/sample-side CDS catalogs or any anchored reference-projection workflow
- Grouping mode must be explicit and deterministic.

## Alignment Strategy
- Protein space is used to define homologous CDS groups.
- Nucleotide space is used to measure CDS conservation within each homologous group.
- Canonical alignment mode:
  - peptide multiple sequence alignment
  - back-translation to codon alignment
- Direct raw nucleotide alignment across divergent CDS is not the default and must not be the primary mode.
- Tool roles are explicit:
  - `mmseqs2` / `diamond`: grouping/search only
  - peptide aligner such as `mafft`: scaffold alignment
  - codon-aware back-translation or codon-aware aligner such as `MACSE`: codon alignment

## Rationale
- Codon-aware alignment remains the most stable global scaffold for homologous CDS comparison across genomes.
- Raw nucleotide alignment across divergent CDS is too brittle under synonymous drift and codon-bias variation.
- However, codon-aware alignment is optimized for CDS homology, not for direct RNA-structure alignment.
- Therefore the domain must emit separate amino-acid and nucleotide conservation tracks rather than collapsing everything into one score.

## Dual-Constraint Interpretation
- The domain must explicitly model the possibility that a CDS contains embedded nucleotide-level functional constraints beyond amino-acid conservation.
- After codon-aware alignment, compute separate tracks for:
  - amino-acid conservation
  - nucleotide conservation
  - nucleotide entropy
  - synonymous-site constraint
  - gap fraction
- Use these to derive a `dual_constraint_score` or equivalent `excess_nt_constraint` metric:
  - windows where nucleotide conservation is stronger than expected from amino-acid conservation alone are flagged as candidate embedded RNA-functional regions
- These signals are hypothesis-generating and must not be treated as definitive RNA-structure calls.

## Invariants
- CDS sequences are extracted in coding orientation from `genome_ingest.output/genomes/contigs.fna`.
- All aligned nucleotide sequences must be codon-aligned:
  - alignment length is a multiple of 3
  - codon column boundaries are preserved
- Group membership is deterministic:
  - sort by `(group_id, genome_id, cds_id)`
- Alignment jobs are group-scattered:
  - one job per CDS group or deterministic group shard
  - no monolithic whole-catalog alignment job
- Broken CDS handling is explicit:
  - groups with internal stops / frame-breaking sequences are either rejected or routed through a configured frameshift-aware mode
  - this policy must be config-driven, not implicit
- `mmseqs2`/grouping failure and aligner failure are fail-fast:
  - no Python fallback alignment or clustering path
- Column/window metrics are deterministic:
  - stable tie-breaks
  - stable windowing order
  - stable summary ordering

## Current-Boundary Assumptions
- Current primary input is the reference-side CDS catalog emitted by `cds_annotation`.
- Future compatible seam:
  - projected/sample-side CDS catalogs may be accepted later when they satisfy the same contract shape and provide stable `parent_cds_id` anchors.

## Config Surface
- `cds_nt_conservation.enabled`
- `cds_nt_conservation.grouping_mode`
  - `protein_homology_group`
  - `reference_anchor`
- `cds_nt_conservation.group_source`
  - `cds_annotation_orthogroups`
  - `cds_annotation_homology`
  - `parent_cds_id`
- `cds_nt_conservation.min_group_size`
- `cds_nt_conservation.max_group_size`
- `cds_nt_conservation.alignment_mode`
  - `peptide_backtranslate` (default)
  - `frameshift_aware_codon` (optional)
- `cds_nt_conservation.peptide_aligner`
  - default `mafft`
- `cds_nt_conservation.emit_group_alignments`
- `cds_nt_conservation.allow_frameshift_groups`
- `cds_nt_conservation.max_gap_fraction`
- `cds_nt_conservation.window_size_nt`
- `cds_nt_conservation.window_step_nt`
- `cds_nt_conservation.min_window_support_genomes`
- `cds_nt_conservation.dual_constraint_enabled`
- `cds_nt_conservation.dual_constraint_metric`
  - e.g. `nt_minus_expected_from_aa`

## Output Contracts

### `group_members.tsv`
Required columns:
- `group_id`
- `genome_id`
- `cds_id`
- `contig_id`
- `start0`
- `end0`
- `strand`
- `aa_len`
- `grouping_mode`
- `group_source`

Semantics:
- one row per CDS member of a homologous group
- deterministic sort by `(group_id, genome_id, cds_id)`

### `group_summary.tsv`
Required columns:
- `group_id`
- `group_size`
- `genomes_present_n`
- `mean_nt_identity`
- `mean_aa_identity`
- `alignment_gap_fraction`
- `median_cds_len_nt`
- `notes`

### `window_metrics.tsv`
Required columns:
- `group_id`
- `window_idx`
- `aln_start_nt`
- `aln_end_nt`
- `supporting_genomes_n`
- `mean_aa_conservation`
- `mean_nt_conservation`
- `mean_nt_entropy`
- `mean_synonymous_constraint`
- `gap_fraction`
- `dual_constraint_score` (nullable when disabled)
- `dual_constraint_flag`

### `genome_cds_conservation_windows.tsv`
Required columns:
- `group_id`
- `genome_id`
- `cds_id`
- `contig_id`
- `strand`
- `window_start0`
- `window_end0`
- `mean_aa_conservation`
- `mean_nt_conservation`
- `dual_constraint_score`
- `supporting_genomes_n`

Semantics:
- genome/projected coordinate view of aligned windows for downstream interpretation
- this is the main lab-facing CDS conservation map artifact

## Report Contract
`summary/cds_nt_conservation_report.json` must include:
- `grouping_mode`
- `group_source`
- `groups_total`
- `groups_aligned`
- `groups_skipped_small`
- `groups_skipped_large`
- `groups_failed_alignment`
- `window_size_nt`
- `window_step_nt`
- `dual_constraint_enabled`
- `alignment_mode`
- `run_id`
- `config_hash`

## Minimal First Implementation Recommendation
- First implementation should support:
  - `grouping_mode=protein_homology_group`
  - `alignment_mode=peptide_backtranslate`
  - deterministic peptide MSA with `mafft`
  - codon back-translation
  - `group_members.tsv`
  - `group_summary.tsv`
  - `window_metrics.tsv`
  - `genome_cds_conservation_windows.tsv`
- Frameshift-aware alignment and projected/sample-side anchor mode can remain follow-up work.

## Test Strategy
- Contract tests for all TSV/JSON outputs.
- Unit tests for deterministic group membership and deterministic window emission.
- Alignment tests asserting:
  - codon alignment length is a multiple of 3
  - coding orientation is preserved
  - back-translation remains consistent with peptide scaffold
- Dual-constraint tests asserting windows with strong NT conservation but weaker AA conservation are flagged.
- Gating dry-run proving the domain is fully optional and only appears when enabled.
