# LabRotation-2026 Pipeline DAG Walkthrough

This document describes how the non-genotyping pipeline currently works in `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026` when used as a family-guided discovery engine.

The key distinction is:
- validated peptides define the reference family
- genome ORFs are the search space
- retrieval and ranking surface new ORF hits for follow-up

This is not a closed loop that ranks the already-known candidates against themselves. The discovery spine is ORF-centric.

Source order used for this walkthrough:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/00-domains.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/01-pipeline_core.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/02-contracts.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/03-genome_ingest.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/orf_harvesting.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/dataset.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/embeddings.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/scoring.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/ranking.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/04-peptide_mapping.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/14-codon_usage.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/conservation.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/09-conservation_frameaware.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/13-evaluation_holdout.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/10-qc_validation.spec.md`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/specs/11-reporting.spec.md`

## The Main Idea

The pipeline has two different roles that should not be conflated:

1. Build a trusted peptide family reference from validated cores.
2. Search genome-wide ORF space for new ORFs that look like members of that family.

The discovery DAG is therefore:

`pipeline_core -> contracts -> genome_ingest -> orf_harvesting -> dataset -> embeddings -> scoring -> ranking`

Everything after that is follow-up analysis on selected peptides or regions:

`peptide_mapping -> conservation -> qc_validation -> reporting`

Optional branches:
- `codon_usage` supports weighted conservation nulls
- `conservation_frameaware` adds translated-frame survival and identity analysis
- `evaluation_holdout` measures retrieval quality, but it is not part of the main discovery loop
- `probe_validation` is a separate probe benchmark branch

## 0. Pipeline Core

Domain: `pipeline_core`

This is the top-level orchestrator.

What it does:
- loads `workflow/config.yaml`
- validates and normalizes config
- gates domain includes in `Snakefile`
- writes provenance outputs up front

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/provenance/run_manifest.json`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/provenance/config.normalized.yaml`

Why it matters:
- domain gating happens here, so disabled modules do not poison the DAG
- every downstream artifact is tied to one config hash and one run manifest

## 1. Contracts

Domain: `contracts`

This is the interface layer for the whole workflow.

What it defines:
- stable IDs such as `candidate_id`, `orf_id`, and `peptide_hash`
- coordinate conventions: `0`-based, half-open, strand explicit
- validators for TSV, FASTA, JSON, and SQLite artifacts

Why it matters:
- scripts are supposed to stay lean
- validation belongs here instead of being reimplemented ad hoc in each script

## 2. Genome Ingest

Domain: `genome_ingest`

This is where raw GBKs become canonical pipeline inputs.

What it does:
- parses GBKs one file at a time
- emits namespaced contig FASTA
- emits canonical contig metadata
- emits canonical CDS metadata in the same coordinate system used downstream
- records ingest success or failure per GBK

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/genomes/contigs.fna`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/genomes/contigs.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/genomes/cds.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/genomes/ingest_status.tsv`

Why it matters:
- this is the single source of truth for contig and CDS coordinates
- downstream domains should consume these outputs rather than reparsing GBK

## 3. ORF Harvesting

Domain: `orf_harvesting`

This domain builds the searchable ORF universe.

What it does:
- enumerates six-frame start-to-stop ORFs from canonical contigs
- optionally overlays CDS-backed ORFs
- emits peptide FASTA and tabular ORF metadata
- builds an SQLite ORF index
- computes peptide recurrence summaries
- emits ORF summaries and interesting ORF reports

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/orfs.faa`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/orfs.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/orf_index.sqlite`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/peptide_recurrence.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/orf_summary.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/interesting_orfs.tsv`

Why it matters:
- the search space is ORFs, not annotated CDS only
- later discovery steps score these ORFs genome by genome

## 4. Dataset

Domain: `dataset`

This domain does not produce the final discovery list. It produces the validated family reference that discovery is based on.

What it does:
- reads the validated lab core set
- matches those cores against harvested ORF peptides
- enumerates allowed N-terminal and C-terminal extensions
- emits one stable candidate table and FASTA

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/candidates/precursor_dataset.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/candidates/precursor_dataset.faa`

How to think about it:
- this is the reference family bank
- these peptides are the known or validated family members used to drive retrieval
- they are not the final ranked discoveries

## 5. Embeddings

Domain: `embeddings`

This domain embeds the validated family peptides.

What it does:
- sorts candidates deterministically
- runs the configured ESM2 model
- pools residue embeddings after masking special tokens
- handles long sequences with native in-project chunking logic
- emits tensor, aligned IDs, and metadata

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/embeddings/candidate_embeddings.pt`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/embeddings/candidate_ids.txt`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/embeddings/embeddings_meta.json`

Why it matters:
- this is the semantic reference bank used for ESM retrieval against ORFs

## 6. Scoring

Domain: `scoring`

This is the core discovery step.

The current scoring logic is ORF retrieval, not candidate ranking.

What it does:
- lists genomes from canonical contig metadata
- emits one HMM scoring job per genome when HMM retrieval is enabled
- emits one ESM retrieval job per genome when ESM retrieval is enabled
- merges per-genome shards into canonical score tables

What gets scored:
- every ORF in a genome

What the reference is:
- the validated dataset family and its derived HMM and embeddings

HMM retrieval:
- uses a provided HMM or builds one from the reference family
- scores every ORF peptide in each genome against that HMM
- emits ORF-keyed HMM statistics

ESM retrieval:
- embeds ORF peptides per genome
- compares each ORF against the reference embedding bank
- records:
  - best cosine similarity
  - best reference match ID
  - grouped Top-N mean similarity against the validated family

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/reference_profile.hmm`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/hmm_orf_scores.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/esm_orf_scores.tsv`

Why it matters:
- this is where discovery actually happens
- the question being answered is:
  - which ORFs in each genome look most like the validated family?

## 7. Ranking

Domain: `ranking`

This domain turns modality-specific ORF scores into wet-lab facing retrieval lists.

What it does:
- joins HMM and ESM ORF score tables
- ranks ORFs within each genome
- emits a per-genome ORF shortlist
- emits a second clustered view where overlapping ORFs collapse into genomic regions

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/retrieved_orfs.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/retrieved_orf_regions.tsv`

How to read the outputs:
- `retrieved_orfs.tsv`:
  - the direct ranked discovery list
  - one row per ORF
  - includes per-genome rank and retrieval metrics
- `retrieved_orf_regions.tsv`:
  - a de-duplicated regional view
  - ORFs are clustered only after scoring
  - cluster rule is coordinate overlap greater than `80%` of the shorter interval

Why it matters:
- this is the practical shortlist for downstream lab follow-up
- it surfaces new-ish family-like ORFs rather than re-ranking the known family

## 8. Peptide Mapping

Domain: `peptide_mapping`

This is a follow-up analysis branch, not the main discovery engine.

What it does:
- maps peptide sequences back into the ORF universe
- emits exact genomic occurrences and windows

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/mapping/candidate_occurrences.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/mapping/candidate_windows.fna`

Why it matters:
- this provides real coordinates for recurrence and conservation analysis
- it connects peptide-level selections back to DNA-level genomic context

Current seam:
- the discovery shortlist is ORF-centric
- mapping and conservation still operate through peptide occurrence tables
- that makes them a downstream interpretation branch rather than the primary retrieval engine

## 9. Codon Usage

Domain: `codon_usage`

This optional domain supports weighted conservation nulls.

What it does:
- builds codon usage profiles from canonical ingest and ORF/CDS-derived sources
- emits deterministic codon usage JSON

Key output:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/genomes/codon_usage.json`

Why it matters:
- weighted synonymous replacement nulls depend on this artifact

## 10. Conservation

Domain: `conservation`

This is a downstream follow-up analysis branch. It is not the retrieval engine itself.

What it does:
- selects peptides for evaluation
- uses `candidate_occurrences.tsv` to gather cross-genome occurrences
- computes recurrence and identity metrics
- computes empirical null distributions
- supports global or per-genome top-N selection breadth

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/conservation/conservation_metrics.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/conservation/conservation_frameaware_metrics.tsv`

Important current reality:
- the discovery spine is already ORF retrieval-centric
- conservation still runs as a peptide follow-up analysis layer through `peptide_mapping`
- so the retrieval shortlist and the conservation analysis are connected by a mapping seam, not yet by a fully ORF-native conservation model

That is still useful:
- retrieval says which ORFs look family-like
- mapping and conservation say how those peptide sequences recur and behave across genomes

## 11. Evaluation Holdout

Domain: `evaluation_holdout`

This is an optional benchmark harness, not part of the main discovery loop.

What it does:
- builds deterministic holdout cases
- removes the selected reference group from the ESM reference bank for that case
- searches ORFs in an oracle window or genome-wide space
- measures where the held-out target lands in the blind ranking

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/bench/holdout/holdout_cases.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/bench/holdout/esm/holdout_topk.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/bench/holdout/esm/holdout_top_hits.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/bench/holdout/esm/holdout_summary.json`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/bench/holdout/bench_compare.json`

Why it matters:
- it measures retrieval quality
- it does not produce the main discovery shortlist

## 12. QC Validation

Domain: `qc_validation`

This domain checks that the run is coherent.

What it does:
- validates contracts
- checks join consistency
- checks manifest and optional domain artifacts
- verifies retrieval outputs and benchmark outputs when enabled

Key output:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/qc/qc_report.json`

Why it matters:
- it is the main “prove the run is not lying” artifact

## 13. Reporting

Domain: `reporting`

This domain turns the ranked retrieval outputs into a human-facing summary.

What it does:
- consumes `retrieved_orfs.tsv`
- optionally joins conservation metrics
- emits summary TSV and HTML report

Key outputs:
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/reporting/report_summary.tsv`
- `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/reporting/report.html`

Why it matters:
- this is the readable end product for inspection and handoff

## The Discovery Spine In One Sentence

The pipeline builds a trusted family reference from validated peptides, searches every genome’s ORF universe against that reference with HMM and ESM retrieval, ranks the resulting ORFs per genome, then optionally maps and evaluates the selected peptides for recurrence and conservation.

## Current Output Mental Model

If you want the practical outputs to inspect first, start here:

1. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/orf_summary.tsv`
2. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/orfs/interesting_orfs.tsv`
3. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/hmm_orf_scores.tsv`
4. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/esm_orf_scores.tsv`
5. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/retrieved_orfs.tsv`
6. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/scoring/retrieved_orf_regions.tsv`

Then, if enabled, follow with:

7. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/mapping/candidate_occurrences.tsv`
8. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/conservation/conservation_metrics.tsv`
9. `/Users/magnusohle/cursorprojects/Bioinfo-labrotation/LabRotation-2026/output/qc/qc_report.json`
