# LabRotation-2026 Pipeline DAG Walkthrough

This document explains the non-genotyping portion of the `LabRotation-2026` pipeline by walking through the specs in execution order. It is intended as a readable map of what each domain does, what it consumes, what it emits, and how the pieces connect into one reproducible Snakemake DAG.

Source order used for this walkthrough:
- `specs/00-domains.md`
- `specs/01-pipeline_core.spec.md`
- `specs/02-contracts.spec.md`
- `specs/03-genome_ingest.spec.md`
- `specs/orf_harvesting.spec.md`
- `specs/04-peptide_mapping.spec.md`
- `specs/dataset.spec.md`
- `specs/embeddings.spec.md`
- `specs/scoring.spec.md`
- `specs/ranking.spec.md`
- `specs/14-codon_usage.spec.md`
- `specs/conservation.spec.md`
- `specs/09-conservation_frameaware.spec.md`
- `specs/12-probe_validation.spec.md`
- `specs/13-evaluation_holdout.spec.md`
- `specs/10-qc_validation.spec.md`
- `specs/11-reporting.spec.md`

## The Big Picture

At a high level, the pipeline does five things:

1. It normalizes the run itself: config, provenance, contracts, deterministic execution.
2. It turns genomes into a coordinate-stable search space: contigs, CDS metadata, ORFs, peptide occurrences.
3. It derives candidate peptides from known lab cores and scores them with multiple methods.
4. It ranks the candidates and optionally measures conservation significance.
5. It validates the whole run and renders a report.

The main analysis spine is:

`pipeline_core -> contracts -> genome_ingest -> orf_harvesting -> dataset -> embeddings/scoring -> ranking -> peptide_mapping -> conservation -> qc_validation -> reporting`

There are also optional side branches:
- `codon_usage` feeds weighted conservation nulls.
- `conservation_frameaware` adds a second conservation view.
- `probe_validation` is an optional positive-vs-decoy benchmark.
- `evaluation_holdout` is an optional holdout benchmark harness.

## 0. Pipeline Core

Domain: `pipeline_core`

This is the entry point that makes the rest of the DAG safe to run. It loads `config.yaml`, validates it against `workflow/config.schema.yaml`, applies defaults, and writes normalized provenance outputs before any heavy work should happen.

What it owns:
- top-level include/gating logic in the Snakefile
- normalized config
- run manifest
- environment capture

What it emits:
- `output/provenance/run_manifest.json`
- `output/provenance/config.normalized.yaml`

Why it matters:
- Every later domain assumes config has already been normalized.
- Domain inclusion is config-gated here, so disabled modules should not poison DAG resolution.
- Provenance is materialized even for partial runs, which means every downstream artifact can be tied back to one concrete config hash and tool state.

In practice, this domain answers:
- Which modules are enabled?
- Which exact config drove the run?
- Which software versions and inputs were used?

## 1. Contracts

Domain: `contracts`

This domain is the API surface of the pipeline. It does not do biological work. It defines the shape of TSV, FASTA, JSON, and SQLite artifacts plus shared conventions for IDs and coordinates.

What it owns:
- stable ID construction (`candidate_id`, `orf_id`, `peptide_hash`)
- coordinate rules (`0`-based, half-open, strand separate, frame explicit)
- validators for all key artifacts

Why it matters:
- Every domain speaks through contract outputs rather than loose script assumptions.
- This is what prevents “the file exists” from being confused with “the file is valid”.
- It is also where invariants such as contiguous ranking, p-value bounds, and manifest shape are enforced.

The rest of the DAG assumes contract-valid inputs and should stay lean rather than duplicating defensive logic that contracts already own.

## 2. Genome Ingest

Domain: `genome_ingest`

This is the first domain that turns biological input files into the pipeline’s canonical coordinate system.

What it consumes:
- input GenBank files

What it emits:
- `output/genomes/contigs.fna`
- `output/genomes/contigs.tsv`
- `output/genomes/cds.tsv`
- `output/genomes/ingest_status.tsv`

What it does:
- parses each GBK in its own job
- extracts contigs into one canonical multi-FASTA
- assigns stable namespaced contig IDs
- emits canonical CDS coordinates and metadata in forward-contig `0`-based half-open space
- records ingest status per GBK, including failures

Why the split ingest matters:
- It keeps memory bounded.
- A malformed GBK does not force the whole ingest step to be one opaque failure.
- Downstream domains can rely on `contigs.tsv` and `cds.tsv` as the single source of truth instead of reparsing GBK independently.

Scientifically, this domain establishes the reference space the rest of the pipeline uses for ORFs, DNA windows, mapping, and conservation.

## 3. ORF Harvesting

Domain: `orf_harvesting`

This domain expands the search space beyond annotated CDS. It enumerates the true six-frame ORF universe and optionally overlays canonical CDS-derived ORFs from `genome_ingest`.

What it consumes:
- `output/genomes/contigs.fna`
- `output/genomes/contigs.tsv`
- `output/genomes/cds.tsv` when CDS inclusion is enabled

What it emits:
- `output/orfs/orfs.faa`
- `output/orfs/orfs.tsv`
- `output/orfs/orf_index.sqlite`
- `output/orfs/peptide_recurrence.tsv`
- `output/orfs/orf_summary.tsv`
- `output/orfs/interesting_orfs.tsv`

What it does:
- walks all six reading frames
- emits start-to-stop ORFs within configured AA length bounds
- optionally adds CDS-backed ORFs from canonical ingest CDS rows
- hashes peptides and ORF coordinates deterministically
- builds an SQLite index for later peptide identity lookup
- summarizes recurrence across genomes

Why it matters:
- This is the point where the pipeline stops being CDS-limited.
- Later domains can search candidate peptides against a real ORF universe instead of annotated genes only.
- SQLite indexing makes exact peptide lookups practical for mapping and recurrence analysis.

## 4. Peptide Mapping

Domain: `peptide_mapping`

This domain answers the question: where does a given peptide occur in the ORF universe, and what are the exact genomic coordinates of that occurrence?

What it consumes:
- `output/orfs/orf_index.sqlite`
- `output/genomes/contigs.fna`
- peptide inputs either from dataset output or explicit query input

What it emits:
- `output/mapping/candidate_occurrences.tsv`
- `output/mapping/candidate_windows.fna`

What it does:
- takes peptide sequences
- searches the indexed ORF universe for exact AA matches
- records both the peptide core coordinates and the enclosing ORF coordinates
- emits DNA windows that can be re-fetched exactly later

Why it matters:
- Conservation works off real coordinates from this domain.
- It connects peptide-level candidates back to DNA-level genomic context.
- It also enables cross-genome recurrence analysis that is coordinate-real rather than inferred from labels.

This is the bridge from “candidate peptide” to “actual places in genomes”.

## 5. Dataset Generation

Domain: `dataset`

This domain turns known lab core peptides into a pipeline candidate set by matching them against harvested ORFs and enumerating allowed peptide conformations.

What it consumes:
- lab core input
- genome ingest outputs
- ORF harvesting outputs

What it emits:
- `output/candidates/precursor_dataset.faa`
- `output/candidates/precursor_dataset.tsv`

What it does:
- matches core AA motifs against ORF peptide sequences
- derives candidate peptides from ORF context rather than direct NT motif search
- applies explicit N-term and C-term extension rules
- computes stable `candidate_id`
- emits exact candidate-span coordinates

Important design point:
- dataset windows are peptide-derived exact spans, not extra loose genomic windows
- the dataset is built from ORFs, so the ORF universe is upstream truth here

Why it matters:
- This is the pipeline’s main candidate definition step.
- Everything downstream keys off `candidate_id`.
- It is also the place where lab knowledge is projected into genome-derived peptide space.

## 6. Embeddings

Domain: `embeddings`

This domain computes ESM2 embeddings for the candidate peptides in deterministic candidate order.

What it consumes:
- `output/candidates/precursor_dataset.faa`
- `output/candidates/precursor_dataset.tsv`

What it emits:
- `output/embeddings/candidate_embeddings.pt`
- `output/embeddings/candidate_ids.txt`
- `output/embeddings/embeddings_meta.json`

What it does:
- sorts candidates deterministically
- runs only the configured `esm2` backend
- excludes BOS/EOS/PAD from pooled residue embeddings
- handles long sequences by chunking, overlap consensus, and stitched residue averaging
- writes metadata describing the model, layer, pooling, device, and seed

Why it matters:
- This makes semantic similarity scoring reproducible instead of ad hoc.
- `candidate_ids.txt` is the explicit alignment contract between tensor rows and candidate IDs.
- The long-sequence utility keeps the embedding path inside the project rather than depending on external workbench logic.

## 7. Scoring

Domain: `scoring`

This domain computes one or more independent score tables over the candidate set.

What it consumes:
- dataset TSV/FASTA
- embeddings outputs when ESM scoring is enabled
- ORF outputs when ESM retrieval mode is enabled
- HMM inputs, either provided or built in-DAG
- optional rules profile configuration

What it emits:
- `output/scoring/candidate_profile.hmm` when profile build mode is used
- `output/scoring/hmm_scores.tsv`
- `output/scoring/rules_scores.tsv`
- `output/scoring/esm_scores.tsv`
- `output/scoring/esm_retrieval_top_hits.tsv`

What it does:
- HMM branch:
  - optionally builds a candidate HMM profile from dataset peptides or external FASTA
  - runs deterministic single-thread `hmmsearch`
- Rules branch:
  - applies a deterministic, profile-driven rule system
- ESM branch:
  - either compares candidates to a reference bank
  - or performs ORF-universe retrieval and derives scores from the top hits

Why it matters:
- Scoring is modular. Ranking can tolerate missing score tables if a scoring branch is disabled.
- Each branch produces a `candidate_id`-keyed contract table, so join logic later stays explicit.
- The ORF retrieval mode is the branch that connects semantic similarity back to the harvested ORF universe.

## 8. Ranking

Domain: `ranking`

This domain joins the candidate set with whichever scoring tables exist and produces a deterministic ordered list.

What it consumes:
- `output/candidates/precursor_dataset.tsv`
- optional scoring outputs

What it emits:
- `output/scoring/ranked_candidates.tsv`

What it does:
- left-joins available score tables on `candidate_id`
- applies configured weights and thresholds
- computes a composite score when enabled
- sorts deterministically with `candidate_id` as the final tie-break
- assigns contiguous `candidate_rank`

Why it matters:
- This is the transition from raw feature tables to a final candidate ordering.
- Conservation and reporting depend on this ordering unless configured to use ESM scores directly.

## 9. Codon Usage

Domain: `codon_usage`

This is an optional support domain for weighted conservation nulls.

What it consumes:
- ingest CDS metadata when basis is `cds`
- ORF output when basis is `six_frame_highconf`
- contig metadata

What it emits:
- `output/genomes/codon_usage.json`

What it does:
- builds codon usage probability profiles for the configured genetic table
- records the explicit basis, scope, and pseudocount used
- can produce per-genome profiles or one global profile

Why it matters:
- Weighted synonymous nulls in conservation depend on this artifact.
- Keeping codon usage as its own domain makes the null model explicit rather than silently baked into conservation code.

## 10. Conservation

Domain: `conservation`

This domain tests whether top candidates recur and remain conserved across genomes more than expected under explicit null models.

What it consumes:
- ranked candidates or ESM scores, depending on `conservation.candidate_source`
- peptide mapping occurrences
- contig FASTA
- codon usage artifact when weighted null mode is selected

What it emits:
- `output/conservation/conservation_metrics.tsv`
- optionally `output/conservation/conservation_frameaware_metrics.tsv`

What it does:
- selects the candidate set to analyze
- gathers all mapped genomic occurrences for each candidate
- computes observed recurrence and identity metrics
- builds an empirical null distribution by codon shuffling
- emits p-values and z-scores

The main null choices are:
- `within_aa_permutation`: preserve per-AA codon multiset
- `synonymous_replacement`: allow any synonymous codon
- `weighted_synonymous_replacement`: use codon-usage-weighted synonymous choices

Why it matters:
- This is where the pipeline moves from “retrieved candidate” to “how surprising is this pattern across genomes?”
- It is explicitly DNA-coordinate driven, not mocked from labels or toy sequences.

## 11. Conservation Frame-Aware

Domain: `conservation_frameaware`

This is an optional second conservation analysis that works in translated frame space instead of only the main DNA-window metric.

What it consumes:
- ranked candidates or ESM scores
- peptide mapping occurrences
- contig FASTA
- codon usage when weighted mode is enabled

What it emits:
- `output/conservation/conservation_frameaware_metrics.tsv`

What it does:
- translates mapped occurrence DNA in the occurrence frame
- measures survival as the fraction of occurrences without internal stop codons
- measures translated identity across surviving peptides
- compares observed behavior against frame-aware nulls

Why it matters:
- It gives a more explicit answer to whether a candidate remains coherent as a peptide in the translated frame.
- The `frame_agnostic_other_frames` basis is especially useful when there is no canonical CDS anchor and a non-degenerate null is needed.

This branch is intentionally separate so the main conservation output stays stable and interpretable.

## 12. Probe Validation

Domain: `probe_validation`

This is an optional benchmark branch that asks whether positives are separable from random ORF decoys under the chosen embedding backend.

What it consumes:
- ORF universe
- positives either from dataset output or external FASTA

What it emits:
- `output/probe/stochastic_probe_scores.tsv`
- `output/probe/stochastic_probe_summary.json`

What it does:
- samples ORF decoys deterministically
- embeds positives and decoys
- measures best-match and Top-N similarity separation

Why it matters:
- It is a model-quality sanity check rather than a production analysis step.
- It helps answer whether the embedding space is doing useful work at all before it is trusted in ranking.

## 13. Evaluation Holdout

Domain: `evaluation_holdout`

This is the optional deterministic benchmarking harness for leave-one-accession-out retrieval quality.

What it consumes:
- validated precursor truth input
- canonical ingest outputs
- ORF outputs
- run manifest

What it emits:
- `output/bench/holdout/holdout_cases.tsv`
- `output/bench/holdout/esm/holdout_topk.tsv`
- `output/bench/holdout/esm/holdout_top_hits.tsv`
- `output/bench/holdout/esm/holdout_summary.json`
- `output/bench/holdout/bench_compare.json`

What it does:
- builds explicit benchmark cases from loci and validated accessions
- holds out one accession at a time
- embeds the validated reference bank once, removes the held-out accession per case, and scores ORFs by ESM cosine similarity in an oracle-window or genome-wide search space
- records top-hit rows and Top-K success summaries

Why it matters:
- It separates model evaluation from production ranking.
- `holdout_cases.tsv` makes the benchmark itself reproducible and shardable.
- It is the place to ask “can the system recover known validated peptides from the ORF universe under controlled holdout?”

## 14. QC Validation

Domain: `qc_validation`

This domain is the pipeline-wide consistency check. It proves the outputs are structurally coherent across domain boundaries.

What it consumes:
- dataset
- ranking
- optional scoring outputs
- optional mapping, conservation, codon usage, probe, and holdout outputs
- optional genotyping outputs, though those are outside the scope of this document

What it emits:
- `output/qc/qc_report.json`

What it does:
- checks key uniqueness
- checks join integrity
- checks tensor/ID alignment for embeddings
- checks mapping coverage for top-ranked candidates
- checks conservation candidate-source consistency
- checks benchmark and optional-domain contracts

Why it matters:
- This is the “the pipeline is not lying” step.
- Passing domain-local scripts is not enough; this step validates that the domains agree with each other.

## 15. Reporting

Domain: `reporting`

This is the final pure-consumer domain that turns machine outputs into a human-readable bundle.

What it consumes:
- ranked candidates
- optional conservation output
- optional QC report

What it emits:
- `output/reporting/report_summary.tsv`
- `output/reporting/report.html`

What it does:
- merges ranked and optional conservation columns
- preserves ranked order
- renders an HTML report with run summary and QC status

Why it matters:
- This is the easiest entry point for inspecting one run without reopening all intermediate TSVs.
- Because it is pure consumer logic, it should not invent biology or alter interpretation upstream.

## How The Main DAG Reads In Practice

If you ignore optional benchmarking and validation branches, the practical analysis flow is:

1. `pipeline_core` validates config and writes provenance.
2. `contracts` define the artifact language every domain must speak.
3. `genome_ingest` turns GBKs into canonical contigs and CDS metadata.
4. `orf_harvesting` builds the searchable six-frame ORF universe.
5. `dataset` derives candidate peptides by matching lab cores onto ORFs.
6. `embeddings` and `scoring` compute candidate features and retrieval signals.
7. `ranking` produces the ordered candidate list.
8. `peptide_mapping` links candidates back onto genomic ORF coordinates.
9. `conservation` optionally tests whether recurrence and identity exceed null expectations.
10. `qc_validation` checks that all those joins and artifacts remain coherent.
11. `reporting` packages the run into a human-readable summary.

## Optional Branches And Their Role

The optional branches are not random add-ons; each answers a separate question:

- `codon_usage`: what organism-level codon preference should weighted nulls preserve?
- `conservation_frameaware`: does the translated peptide remain coherent in frame-aware terms?
- `probe_validation`: does the embedding space separate positives from decoys at all?
- `evaluation_holdout`: can known validated examples be recovered under explicit holdout?

These branches are kept separate so the main production DAG remains understandable and so benchmark logic does not silently contaminate analysis logic.

## Reading Outputs In Order

If you are inspecting one run by hand, the most useful order is usually:

1. `output/provenance/run_manifest.json`
2. `output/genomes/contigs.tsv`
3. `output/orfs/orf_summary.tsv`
4. `output/candidates/precursor_dataset.tsv`
5. `output/scoring/*.tsv`
6. `output/scoring/ranked_candidates.tsv`
7. `output/mapping/candidate_occurrences.tsv`
8. `output/conservation/conservation_metrics.tsv`
9. `output/qc/qc_report.json`
10. `output/reporting/report.html`

That path mirrors the actual logic of the DAG from “what exactly ran?” to “what candidates came out?” to “how much should I trust them?”.
