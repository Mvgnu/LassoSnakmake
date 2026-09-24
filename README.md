# Lasso peptide precursor discovery

A Snakemake research workflow for finding candidate lasso-peptide precursors beyond existing gene annotations, with explicit comparisons between sequence alignment, profile HMMs and protein language model retrieval.

**Research question:** which short, overlooked open reading frames are plausible precursors, and what evidence makes them worth investigating experimentally?

Developed by Magnus Ohle during a bioinformatics lab rotation. The repository contains the workflow, domain specifications, tests and saved computational results.

## Biological motivation

Lasso peptides are ribosomally synthesized and post-translationally modified peptides (RiPPs). Their short precursor genes can be difficult to identify, even when the surrounding biosynthetic machinery is recognizable. This project starts from that asymmetry: use known precursor families and biosynthetic context to search for the missing peptide.

The workflow complements existing approaches such as [RODEO](https://doi.org/10.1038/nchembio.2319) and antiSMASH. It explores precursor recovery and candidate prioritization; it does not claim that precursor mining itself is new.

## Approach

1. **Search beyond annotations.** Enumerate six-frame ORFs in the ingested genomic regions, retaining coordinates, strand, frame and sequence identifiers.
2. **Build a reference family.** Map known lasso-peptide cores to candidate precursor ORFs in a separate reference-genome input set.
3. **Compare retrieval methods.** Score candidate ORFs with BLAST, profile HMMs and ESM2 embeddings. Optional rules evaluate leader/core cleavage hypotheses.
4. **Evaluate recovery.** Hold out reference groups and measure where their matching precursor sequences appear in the ranked search space. Report both raw-ORF and clustered-hit results.
5. **Investigate candidates.** Optional conservation and codon-shuffle analyses provide additional evidence for follow-up, rather than treating sequence similarity as proof of function.

The implementation uses modular Snakemake rules, validated data interfaces, stable identifiers, deterministic ordering and run manifests. See the [technical overview](specs.md) and [workflow walkthrough](docs/pipeline_dag_walkthrough.md).

## Saved benchmark results

The committed `scoped_output` benchmark contains **274 evaluation cases and 2,645 held-out truth entries**. These entries include candidate precursor variants and are not 2,645 independently validated peptides or discoveries.

| Retrieval method | Top-1 recovery | Top-5 recovery | Top-10 recovery |
| --- | ---: | ---: | ---: |
| BLAST | 87.1% | 98.7% | 98.8% |
| ESM2, 8M parameters | 21.4% | 47.9% | 94.1% |
| Profile HMM | 33.5% | 40.2% | 40.2% |

These are **clustered-hit** recovery rates: ORFs sharing strand, frame and stop coordinate are grouped, and recovery counts when a group contains the held-out sequence. The result files also report raw-ORF rankings.

BLAST is the strongest baseline in this benchmark. ESM recovers 14 truth entries in its top ten that BLAST misses there; BLAST recovers 138 that ESM misses. This supports examining method disagreements, not a claim that language-model retrieval generally outperforms alignment.

Inspect the results directly:

- [BLAST summary](scoped_output/bench/holdout/blast/holdout_summary.json), [ESM summary](scoped_output/bench/holdout/esm/holdout_summary.json), [HMM summary](scoped_output/bench/holdout/hmm/holdout_summary.json)
- [Per-method comparison and recovery disagreements](scoped_output/bench/holdout/bench_compare.json)
- [Saved run configuration](configs/e2e_dataset_source_full_scoped.yaml)
- [Evaluation implementation](workflow/scripts/evaluation/) and [evaluation specification](specs/13-evaluation_holdout.spec.md)

### What this benchmark establishes

It measures recovery of known-family precursor candidates within the evaluated search space. The saved configuration filters target inputs to annotated **lasso-peptide regions**. Its `genome_wide` evaluation setting searches the ingested ORF set, not unrestricted complete genomes in this run.

These results do not establish expression, peptide maturation, lasso topology or biological activity for newly ranked candidates. They also do not establish generalization to entirely new precursor families. Some specifications describe intended behavior beyond the saved implementation; the linked code and configuration should be consulted alongside the results.

## Next research question

Can AI agents combine literature, genomic neighbourhoods, sequence comparisons and evolutionary evidence to distinguish overlooked precursor candidates from search artefacts?

A useful next step would be to investigate candidates where methods disagree, check them against known systems, and produce a small, evidence-backed shortlist with explicit reasons for inclusion and rejection. The objective is a testable biological hypothesis, not simply a higher similarity score. This is a proposed extension, not an experimentally validated outcome of the current repository.

## Exploring and running the workflow

Start with [specs.md](specs.md) for the domain map, [workflow/config.yaml](workflow/config.yaml) for configuration, and [workflow/envs](workflow/envs/) for tool environments. The [Makefile](Makefile) provides development and smoke-test commands.

For a small fixture-based dry run, with Conda installed:

```bash
conda env create -f workflow/envs/core.yaml
conda activate labrotation-core
python -m snakemake -n --configfile tests/config.smoke.yaml -- all
```

The corresponding fixture QC target is:

```bash
python -m snakemake --cores 1 --configfile tests/config.smoke.yaml -- tests/tmp/smoke_output/qc/qc_report.json
```

The full research runs need external genome inputs, reference data and, for ESM, model weights and the embedding dependencies. The saved configurations contain machine-specific paths and device settings that must be adapted. **A fresh clone contains selected results, not every input needed to reproduce the full benchmark.**

## Repository guide

- [`workflow/`](workflow/): rules, scripts, schemas and tool environments
- [`specs/`](specs/): domain-level design and data contracts
- [`tests/`](tests/): fixtures and implementation tests
- [`configs/`](configs/): research-run configurations
- [`scoped_output/`](scoped_output/): saved precursor-retrieval results
- [`experimental/`](experimental/): exploratory annotation checks and embedding projections
- [`genotyping_nc_bench_output/`](genotyping_nc_bench_output/): a separate genotyping comparison; not evidence for lasso-peptide discovery

## License

[MIT](LICENSE). See [NOTICE](NOTICE) for attribution.
