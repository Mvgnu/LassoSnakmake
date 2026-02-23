# Work Package 1: Pipeline Fundamentals with Snakemake

## Overview

Modern bioinformatics relies heavily on workflow management systems (WMS) to ensure:
- Reproducibility
- Scalability
- Transparent data provenance
- Modular pipeline design
- HPC / cluster compatibility

Two dominant workflow systems in computational biology are:
- [Snakemake](https://snakemake.github.io/)
- [Nextflow](https://www.nextflow.io/)

Understanding these systems is essential for deploying and maintaining complex frameworks such as [Nextstrain](https://nextstrain.org/). This work package introduces both systems conceptually and then focuses on implementing a minimal but fully functional Snakemake pipeline. As Nextstrain uses Snakemake internally for many pathogen builds, understanding rule-based dependency resolution is critical. Snakemake integrates seamlessly with Python, matching your skill set.

## Work Package Goal

> This work package focuses on building a standalone Snakemake workflow, independent of Nextstrain for now.

### Objective

Design and implement a minimal reproducible Snakemake project that:
- Contains two consecutive programs.
- Has clearly defined input/output dependencies.
- Automatically resolves execution order.
- Produces reproducible outputs.

### Constraint

A simple 'Hello world!' pipeline would be a bit too trivial. Instead, I want you to select two  (bioinformatics) programs/tools of your choice that can be chained together. For example, data filtering on a FASTA/FASTQ file and subsequent summary statistics generation. The key is to have a clear input/output relationship between the two steps. You do not have to implement I/O parsing yourself; [Biopython](https://biopython.org/) can be used for that if needed.

Explain:
- Why you chose these tools.
- What file (formats) connect them.
- Why the dependencies are logically correct in the context of a Snakemake workflow.

### Learning Objectives

After completion, you should be able to:
- Explain DAG-based workflow resolution.
- Write basic Snakemake rules.
- Understand file-based dependency logic.
- Execute workflows reproducibly.
- (Debug missing-input and cyclic dependency errors).
- (Generate execution graphs).

> Start by reading a bit about workflow management systems in bioinformatics, then dive into the Snakemake documentation and tutorials. Once you have a good grasp of the concepts, design your pipeline and implement it in a Snakemake `Snakefile`. Test it with some sample data to ensure it runs correctly and produces the expected outputs.

## 1. Workflow Management Systems in Bioinformatics

### 1.1 Snakemake

Snakemake is a Python-based workflow management system inspired by GNU Make.

#### Core Concepts

- Rules describe how to create output files from input files.
- The workflow is defined as a Directed Acyclic Graph (DAG).
- Dependencies are inferred automatically from input/output definitions.

#### Official Documentation & Tutorials

- Official docs: https://snakemake.readthedocs.io
- Tutorial: https://snakemake.readthedocs.io/en/stable/tutorial/tutorial.html
- Snakemake paper:

> Köster & Rahmann (2012) – Bioinformatics 28(19):2520–2522

### 1.2 Nextflow

Nextflow is a Groovy-based workflow management system designed for scalable and container-native data processing.

#### Core Concepts
- Channel-based dataflow programming model
- Strong container integration (Docker, Singularity)
- Cloud-native execution (AWS, GCP, Azure)
- Strong HPC support

#### Official Documentation & Tutorials
- Official docs: https://www.nextflow.io/docs/latest/
- Training: https://training.nextflow.io
- Nextflow paper:

> Di Tommaso et al. (2017) – Nature Biotechnology 35:316–319

## 2. Building a Minimal Snakemake Pipeline

### 2.1 Repository Structure

Before actually writing the Snakemake rules, it's important to set up a clean and organized project structure. This will help you manage your files and dependencies effectively. A common structure for a Snakemake project may look like this:

```
snakemake-basic-project/
│
├── Snakefile
├── config.yaml
├── data/
├── results/
├── logs/
├── envs/               # optional (conda environments)
└── README.md
```

Feel free to adjust this structure based on your specific needs, but the key is to keep your input data, output results, and configuration files organized.

### 2.2 Outline of Implementation Steps

#### Install Snakemake

You can install Snakemake using pip or conda. For example, using conda:

```bash
conda create -n snakemake-env -c bioconda -c conda-forge snakemake
conda activate snakemake-env
```

Validate the installation:

```bash
snakemake --version
```

#### Define Rule `all`

The Snakemake workflow starts with a special rule called `all`, which specifies the final output files that the workflow should produce. This rule serves as the entry point for Snakemake to determine which rules need to be executed. I.e., the executive DAG resolution starts from the bottom up, so the `all` rule is the top-level target that depends on all the final outputs of your workflow.

```python
rule all:
	input:
		"results/summary.txt"
```

#### Define Rule 1: `program_1`

This rule will represent the first step in your pipeline. For example, if you are working with FASTQ files, this could be a quality filtering step using a tool like `fastp`. The input would be the raw FASTQ file, and the output would be a filtered FASTQ file.

```python
rule program_1:
	input:
		"data/raw_reads.fastq"
	output:
		"results/filtered_reads.fastq"
	shell:
		"fastp -i {input} -o {output}"
```

#### Define Rule 2: `program_2`

This rule will represent the second step in your pipeline, which depends on the output of `program_1`. For example, this could be a summary statistics generation step using a tool like `seqkit`. The input would be the filtered FASTQ file from `program_1`, and the output would be a summary text file.

```python
rule program_2:
	input:
		"results/filtered_reads.fastq"
	output:
		"results/summary.txt"
	shell:
		"seqkit stats {input} > {output}"
```

#### Dry Run the Workflow and Generate DAG

To check if your workflow is set up correctly, you can perform a dry run. This will show you the commands that would be executed without actually running them:

```bash
snakemake -n
```

You can also visualize the DAG of your workflow to see the dependencies between rules:

```bash
snakemake --dag | dot -Tpng > dag.png
```
