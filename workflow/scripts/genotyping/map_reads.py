"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_genotyping_samples_tsv
from workflow.scripts.genotyping.common import (
    require_binary,
    run_checked,
    run_pipe,
    write_tsv,
)


def _ensure_bwa_index(reference_fna: Path, bwa_bin: str) -> None:
    expected = [
        reference_fna.with_suffix(reference_fna.suffix + ".amb"),
        reference_fna.with_suffix(reference_fna.suffix + ".ann"),
        reference_fna.with_suffix(reference_fna.suffix + ".bwt"),
        reference_fna.with_suffix(reference_fna.suffix + ".pac"),
        reference_fna.with_suffix(reference_fna.suffix + ".sa"),
    ]
    if all(path.exists() for path in expected):
        return
    run_checked([bwa_bin, "index", str(reference_fna)])


def _ensure_bowtie2_index(
    reference_fna: Path, bowtie2_build_bin: str, prefix: Path
) -> None:
    expected = [
        prefix.with_name(prefix.name + f".{idx}.bt2")
        for idx in [1, 2, 3, 4, "rev.1", "rev.2"]
    ]
    if all(path.exists() for path in expected):
        return
    prefix.parent.mkdir(parents=True, exist_ok=True)
    run_checked([bowtie2_build_bin, str(reference_fna), str(prefix)])


def map_reads(
    filtered_tsv: Path,
    reference_fna: Path,
    out_manifest_tsv: Path,
    mapper: str,
    threads: int,
    bwa_bin: str,
    bowtie2_bin: str,
    bowtie2_build_bin: str,
    samtools_bin: str,
) -> None:
    samples = pd.read_csv(filtered_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])
    if not reference_fna.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_fna}")

    mapper_norm = str(mapper).lower()
    samtools = require_binary(samtools_bin)

    bwa = None
    bowtie2 = None
    index_prefix = out_manifest_tsv.parent / "index" / "reference"
    if mapper_norm == "bwa":
        bwa = require_binary(bwa_bin)
        _ensure_bwa_index(reference_fna, bwa)
    elif mapper_norm == "bowtie2":
        bowtie2 = require_binary(bowtie2_bin)
        bowtie2_build = require_binary(bowtie2_build_bin)
        _ensure_bowtie2_index(reference_fna, bowtie2_build, index_prefix)
    else:
        raise ValueError(f"Unsupported mapper '{mapper}'")

    out_dir = out_manifest_tsv.parent / "bam"
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, object]] = []

    for row in samples.itertuples(index=False):
        sample_id = str(row.sample_id)
        r1 = str(row.fastq_r1)
        r2 = str(row.fastq_r2)
        bam_path = out_dir / f"{sample_id}.sorted.bam"
        bai_path = out_dir / f"{sample_id}.sorted.bam.bai"

        if mapper_norm == "bwa":
            if bwa is None:
                raise RuntimeError("Internal error: BWA mapper not initialized")
            align_cmd = [
                bwa,
                "mem",
                "-t",
                str(max(1, int(threads))),
                str(reference_fna),
                r1,
                r2,
            ]
        else:
            if bowtie2 is None:
                raise RuntimeError("Internal error: Bowtie2 mapper not initialized")
            align_cmd = [
                bowtie2,
                "-x",
                str(index_prefix),
                "-1",
                r1,
                "-2",
                r2,
                "-p",
                str(max(1, int(threads))),
            ]

        sort_cmd = [
            samtools,
            "sort",
            "-@",
            str(max(1, int(threads))),
            "-o",
            str(bam_path),
            "-",
        ]
        run_pipe(align_cmd, sort_cmd)
        run_checked([samtools, "index", str(bam_path)])

        manifest_rows.append(
            {
                "sample_id": sample_id,
                "bam_path": str(bam_path),
                "bai_path": str(bai_path),
                "mapper": mapper_norm,
                "reference_fna": str(reference_fna),
            }
        )

    manifest = pd.DataFrame(manifest_rows).sort_values(["sample_id"], kind="mergesort")
    write_tsv(manifest, out_manifest_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    map_reads(
        filtered_tsv=Path(snakemake.input.filtered_tsv),
        reference_fna=Path(snakemake.input.reference_fna),
        out_manifest_tsv=Path(snakemake.output.alignment_manifest_tsv),
        mapper=str(snakemake.params.mapper),
        threads=int(snakemake.params.threads),
        bwa_bin=str(snakemake.params.bwa_bin),
        bowtie2_bin=str(snakemake.params.bowtie2_bin),
        bowtie2_build_bin=str(snakemake.params.bowtie2_build_bin),
        samtools_bin=str(snakemake.params.samtools_bin),
    )
