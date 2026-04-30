"""
License: MIT
Author: Magnus Ohle
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_genotyping_samples_tsv
from workflow.scripts.genotyping.common import require_binary, run_checked


def build_baseline_consensus(
    raw_vcf_gz: Path,
    reference_fna: Path,
    samples_tsv: Path,
    out_consensus_fna: Path,
    out_consensus_chain: Path,
    bcftools_bin: str,
    iupac_enabled: bool,
) -> None:
    bcftools = require_binary(bcftools_bin)
    if not raw_vcf_gz.exists():
        raise FileNotFoundError(f"Baseline raw VCF missing: {raw_vcf_gz}")
    if not reference_fna.exists():
        raise FileNotFoundError(f"Reference FASTA missing: {reference_fna}")

    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])
    sample_ids = sorted(samples["sample_id"].astype(str).tolist())

    query_samples = run_checked([bcftools, "query", "-l", str(raw_vcf_gz)])
    vcf_samples = {
        line.strip() for line in query_samples.stdout.splitlines() if line.strip()
    }
    missing = [sample_id for sample_id in sample_ids if sample_id not in vcf_samples]
    if missing:
        raise ValueError(f"Baseline raw VCF is missing sample columns: {missing}")

    out_consensus_fna.parent.mkdir(parents=True, exist_ok=True)
    out_consensus_chain.parent.mkdir(parents=True, exist_ok=True)

    records: list[SeqRecord] = []
    chain_lines: list[str] = []
    with tempfile.TemporaryDirectory(prefix="baseline_consensus_") as tmpdir:
        tmp = Path(tmpdir)
        for sample_id in sample_ids:
            sample_vcf = tmp / f"{sample_id}.vcf.gz"
            sample_chain = tmp / f"{sample_id}.chain"
            sample_fasta = tmp / f"{sample_id}.fna"

            run_checked(
                [
                    bcftools,
                    "view",
                    "-s",
                    sample_id,
                    "-Oz",
                    "-o",
                    str(sample_vcf),
                    str(raw_vcf_gz),
                ]
            )
            run_checked([bcftools, "index", "-f", str(sample_vcf)])

            cmd = [
                bcftools,
                "consensus",
                "-f",
                str(reference_fna),
                "-s",
                sample_id,
                "-c",
                str(sample_chain),
            ]
            if bool(iupac_enabled):
                cmd.append("--iupac-codes")
            cmd.append(str(sample_vcf))

            result = subprocess.run(cmd, check=True, text=True, capture_output=True)
            sample_fasta.write_text(result.stdout, encoding="utf-8")

            for record in SeqIO.parse(str(sample_fasta), "fasta"):
                output_id = f"{sample_id}::{record.id}"
                records.append(
                    SeqRecord(
                        record.seq,
                        id=output_id,
                        description=f"genome_id={sample_id}",
                    )
                )

            chain_text = sample_chain.read_text(encoding="utf-8")
            chain_lines.append(f"# sample_id={sample_id}")
            chain_lines.extend(chain_text.rstrip("\n").splitlines())

    records = sorted(records, key=lambda rec: rec.id)
    with out_consensus_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(records, handle, "fasta")
    out_consensus_chain.write_text("\n".join(chain_lines) + "\n", encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    build_baseline_consensus(
        raw_vcf_gz=Path(snakemake.input.raw_vcf_gz),
        reference_fna=Path(snakemake.input.reference_fna),
        samples_tsv=Path(snakemake.input.samples_tsv),
        out_consensus_fna=Path(snakemake.output.consensus_fna),
        out_consensus_chain=Path(snakemake.output.consensus_chain),
        bcftools_bin=str(snakemake.params.bcftools_bin),
        iupac_enabled=bool(snakemake.params.iupac_enabled),
    )
