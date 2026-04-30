"""
License: MIT
Author: Magnus Ohle
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.genotyping.common import require_binary, run_checked, write_tsv


def _var_type(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "snp"
    if len(ref) < len(alt):
        return "ins"
    if len(ref) > len(alt):
        return "del"
    if len(ref) == len(alt) and len(ref) > 1:
        return "mnp"
    return "complex"


def _run_call_chain(
    bcftools: str,
    reference_fna: Path,
    bam_path: Path,
    out_vcf_gz: Path,
    min_baseq: int,
    min_mapq: int,
    ploidy: int,
) -> None:
    cmd_mpileup = [
        bcftools,
        "mpileup",
        "-Ou",
        "-f",
        str(reference_fna),
        "-q",
        str(int(min_mapq)),
        "-Q",
        str(int(min_baseq)),
        str(bam_path),
    ]
    cmd_call = [bcftools, "call", "-Ou", "-mv", "--ploidy", str(int(ploidy))]
    cmd_norm = [bcftools, "norm", "-Ou", "-f", str(reference_fna), "-m", "-any"]
    cmd_view = [bcftools, "view", "-Oz", "-o", str(out_vcf_gz)]

    with subprocess.Popen(
        cmd_mpileup, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    ) as p1:
        with subprocess.Popen(
            cmd_call, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        ) as p2:
            if p1.stdout is not None:
                p1.stdout.close()
            with subprocess.Popen(
                cmd_norm,
                stdin=p2.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            ) as p3:
                if p2.stdout is not None:
                    p2.stdout.close()
                with subprocess.Popen(
                    cmd_view,
                    stdin=p3.stdout,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                ) as p4:
                    if p3.stdout is not None:
                        p3.stdout.close()
                    _out4, err4 = p4.communicate()
                _out3, err3 = p3.communicate()
            _out2, err2 = p2.communicate()
        _out1, err1 = p1.communicate()

    if p1.returncode != 0:
        raise RuntimeError(
            (err1 or b"").decode("utf-8", "ignore").strip() or "bcftools mpileup failed"
        )
    if p2.returncode != 0:
        raise RuntimeError(
            (err2 or b"").decode("utf-8", "ignore").strip() or "bcftools call failed"
        )
    if p3.returncode != 0:
        raise RuntimeError(
            (err3 or b"").decode("utf-8", "ignore").strip() or "bcftools norm failed"
        )
    if p4.returncode != 0:
        raise RuntimeError(
            (err4 or b"").decode("utf-8", "ignore").strip() or "bcftools view failed"
        )


def _rename_sample_in_vcf(
    bcftools: str,
    sample_vcf: Path,
    sample_id: str,
) -> None:
    sample_map = sample_vcf.with_suffix(".samples.txt")
    reheader_vcf = sample_vcf.with_suffix(".reheader.vcf.gz")
    sample_map.write_text(f"{sample_id}\n", encoding="utf-8")
    try:
        run_checked(
            [
                bcftools,
                "reheader",
                "-s",
                str(sample_map),
                "-o",
                str(reheader_vcf),
                str(sample_vcf),
            ]
        )
        reheader_vcf.replace(sample_vcf)
        run_checked([bcftools, "index", "-f", str(sample_vcf)])
    finally:
        sample_map.unlink(missing_ok=True)
        reheader_vcf.unlink(missing_ok=True)


def call_variants_baseline(
    alignment_manifest_tsv: Path,
    reference_fna: Path,
    out_raw_vcf_gz: Path,
    out_raw_variants_tsv: Path,
    bcftools_bin: str,
    min_baseq: int,
    min_mapq: int,
    ploidy: int,
) -> None:
    bcftools = require_binary(bcftools_bin)
    manifest = pd.read_csv(alignment_manifest_tsv, sep="\t")
    if manifest.empty:
        raise ValueError("Alignment manifest is empty")
    if not reference_fna.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_fna}")

    sample_vcf_dir = out_raw_vcf_gz.parent / "sample_vcf"
    sample_vcf_dir.mkdir(parents=True, exist_ok=True)

    sample_vcfs: list[Path] = []
    rows: list[dict[str, object]] = []
    for row in manifest.itertuples(index=False):
        sample_id = str(row.sample_id)
        bam_path = Path(str(row.bam_path))
        if not bam_path.exists():
            raise FileNotFoundError(f"BAM missing for sample '{sample_id}': {bam_path}")

        sample_vcf = sample_vcf_dir / f"{sample_id}.vcf.gz"
        _run_call_chain(
            bcftools=bcftools,
            reference_fna=reference_fna,
            bam_path=bam_path,
            out_vcf_gz=sample_vcf,
            min_baseq=min_baseq,
            min_mapq=min_mapq,
            ploidy=ploidy,
        )
        _rename_sample_in_vcf(
            bcftools=bcftools,
            sample_vcf=sample_vcf,
            sample_id=sample_id,
        )
        run_checked([bcftools, "index", "-f", str(sample_vcf)])
        sample_vcfs.append(sample_vcf)

        query = run_checked(
            [
                bcftools,
                "query",
                "-f",
                r"%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t[%DP]\t[%AD]\n",
                str(sample_vcf),
            ]
        )
        for line_no, raw in enumerate(query.stdout.splitlines(), start=1):
            parts = raw.strip().split("\t")
            if len(parts) < 8:
                raise ValueError(
                    "bcftools query output malformed for "
                    f"sample '{sample_id}' at line {line_no}"
                )
            contig_id = str(parts[0])
            pos0 = int(parts[1]) - 1
            ref = str(parts[2]).upper()
            alt = str(parts[3]).upper()
            qual = None if parts[4] in {"", ".", "nan"} else float(parts[4])
            filter_raw = str(parts[5]).strip()
            if not filter_raw:
                raise ValueError(
                    "bcftools query output has empty FILTER for "
                    f"sample '{sample_id}' at line {line_no}"
                )
            dp = None if parts[6] in {"", "."} else int(parts[6])
            ad_ref = None
            ad_alt = None
            if parts[7] not in {"", "."}:
                ad_bits = str(parts[7]).split(",")
                if len(ad_bits) >= 2:
                    ad_ref = int(ad_bits[0])
                    ad_alt = int(ad_bits[1])
            af = None
            if ad_ref is not None and ad_alt is not None and (ad_ref + ad_alt) > 0:
                af = float(ad_alt / float(ad_ref + ad_alt))
            rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": int(pos0),
                    "ref": ref,
                    "alt": alt,
                    "var_type": _var_type(ref, alt),
                    "qual": qual,
                    "dp": dp,
                    "ad_ref": ad_ref,
                    "ad_alt": ad_alt,
                    "af": af,
                    "filter_raw": filter_raw,
                }
            )

    out_raw_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    if len(sample_vcfs) == 1:
        shutil.copy2(sample_vcfs[0], out_raw_vcf_gz)
    else:
        run_checked(
            [
                bcftools,
                "merge",
                "-m",
                "none",
                "-Oz",
                "-o",
                str(out_raw_vcf_gz),
                *[str(path) for path in sorted(sample_vcfs)],
            ]
        )
    run_checked([bcftools, "index", "-f", str(out_raw_vcf_gz)])

    if rows:
        out = pd.DataFrame(rows).sort_values(
            ["sample_id", "contig_id", "pos0", "ref", "alt"],
            kind="mergesort",
        )
    else:
        out = pd.DataFrame(
            columns=[
                "sample_id",
                "contig_id",
                "pos0",
                "ref",
                "alt",
                "var_type",
                "qual",
                "dp",
                "ad_ref",
                "ad_alt",
                "af",
                "filter_raw",
            ]
        )
    write_tsv(out, out_raw_variants_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    call_variants_baseline(
        alignment_manifest_tsv=Path(snakemake.input.alignment_manifest_tsv),
        reference_fna=Path(snakemake.input.reference_fna),
        out_raw_vcf_gz=Path(snakemake.output.raw_vcf_gz),
        out_raw_variants_tsv=Path(snakemake.output.raw_variants_tsv),
        bcftools_bin=str(snakemake.params.bcftools_bin),
        min_baseq=int(snakemake.params.min_baseq),
        min_mapq=int(snakemake.params.min_mapq),
        ploidy=int(snakemake.params.ploidy),
    )
