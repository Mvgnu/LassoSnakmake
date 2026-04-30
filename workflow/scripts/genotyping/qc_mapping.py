"""
License: MIT
Author: Magnus Ohle
"""

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_genotyping_coverage_summary_tsv,
    validate_genotyping_mapping_qc_tsv,
)
from workflow.scripts.genotyping.common import (
    require_binary,
    run_checked,
    sha256_file,
    write_tsv,
)

TOTAL_RE = re.compile(r"^\s*([0-9]+)\s+\+\s+[0-9]+\s+in total")
MAPPED_RE = re.compile(r"^\s*([0-9]+)\s+\+\s+[0-9]+\s+mapped")
PROPER_RE = re.compile(r"^\s*([0-9]+)\s+\+\s+[0-9]+\s+properly paired")


def _parse_flagstat(text: str) -> tuple[int, int, int]:
    total = mapped = proper = 0
    found_total = False
    found_mapped = False
    for raw in text.splitlines():
        line = raw.strip()
        match = TOTAL_RE.match(line)
        if match:
            total = int(match.group(1))
            found_total = True
            continue
        match = MAPPED_RE.match(line)
        if match:
            mapped = int(match.group(1))
            found_mapped = True
            continue
        match = PROPER_RE.match(line)
        if match:
            proper = int(match.group(1))
    if not found_total:
        raise ValueError("samtools flagstat output missing total-read line")
    if not found_mapped:
        raise ValueError("samtools flagstat output missing mapped-read line")
    return total, mapped, proper


def qc_mapping(
    alignment_manifest_tsv: Path,
    reference_fna: Path,
    out_mapping_qc_tsv: Path,
    out_coverage_summary_tsv: Path,
    out_depth_by_pos_tsv_gz: Path,
    samtools_bin: str,
) -> None:
    samtools = require_binary(samtools_bin)
    manifest = pd.read_csv(alignment_manifest_tsv, sep="\t")
    if manifest.empty:
        raise ValueError("Alignment manifest is empty")
    contig_lengths = {
        record.id: len(record.seq)
        for record in SeqIO.parse(str(reference_fna), "fasta")
    }
    if not contig_lengths:
        raise ValueError("Reference FASTA contains no contigs")

    reference_id = sha256_file(reference_fna)
    coverage_rows: list[dict[str, object]] = []
    mapping_rows: list[dict[str, object]] = []

    out_depth_by_pos_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_depth_by_pos_tsv_gz, "wt", encoding="utf-8") as depth_handle:
        depth_handle.write("sample_id\tcontig_id\tpos0\tdepth\n")
        for row in manifest.itertuples(index=False):
            sample_id = str(row.sample_id)
            bam_path = Path(str(row.bam_path))
            mapper = str(row.mapper)
            if not bam_path.exists():
                raise FileNotFoundError(
                    f"BAM file missing for sample '{sample_id}': {bam_path}"
                )

            flagstat = run_checked([samtools, "flagstat", str(bam_path)])
            total_reads, mapped_reads, properly_paired = _parse_flagstat(
                flagstat.stdout
            )

            depth_cmd = run_checked([samtools, "depth", "-aa", str(bam_path)])
            depth_by_contig: dict[str, np.ndarray] = {}
            for line_no, line in enumerate(depth_cmd.stdout.splitlines(), start=1):
                parts = line.strip().split("\t")
                if len(parts) != 3:
                    raise ValueError(
                        f"samtools depth output malformed at line {line_no} for sample '{sample_id}'"
                    )
                contig_id = str(parts[0])
                pos1 = int(parts[1])
                depth = int(parts[2])
                if contig_id not in contig_lengths:
                    raise ValueError(
                        f"samtools depth output reported unknown contig '{contig_id}' for sample '{sample_id}'"
                    )
                if contig_id not in depth_by_contig:
                    depth_by_contig[contig_id] = np.zeros(
                        (int(contig_lengths[contig_id]),), dtype=np.int32
                    )
                idx = pos1 - 1
                if 0 <= idx < depth_by_contig[contig_id].shape[0]:
                    depth_by_contig[contig_id][idx] = depth
                    depth_handle.write(f"{sample_id}\t{contig_id}\t{idx}\t{depth}\n")

            all_depths: list[np.ndarray] = []
            for contig_id in sorted(contig_lengths.keys()):
                arr = depth_by_contig.get(contig_id)
                if arr is None:
                    arr = np.zeros((int(contig_lengths[contig_id]),), dtype=np.int32)
                all_depths.append(arr)
                coverage_rows.append(
                    {
                        "sample_id": sample_id,
                        "contig_id": contig_id,
                        "contig_len_nt": int(arr.shape[0]),
                        "mean_depth": float(np.mean(arr)) if arr.size else 0.0,
                        "median_depth": float(np.median(arr)) if arr.size else 0.0,
                        "breadth_1x": float(np.mean(arr >= 1)) if arr.size else 0.0,
                        "breadth_10x": float(np.mean(arr >= 10)) if arr.size else 0.0,
                    }
                )

            flat = (
                np.concatenate(all_depths)
                if all_depths
                else np.zeros((0,), dtype=np.int32)
            )
            mapping_rows.append(
                {
                    "sample_id": sample_id,
                    "total_reads": int(total_reads),
                    "mapped_reads": int(mapped_reads),
                    "mapping_rate": float(mapped_reads / total_reads)
                    if total_reads > 0
                    else 0.0,
                    "properly_paired_rate": float(properly_paired / total_reads)
                    if total_reads > 0
                    else 0.0,
                    "duplicate_rate": None,
                    "mean_depth": float(np.mean(flat)) if flat.size else 0.0,
                    "median_depth": float(np.median(flat)) if flat.size else 0.0,
                    "breadth_1x": float(np.mean(flat >= 1)) if flat.size else 0.0,
                    "breadth_10x": float(np.mean(flat >= 10)) if flat.size else 0.0,
                    "toolchain": f"{mapper}+samtools",
                    "reference_id": reference_id,
                }
            )

    mapping_qc = pd.DataFrame(mapping_rows).sort_values(["sample_id"], kind="mergesort")
    coverage_summary = pd.DataFrame(coverage_rows).sort_values(
        ["sample_id", "contig_id"],
        kind="mergesort",
    )

    validate_genotyping_mapping_qc_tsv(mapping_qc)
    validate_genotyping_coverage_summary_tsv(coverage_summary)
    write_tsv(mapping_qc, out_mapping_qc_tsv)
    write_tsv(coverage_summary, out_coverage_summary_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    qc_mapping(
        alignment_manifest_tsv=Path(snakemake.input.alignment_manifest_tsv),
        reference_fna=Path(snakemake.input.reference_fna),
        out_mapping_qc_tsv=Path(snakemake.output.mapping_qc_tsv),
        out_coverage_summary_tsv=Path(snakemake.output.coverage_summary_tsv),
        out_depth_by_pos_tsv_gz=Path(snakemake.output.depth_by_pos_tsv),
        samtools_bin=str(snakemake.params.samtools_bin),
    )
