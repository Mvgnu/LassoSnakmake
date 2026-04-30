"""
License: MIT
Author: Magnus Ohle
"""

import gzip
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_genotyping_pileup_by_pos_tsv,
    validate_genotyping_pileup_summary_tsv,
)
from workflow.scripts.genotyping.common import require_binary, run_checked, write_tsv

BaseCounts = dict[str, int]


def _new_base_counts() -> BaseCounts:
    return {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}


def _parse_pileup_bases(
    read_bases: str, ref_base: str
) -> tuple[BaseCounts, int, int, str | None, int | None]:
    ref_nt = str(ref_base).strip().upper()
    if ref_nt not in {"A", "C", "G", "T", "N"}:
        raise ValueError(f"Unsupported ref base in pileup: '{ref_base}'")

    counts = _new_base_counts()
    del_count = 0
    ins_count = 0
    ins_counter: Counter[str] = Counter()

    i = 0
    n = len(read_bases)
    while i < n:
        token = read_bases[i]
        if token == "^":
            if i + 1 >= n:
                raise ValueError("Malformed pileup read bases: dangling '^' at end")
            i += 2
            continue
        if token == "$":
            i += 1
            continue
        if token in {".", ","}:
            counts[ref_nt] += 1
            i += 1
            continue
        if token in {"A", "C", "G", "T", "N", "a", "c", "g", "t", "n"}:
            counts[token.upper()] += 1
            i += 1
            continue
        if token == "*":
            del_count += 1
            i += 1
            continue
        if token in {"+", "-"}:
            sign = token
            i += 1
            if i >= n or not read_bases[i].isdigit():
                raise ValueError("Malformed pileup indel: missing length after +/-")
            j = i
            while j < n and read_bases[j].isdigit():
                j += 1
            indel_len = int(read_bases[i:j])
            if indel_len <= 0:
                raise ValueError("Malformed pileup indel: non-positive length")
            end = j + indel_len
            if end > n:
                raise ValueError(
                    "Malformed pileup indel: sequence extends past read_bases"
                )
            indel_seq = read_bases[j:end].upper()
            if sign == "+":
                ins_count += 1
                ins_counter[indel_seq] += 1
            else:
                del_count += 1
            i = end
            continue
        raise ValueError(f"Malformed pileup token '{token}' in read_bases")

    ins_top_seq: str | None = None
    ins_top_count: int | None = None
    if ins_counter:
        ranked = sorted(ins_counter.items(), key=lambda item: (-item[1], item[0]))
        ins_top_seq = ranked[0][0]
        ins_top_count = int(ranked[0][1])

    return counts, int(del_count), int(ins_count), ins_top_seq, ins_top_count


def build_pileup_evidence(
    alignment_manifest_tsv: Path,
    reference_fna: Path,
    out_pileup_by_pos_tsv_gz: Path,
    out_pileup_summary_tsv: Path,
    samtools_bin: str,
    min_baseq: int,
    min_mapq: int,
) -> None:
    samtools = require_binary(samtools_bin)
    manifest = pd.read_csv(alignment_manifest_tsv, sep="\t")
    if manifest.empty:
        raise ValueError("Alignment manifest is empty")
    if not reference_fna.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_fna}")

    rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []

    for entry in manifest.itertuples(index=False):
        sample_id = str(entry.sample_id)
        bam_path = Path(str(entry.bam_path))
        if not bam_path.exists():
            raise FileNotFoundError(f"BAM missing for sample '{sample_id}': {bam_path}")

        mpileup = run_checked(
            [
                samtools,
                "mpileup",
                "-aa",
                "-A",
                "-q",
                str(int(min_mapq)),
                "-Q",
                str(int(min_baseq)),
                "-f",
                str(reference_fna),
                str(bam_path),
            ]
        )

        sample_positions = 0
        dp_sum = 0
        ins_sum = 0
        del_sum = 0

        for line_no, line in enumerate(mpileup.stdout.splitlines(), start=1):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                raise ValueError(
                    "samtools mpileup output malformed for "
                    f"sample '{sample_id}' at line {line_no}"
                )
            contig_id = str(parts[0])
            pos1 = int(parts[1])
            pos0 = int(pos1 - 1)
            ref_base = str(parts[2]).upper()
            dp = int(parts[3])
            read_bases = str(parts[4])

            counts, del_count, ins_count, ins_top_seq, ins_top_count = (
                _parse_pileup_bases(read_bases, ref_base)
            )

            rows.append(
                {
                    "sample_id": sample_id,
                    "contig_id": contig_id,
                    "pos0": pos0,
                    "ref_base": ref_base,
                    "dp": dp,
                    "a": int(counts["A"]),
                    "c": int(counts["C"]),
                    "g": int(counts["G"]),
                    "t": int(counts["T"]),
                    "n": int(counts["N"]),
                    "del": int(del_count),
                    "ins": int(ins_count),
                    "ins_top_seq": ins_top_seq,
                    "ins_top_count": ins_top_count,
                }
            )
            sample_positions += 1
            dp_sum += dp
            ins_sum += int(ins_count)
            del_sum += int(del_count)

        mean_dp = float(dp_sum / sample_positions) if sample_positions > 0 else 0.0
        summary_rows.append(
            {
                "sample_id": sample_id,
                "positions_n": int(sample_positions),
                "mean_dp": float(mean_dp),
                "ins_events_n": int(ins_sum),
                "del_events_n": int(del_sum),
            }
        )

    pileup_df = pd.DataFrame(rows)
    if pileup_df.empty:
        pileup_df = pd.DataFrame(
            columns=[
                "sample_id",
                "contig_id",
                "pos0",
                "ref_base",
                "dp",
                "a",
                "c",
                "g",
                "t",
                "n",
                "del",
                "ins",
                "ins_top_seq",
                "ins_top_count",
            ]
        )
    else:
        pileup_df = pileup_df.sort_values(
            ["sample_id", "contig_id", "pos0"], kind="mergesort"
        )

    pileup_summary_df = pd.DataFrame(summary_rows).sort_values(
        ["sample_id"], kind="mergesort"
    )

    validate_genotyping_pileup_by_pos_tsv(pileup_df)
    validate_genotyping_pileup_summary_tsv(pileup_summary_df)

    out_pileup_by_pos_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_pileup_by_pos_tsv_gz, "wt", encoding="utf-8") as handle:
        pileup_df.to_csv(handle, sep="\t", index=False)
    write_tsv(pileup_summary_df, out_pileup_summary_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    build_pileup_evidence(
        alignment_manifest_tsv=Path(snakemake.input.alignment_manifest_tsv),
        reference_fna=Path(snakemake.input.reference_fna),
        out_pileup_by_pos_tsv_gz=Path(snakemake.output.pileup_by_pos_tsv_gz),
        out_pileup_summary_tsv=Path(snakemake.output.pileup_summary_tsv),
        samtools_bin=str(snakemake.params.samtools_bin),
        min_baseq=int(snakemake.params.min_baseq),
        min_mapq=int(snakemake.params.min_mapq),
    )
