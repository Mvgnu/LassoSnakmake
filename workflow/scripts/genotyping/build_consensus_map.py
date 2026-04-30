"""
License: MIT
Author: Magnus Ohle
"""

import gzip
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_genotyping_consensus_map_tsv,
    validate_genotyping_iupac_map_tsv,
    validate_genotyping_pileup_by_pos_tsv,
    validate_genotyping_samples_tsv,
    validate_genotyping_variants_tsv,
)
from workflow.scripts.genotyping.common import parse_sample_bed_intervals
from workflow.scripts.genotyping.emit_consensus_contigs import _iupac_code_for_bases


def _is_in_interval(pos0: int, intervals: list[tuple[int, int]]) -> bool:
    for start, end in intervals:
        if pos0 < start:
            return False
        if start <= pos0 < end:
            return True
    return False


PILEUP_COLUMNS = [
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
PILEUP_CHUNKSIZE = 250_000


def _iter_pileup_groups(
    pileup_by_pos_tsv_gz: Path,
    *,
    chunksize: int | None = None,
) -> tuple[str, str, pd.DataFrame]:
    effective_chunksize = PILEUP_CHUNKSIZE if chunksize is None else int(chunksize)
    carry: pd.DataFrame | None = None
    with gzip.open(pileup_by_pos_tsv_gz, "rt", encoding="utf-8") as handle:
        for chunk in pd.read_csv(handle, sep="\t", chunksize=effective_chunksize):
            if carry is not None and not carry.empty:
                chunk = pd.concat([carry, chunk], ignore_index=True)
                carry = None
            if chunk.empty:
                continue
            key_series = (
                chunk["sample_id"].astype(str) + "\t" + chunk["contig_id"].astype(str)
            )
            last_key = str(key_series.iloc[-1])
            trailing_matches = np.flatnonzero(key_series.to_numpy() == last_key)
            emit_end = (
                int(trailing_matches[0]) if trailing_matches.size > 0 else len(chunk)
            )
            if emit_end > 0:
                emit_df = chunk.iloc[:emit_end].copy()
                for (sample_id, contig_id), group in emit_df.groupby(
                    ["sample_id", "contig_id"], sort=False
                ):
                    group = group.reset_index(drop=True)
                    validate_genotyping_pileup_by_pos_tsv(group)
                    yield str(sample_id), str(contig_id), group
            carry = chunk.iloc[emit_end:].copy()
        if carry is not None and not carry.empty:
            for (sample_id, contig_id), group in carry.groupby(
                ["sample_id", "contig_id"], sort=False
            ):
                group = group.reset_index(drop=True)
                validate_genotyping_pileup_by_pos_tsv(group)
                yield str(sample_id), str(contig_id), group


def _consume_pileup_group(
    current: tuple[str, str, pd.DataFrame] | None,
    pileup_iter,
    wanted_key: tuple[str, str],
) -> tuple[pd.DataFrame, tuple[str, str, pd.DataFrame] | None]:
    while current is not None and (current[0], current[1]) < wanted_key:
        raise ValueError(
            f"Pileup contains unexpected extra sample/contig group before consensus projection: {(current[0], current[1])}"
        )
    if current is not None and (current[0], current[1]) == wanted_key:
        group_df = current[2]
        return group_df, next(pileup_iter, None)
    return pd.DataFrame(columns=PILEUP_COLUMNS), current


def _pileup_depth_array(group_df: pd.DataFrame, seq_len: int) -> np.ndarray:
    dp = np.zeros((seq_len,), dtype=np.int32)
    if group_df.empty:
        return dp
    positions = group_df["pos0"].astype(int).to_numpy()
    if positions.size > 0 and (positions.max() >= seq_len or positions.min() < 0):
        raise ValueError("Pileup position out of bounds during consensus projection")
    dp[positions] = group_df["dp"].astype(int).to_numpy()
    return dp


def build_consensus_map(
    variants_tsv: Path,
    pileup_by_pos_tsv_gz: Path,
    reference_fna: Path,
    samples_tsv: Path,
    repeat_regions_bed: Path,
    callable_regions_bed: Path,
    out_consensus_map_tsv_gz: Path,
    out_iupac_map_tsv_gz: Path,
    out_consensus_chain: Path,
    base_policy: str,
    indel_policy: str,
    fixed_af_min: float,
    mask_ambiguous_with_n: bool,
    indel_mask_window_bp: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    variants = pd.read_csv(variants_tsv, sep="\t")
    if not variants.empty:
        validate_genotyping_variants_tsv(variants)
        variants = variants[variants["filter_status"].astype(str) == "pass"].copy()

    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    reference = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(str(reference_fna), "fasta")
    }
    if not reference:
        raise ValueError(f"Reference FASTA contains no contigs: {reference_fna}")

    repeat_intervals = parse_sample_bed_intervals(repeat_regions_bed)
    callable_intervals = parse_sample_bed_intervals(callable_regions_bed)

    base_policy_norm = str(base_policy).strip()
    indel_policy_norm = str(indel_policy).strip()
    if base_policy_norm not in {"strict", "majority", "iupac", "N"}:
        raise ValueError(f"Unsupported genotyping consensus.base_policy: {base_policy}")
    if indel_policy_norm not in {"strict", "majority", "mask"}:
        raise ValueError(
            f"Unsupported genotyping consensus.indel_policy: {indel_policy}"
        )

    samples_list = sorted(samples["sample_id"].astype(str).tolist())
    variant_groups = (
        {
            (str(sample_id), str(contig_id)): group.copy()
            for (sample_id, contig_id), group in variants.groupby(
                ["sample_id", "contig_id"], sort=True
            )
        }
        if not variants.empty
        else {}
    )
    pileup_iter = iter(_iter_pileup_groups(pileup_by_pos_tsv_gz))
    current_pileup = next(pileup_iter, None)
    logging.info(
        "Building consensus map for %d samples across %d reference contigs",
        len(samples_list),
        len(reference),
    )

    out_consensus_map_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    out_iupac_map_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    out_consensus_chain.parent.mkdir(parents=True, exist_ok=True)
    wrote_headers = False
    with (
        gzip.open(out_consensus_map_tsv_gz, "wt", encoding="utf-8") as consensus_handle,
        gzip.open(out_iupac_map_tsv_gz, "wt", encoding="utf-8") as iupac_handle,
        out_consensus_chain.open("w", encoding="utf-8") as chain_handle,
    ):
        chain_handle.write("# sample_id\tcontig_id\tmode\tdelta_nt\n")
        for sample_id in samples_list:
            for contig_id in sorted(reference.keys()):
                sample_variants = variant_groups.get(
                    (sample_id, contig_id), pd.DataFrame(columns=variants.columns)
                )
                wanted_key = (sample_id, contig_id)
                pileup_group, current_pileup = _consume_pileup_group(
                    current_pileup, pileup_iter, wanted_key
                )
                if not pileup_group.empty:
                    logging.info(
                        "Consensus map sample=%s contig=%s using %d variants and %d pileup rows",
                        sample_id,
                        contig_id,
                        len(sample_variants),
                        len(pileup_group),
                    )
                else:
                    logging.info(
                        "Consensus map sample=%s contig=%s using %d variants and no pileup rows",
                        sample_id,
                        contig_id,
                        len(sample_variants),
                    )
                seq = reference[contig_id]
                seq_len = len(seq)
                call_base = list(seq)
                call_base_state = ["fixed"] * seq_len
                mask_reason = [""] * seq_len

                call_del = [False] * seq_len
                call_del_len = [0] * seq_len
                call_ins = [False] * seq_len
                call_ins_seq = [""] * seq_len
                call_indel_state = ["none"] * seq_len

                sample_key = (sample_id, contig_id)
                repeat_list = repeat_intervals.get(sample_key, [])
                callable_list = callable_intervals.get(sample_key, [])

                for pos0 in range(seq_len):
                    if _is_in_interval(pos0, repeat_list):
                        call_base_state[pos0] = "masked"
                        mask_reason[pos0] = "repeat_region"
                    if callable_list and not _is_in_interval(pos0, callable_list):
                        call_base_state[pos0] = "masked"
                        if mask_reason[pos0]:
                            mask_reason[pos0] = "repeat_or_uncallable"
                        else:
                            mask_reason[pos0] = "uncallable_region"

                if not sample_variants.empty:
                    subset = sample_variants.sort_values(
                        ["pos0", "variant_id"], kind="mergesort"
                    )

                    snp_groups = subset[
                        (subset["var_type"].astype(str) == "snp")
                        & (subset["ref"].astype(str).str.len() == 1)
                        & (subset["alt"].astype(str).str.len() == 1)
                    ].groupby(["pos0", "ref"], sort=True)
                    iupac_bases_by_pos: dict[int, set[str]] = {}
                    for (pos0, ref), grp in snp_groups:
                        if len(grp) > 1:
                            bases = {str(ref).upper()}
                            bases.update(
                                set(grp["alt"].astype(str).str.upper().tolist())
                            )
                            iupac_bases_by_pos[int(pos0)] = bases

                    for var in subset.itertuples(index=False):
                        pos0 = int(var.pos0)
                        if pos0 < 0 or pos0 >= seq_len:
                            raise ValueError(
                                f"Variant out of bounds in consensus map for {sample_id}::{contig_id} at pos0={pos0}"
                            )

                        ref = str(var.ref).upper()
                        alt = str(var.alt).upper()
                        call_state = str(var.call_state)
                        af = None if pd.isna(var.af) else float(var.af)
                        var_type = str(var.var_type)

                        if var_type == "snp" and len(ref) == 1 and len(alt) == 1:
                            if call_state == "fixed_alt":
                                call_base[pos0] = alt
                                call_base_state[pos0] = "fixed"
                            elif call_state == "mixed":
                                if (
                                    base_policy_norm == "majority"
                                    and af is not None
                                    and af > float(fixed_af_min)
                                ):
                                    call_base[pos0] = alt
                                    call_base_state[pos0] = "mixed"
                                elif base_policy_norm == "iupac":
                                    bases = iupac_bases_by_pos.get(pos0, {ref, alt})
                                    call_base[pos0] = _iupac_code_for_bases(bases)
                                    call_base_state[pos0] = "mixed"
                                elif base_policy_norm == "N":
                                    call_base[pos0] = "N"
                                    call_base_state[pos0] = "masked"
                                    mask_reason[pos0] = "mixed_site"
                                else:
                                    call_base_state[pos0] = "mixed"
                            else:
                                call_base_state[pos0] = "ambiguous"
                                if mask_ambiguous_with_n:
                                    call_base[pos0] = "N"
                                    call_base_state[pos0] = "masked"
                                    mask_reason[pos0] = "ambiguous_site"
                            continue

                        if var_type in {"ins", "del", "complex", "mnp"}:
                            if call_state == "ambiguous" and mask_ambiguous_with_n:
                                left = max(0, pos0 - int(indel_mask_window_bp))
                                right = min(
                                    seq_len, pos0 + int(indel_mask_window_bp) + 1
                                )
                                for idx in range(left, right):
                                    call_base[idx] = "N"
                                    call_base_state[idx] = "masked"
                                    mask_reason[idx] = "ambiguous_indel"
                                call_indel_state[pos0] = "ambiguous"
                                continue

                            apply_indel = False
                            if call_state == "fixed_alt":
                                apply_indel = True
                            elif (
                                indel_policy_norm == "majority"
                                and call_state == "mixed"
                                and af is not None
                                and af > float(fixed_af_min)
                            ):
                                apply_indel = True

                            if not apply_indel:
                                if indel_policy_norm == "mask" or call_state == "mixed":
                                    left = max(0, pos0 - int(indel_mask_window_bp))
                                    right = min(
                                        seq_len, pos0 + int(indel_mask_window_bp) + 1
                                    )
                                    for idx in range(left, right):
                                        call_base[idx] = "N"
                                        call_base_state[idx] = "masked"
                                        mask_reason[idx] = "indel_mask"
                                call_indel_state[pos0] = (
                                    "mixed" if call_state == "mixed" else "none"
                                )
                                continue

                            if len(ref) > len(alt):
                                call_del[pos0] = True
                                call_del_len[pos0] = int(len(ref) - len(alt))
                                call_indel_state[pos0] = "fixed"
                            elif len(alt) > len(ref):
                                call_ins[pos0] = True
                                call_ins_seq[pos0] = str(alt[len(ref) :])
                                call_indel_state[pos0] = "fixed"
                            else:
                                call_indel_state[pos0] = "fixed"

                delta_nt = int(
                    sum(len(seq_str) for seq_str in call_ins_seq) - sum(call_del_len)
                )
                chain_handle.write(
                    f"{sample_id}\t{contig_id}\tidentity_with_indels\t{delta_nt}\n"
                )

                dp = _pileup_depth_array(pileup_group, seq_len)
                positions = np.arange(seq_len, dtype=np.int64)
                consensus_map = pd.DataFrame(
                    {
                        "sample_id": sample_id,
                        "contig_id": contig_id,
                        "pos0": positions,
                        "ref_base": list(seq),
                        "dp": dp.astype(int),
                        "call_base": call_base,
                        "call_base_state": call_base_state,
                        "call_del": call_del,
                        "call_del_len": [
                            int(value) if value else None for value in call_del_len
                        ],
                        "call_ins": call_ins,
                        "call_ins_seq": [
                            str(value) if value else None for value in call_ins_seq
                        ],
                        "call_indel_state": call_indel_state,
                        "mask_reason": [
                            str(value) if value else None for value in mask_reason
                        ],
                        "notes": [None] * seq_len,
                    }
                )
                iupac_map = consensus_map[
                    ["sample_id", "contig_id", "pos0", "call_base"]
                ].copy()
                validate_genotyping_consensus_map_tsv(consensus_map)
                validate_genotyping_iupac_map_tsv(iupac_map)
                consensus_map.to_csv(
                    consensus_handle, sep="\t", index=False, header=not wrote_headers
                )
                iupac_map.to_csv(
                    iupac_handle, sep="\t", index=False, header=not wrote_headers
                )
                wrote_headers = True

        if current_pileup is not None:
            raise ValueError(
                f"Pileup contains unmatched trailing sample/contig group after consensus projection: {(current_pileup[0], current_pileup[1])}"
            )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_consensus_map(
        variants_tsv=Path(snakemake.input.variants_tsv),
        pileup_by_pos_tsv_gz=Path(snakemake.input.pileup_by_pos_tsv_gz),
        reference_fna=Path(snakemake.input.reference_fna),
        samples_tsv=Path(snakemake.input.samples_tsv),
        repeat_regions_bed=Path(snakemake.input.repeat_regions_bed),
        callable_regions_bed=Path(snakemake.input.callable_regions_bed),
        out_consensus_map_tsv_gz=Path(snakemake.output.consensus_map_tsv_gz),
        out_iupac_map_tsv_gz=Path(snakemake.output.iupac_map_tsv_gz),
        out_consensus_chain=Path(snakemake.output.consensus_chain),
        base_policy=str(snakemake.params.base_policy),
        indel_policy=str(snakemake.params.indel_policy),
        fixed_af_min=float(snakemake.params.fixed_af_min),
        mask_ambiguous_with_n=bool(snakemake.params.mask_ambiguous_with_n),
        indel_mask_window_bp=int(snakemake.params.indel_mask_window_bp),
    )
