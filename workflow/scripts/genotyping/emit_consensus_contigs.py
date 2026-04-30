"""
License: MIT
Author: Magnus Ohle
"""

import gzip
import hashlib
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_contigs_tsv,
    validate_genotyping_consensus_map_tsv,
    validate_genotyping_samples_tsv,
    validate_genotyping_variants_tsv,
)
from workflow.scripts.genotyping.common import write_tsv

IUPAC = {
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
    frozenset({"C", "G", "T"}): "B",
    frozenset({"A", "G", "T"}): "D",
    frozenset({"A", "C", "T"}): "H",
    frozenset({"A", "C", "G"}): "V",
    frozenset({"A", "C", "G", "T"}): "N",
}


CONSENSUS_MAP_CHUNKSIZE = 250_000


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _iupac_code_for_bases(bases: set[str]) -> str:
    clean = {base.strip().upper() for base in bases if base and base.strip()}
    return IUPAC.get(frozenset(clean), "N")


def _call_should_apply(
    policy: str, call_state: str, af: float | None, majority_alt_min_af: float
) -> bool:
    if policy == "strict":
        return call_state == "fixed_alt"
    if policy == "majority":
        if call_state == "fixed_alt":
            return True
        if call_state == "mixed" and af is not None:
            return af > float(majority_alt_min_af)
        return False
    if policy == "iupac":
        return call_state == "fixed_alt"
    if policy == "N":
        return call_state == "fixed_alt"
    raise ValueError(f"Unsupported consensus policy: {policy}")


def _mask_with_n(seq: str, start: int, end: int) -> str:
    span = max(1, int(end) - int(start))
    return seq[:start] + ("N" * span) + seq[end:]


def _assert_no_overlapping_pass_variants(variants: pd.DataFrame) -> None:
    if variants.empty:
        return
    working = variants.copy()
    working["span_start"] = working["pos0"].astype(int)
    working["span_end"] = working["span_start"] + working["ref"].astype(
        str
    ).str.len().clip(lower=1)
    working = working.sort_values(
        ["sample_id", "contig_id", "span_start", "span_end", "variant_id"],
        kind="mergesort",
    )
    working["is_single_base_snp"] = (
        working["var_type"].astype(str).eq("snp")
        & working["ref"].astype(str).str.len().eq(1)
        & working["alt"].astype(str).str.len().eq(1)
    )
    for (sample_id, contig_id), group in working.groupby(
        ["sample_id", "contig_id"], sort=True
    ):
        prev_end = -1
        prev_start = -1
        prev_variant_id: str | None = None
        prev_ref: str | None = None
        prev_is_single_base_snp = False
        for row in group.itertuples(index=False):
            start = int(row.span_start)
            end = int(row.span_end)
            variant_id = str(row.variant_id)
            same_pos_multi_alt_snp = (
                prev_variant_id is not None
                and start == prev_start
                and end == prev_end
                and bool(prev_is_single_base_snp)
                and bool(row.is_single_base_snp)
                and str(prev_ref) == str(row.ref)
            )
            if start < prev_end and not same_pos_multi_alt_snp:
                raise ValueError(
                    "Overlapping pass variants are not allowed for consensus projection "
                    f"({sample_id}::{contig_id}; conflict between {prev_variant_id} and {variant_id})"
                )
            prev_end = end
            prev_start = start
            prev_variant_id = variant_id
            prev_ref = str(row.ref)
            prev_is_single_base_snp = bool(row.is_single_base_snp)


def _iter_consensus_map_groups(
    consensus_map_tsv_gz: Path,
    *,
    chunksize: int | None = None,
):
    effective_chunksize = (
        CONSENSUS_MAP_CHUNKSIZE if chunksize is None else int(chunksize)
    )
    carry: pd.DataFrame | None = None
    previous_key: tuple[str, str] | None = None
    with gzip.open(consensus_map_tsv_gz, "rt", encoding="utf-8") as handle:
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
            trailing_matches = key_series.to_numpy() == last_key
            emit_end = (
                int(np.flatnonzero(trailing_matches)[0])
                if trailing_matches.any()
                else len(chunk)
            )
            if emit_end > 0:
                emit_df = chunk.iloc[:emit_end].copy()
                for (sample_id, contig_id), group in emit_df.groupby(
                    ["sample_id", "contig_id"], sort=False
                ):
                    key = (str(sample_id), str(contig_id))
                    if previous_key is not None and key < previous_key:
                        raise ValueError(
                            "consensus_map must be grouped and sorted by sample_id, contig_id, pos0 for streaming emission"
                        )
                    group = group.reset_index(drop=True)
                    validate_genotyping_consensus_map_tsv(group)
                    yield key[0], key[1], group
                    previous_key = key
            carry = chunk.iloc[emit_end:].copy()
        if carry is not None and not carry.empty:
            for (sample_id, contig_id), group in carry.groupby(
                ["sample_id", "contig_id"], sort=False
            ):
                key = (str(sample_id), str(contig_id))
                if previous_key is not None and key < previous_key:
                    raise ValueError(
                        "consensus_map must be grouped and sorted by sample_id, contig_id, pos0 for streaming emission"
                    )
                group = group.reset_index(drop=True)
                validate_genotyping_consensus_map_tsv(group)
                yield key[0], key[1], group
                previous_key = key


def _build_consensus_sequence_from_map(map_df: pd.DataFrame) -> str:
    if map_df.empty:
        return ""
    seq_parts: list[str] = []
    skip_until = -1
    for row in map_df.itertuples(index=False):
        pos0 = int(row.pos0)
        if pos0 < skip_until:
            continue
        base = str(row.call_base).upper()
        if len(base) != 1:
            raise ValueError(
                f"Invalid call_base length in consensus_map at pos0={pos0}"
            )
        seq_parts.append(base)
        if bool(row.call_ins):
            ins_seq = "" if pd.isna(row.call_ins_seq) else str(row.call_ins_seq).upper()
            if ins_seq:
                seq_parts.append(ins_seq)
        if bool(row.call_del):
            del_len = int(row.call_del_len)
            if del_len < 1:
                raise ValueError(
                    f"call_del_len must be >= 1 when call_del=true at pos0={pos0}"
                )
            skip_until = pos0 + del_len + 1
    return "".join(seq_parts)


def _build_consensus_sequence_from_events(
    call_base: list[str],
    call_del: list[bool],
    call_del_len: list[int],
    call_ins: list[bool],
    call_ins_seq: list[str],
) -> str:
    seq_parts: list[str] = []
    skip_until = -1
    for pos0, base in enumerate(call_base):
        if pos0 < skip_until:
            continue
        seq_parts.append(str(base).upper())
        if bool(call_ins[pos0]):
            ins_seq = str(call_ins_seq[pos0]).upper()
            if ins_seq:
                seq_parts.append(ins_seq)
        if bool(call_del[pos0]):
            del_len = int(call_del_len[pos0])
            if del_len < 1:
                raise ValueError(
                    f"call_del_len must be >= 1 when call_del=true at pos0={pos0}"
                )
            skip_until = pos0 + del_len + 1
    return "".join(seq_parts)


def _variant_groups_by_leader(
    subset: pd.DataFrame,
) -> tuple[dict[str, dict[str, object]], set[str]]:
    multi_alt_group_by_leader: dict[str, dict[str, object]] = {}
    skip_variant_ids: set[str] = set()
    if subset.empty:
        return multi_alt_group_by_leader, skip_variant_ids
    multi_snp = subset[
        subset["var_type"].astype(str).eq("snp")
        & subset["ref"].astype(str).str.len().eq(1)
        & subset["alt"].astype(str).str.len().eq(1)
    ].copy()
    if multi_snp.empty:
        return multi_alt_group_by_leader, skip_variant_ids
    for (_pos0, ref), grp in multi_snp.groupby(["pos0", "ref"], sort=False):
        if len(grp) <= 1:
            continue
        members = grp.sort_values(["variant_id"], kind="mergesort")
        leader = str(members.iloc[0]["variant_id"])
        member_ids = members["variant_id"].astype(str).tolist()
        multi_alt_group_by_leader[leader] = {
            "alts": sorted(set(members["alt"].astype(str).str.upper().tolist())),
            "call_states": set(members["call_state"].astype(str).tolist()),
            "member_ids": member_ids,
        }
        for mid in member_ids[1:]:
            skip_variant_ids.add(str(mid))
    return multi_alt_group_by_leader, skip_variant_ids


def _project_variants_to_consensus_events(
    seq: str,
    subset: pd.DataFrame,
    *,
    policy: str,
    mask_ambiguous_with_n: bool,
    majority_alt_min_af: float,
) -> tuple[list[str], list[bool], list[int], list[bool], list[str]]:
    seq_len = len(seq)
    call_base = list(seq)
    call_del = [False] * seq_len
    call_del_len = [0] * seq_len
    call_ins = [False] * seq_len
    call_ins_seq = [""] * seq_len
    if subset.empty:
        return call_base, call_del, call_del_len, call_ins, call_ins_seq

    multi_alt_group_by_leader, skip_variant_ids = _variant_groups_by_leader(subset)
    subset = subset.sort_values(["pos0", "variant_id"], kind="mergesort")
    for var in subset.itertuples(index=False):
        variant_id = str(var.variant_id)
        if variant_id in skip_variant_ids:
            continue
        pos0 = int(var.pos0)
        ref = str(var.ref).upper()
        alt = str(var.alt).upper()
        call_state = str(var.call_state)
        af = None if pd.isna(var.af) else float(var.af)
        group_info = multi_alt_group_by_leader.get(variant_id)
        grouped_iupac_bases: set[str] | None = None
        if group_info is not None:
            call_states = {str(value) for value in set(group_info["call_states"])}
            call_state = "ambiguous" if "ambiguous" in call_states else "mixed"
            grouped_iupac_bases = {ref}
            grouped_iupac_bases.update(
                {str(base).upper() for base in group_info["alts"]}
            )

        span_start = pos0
        span_end = pos0 + len(ref)
        if not (0 <= span_start < seq_len) or span_end > seq_len:
            raise ValueError(
                f"Consensus projection out-of-bounds at [{span_start}, {span_end})"
            )
        observed_ref = "".join(call_base[span_start:span_end]).upper()
        if observed_ref != ref:
            raise ValueError(
                f"Consensus projection ref mismatch at [{span_start}, {span_end}); expected={ref}, observed={observed_ref}"
            )

        apply = _call_should_apply(policy, call_state, af, majority_alt_min_af)
        if call_state == "ambiguous" and mask_ambiguous_with_n:
            for idx in range(span_start, span_end):
                call_base[idx] = "N"
            continue

        if len(ref) == 1 and len(alt) == 1:
            if apply:
                call_base[pos0] = alt
            elif policy == "iupac" and call_state == "mixed":
                call_base[pos0] = _iupac_code_for_bases(
                    grouped_iupac_bases or {ref, alt}
                )
            elif policy == "N" and call_state == "mixed":
                call_base[pos0] = "N"
            continue

        if apply:
            if len(ref) > len(alt):
                call_del[pos0] = True
                call_del_len[pos0] = int(len(ref) - len(alt))
            elif len(alt) > len(ref):
                call_ins[pos0] = True
                call_ins_seq[pos0] = str(alt[len(ref) :])
        elif policy == "N" and call_state == "mixed":
            for idx in range(span_start, span_end):
                call_base[idx] = "N"

    return call_base, call_del, call_del_len, call_ins, call_ins_seq


def build_consensus_contigs_from_map(
    consensus_map_tsv_gz: Path,
    samples_tsv: Path,
    out_contigs_fna: Path,
    out_contigs_tsv: Path,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    rows: list[dict[str, object]] = []
    sample_ids = sorted(samples["sample_id"].astype(str).tolist())
    logging.info(
        "Building consensus contigs from consensus map for %d samples", len(sample_ids)
    )
    seen_samples: set[str] = set()
    out_contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    with out_contigs_fna.open("w", encoding="utf-8") as handle:
        for sample_id, contig_id, contig_df in _iter_consensus_map_groups(
            consensus_map_tsv_gz
        ):
            seen_samples.add(sample_id)
            sequence = _build_consensus_sequence_from_map(contig_df)
            output_contig_id = f"{sample_id}::{contig_id}"
            SeqIO.write(
                [
                    SeqRecord(
                        Seq(sequence),
                        id=output_contig_id,
                        description=f"genome_id={sample_id}",
                    )
                ],
                handle,
                "fasta",
            )
            rows.append(
                {
                    "genome_id": sample_id,
                    "contig_id": output_contig_id,
                    "contig_len_nt": len(sequence),
                    "source_path": str(out_contigs_fna),
                    "contig_sha256": _sha256(sequence),
                }
            )
            logging.info(
                "Consensus contig sample=%s contig=%s emitted from %d map rows",
                sample_id,
                contig_id,
                len(contig_df),
            )

    missing_samples = sorted(set(sample_ids) - seen_samples)
    if missing_samples:
        raise ValueError(
            f"consensus_map has no rows for sample_id(s): {missing_samples}"
        )

    contigs_df = pd.DataFrame(rows).sort_values(["contig_id"], kind="mergesort")
    validate_contigs_tsv(contigs_df)
    write_tsv(contigs_df, out_contigs_tsv)
    logging.info("Wrote %d consensus contigs from consensus map", len(rows))


def build_consensus_contigs(
    variants_tsv: Path,
    reference_fna: Path,
    samples_tsv: Path,
    out_contigs_fna: Path,
    out_contigs_tsv: Path,
    policy: str,
    mask_ambiguous_with_n: bool,
    majority_alt_min_af: float,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    variants = pd.read_csv(variants_tsv, sep="\t")
    if not variants.empty:
        validate_genotyping_variants_tsv(variants)
        variants = variants[variants["filter_status"].astype(str) == "pass"].copy()
        _assert_no_overlapping_pass_variants(variants)
    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    reference = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(str(reference_fna), "fasta")
    }
    if not reference:
        raise ValueError(f"Reference FASTA contains no contigs: {reference_fna}")

    records: list[SeqRecord] = []
    rows: list[dict[str, object]] = []
    normalized_policy = str(policy)
    logging.info(
        "Building consensus contigs directly from variants for %d samples", len(samples)
    )
    for sample_id in sorted(samples["sample_id"].astype(str).tolist()):
        sample_variants = (
            variants[variants["sample_id"].astype(str) == sample_id].copy()
            if not variants.empty
            else pd.DataFrame()
        )
        for contig_id in sorted(reference.keys()):
            seq = reference[contig_id]
            genomes = [sample_id]
            mutable_by_genome = {genome_id: seq for genome_id in genomes}
            if not sample_variants.empty:
                subset = sample_variants[
                    sample_variants["contig_id"].astype(str) == contig_id
                ].copy()
                call_base, call_del, call_del_len, call_ins, call_ins_seq = (
                    _project_variants_to_consensus_events(
                        seq,
                        subset,
                        policy=normalized_policy,
                        mask_ambiguous_with_n=mask_ambiguous_with_n,
                        majority_alt_min_af=majority_alt_min_af,
                    )
                )
                consensus_seq = _build_consensus_sequence_from_events(
                    call_base,
                    call_del,
                    call_del_len,
                    call_ins,
                    call_ins_seq,
                )
                mutable_by_genome = {genome_id: consensus_seq for genome_id in genomes}

            for genome_id in genomes:
                mutable = mutable_by_genome[genome_id]
                output_contig_id = f"{genome_id}::{contig_id}"
                records.append(
                    SeqRecord(
                        Seq(mutable),
                        id=output_contig_id,
                        description=f"genome_id={genome_id}",
                    )
                )
                rows.append(
                    {
                        "genome_id": genome_id,
                        "contig_id": output_contig_id,
                        "contig_len_nt": len(mutable),
                        "source_path": str(out_contigs_fna),
                        "contig_sha256": _sha256(mutable),
                    }
                )

    records = sorted(records, key=lambda record: record.id)
    contigs_df = pd.DataFrame(rows).sort_values(["contig_id"], kind="mergesort")
    validate_contigs_tsv(contigs_df)

    out_contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    with out_contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(records, handle, "fasta")
    write_tsv(contigs_df, out_contigs_tsv)
    logging.info(
        "Wrote %d consensus contigs from direct variant projection", len(records)
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    consensus_map_input = getattr(snakemake.input, "consensus_map_tsv_gz", [])
    if isinstance(consensus_map_input, (list, tuple)):
        consensus_map_input = consensus_map_input[0] if consensus_map_input else None
    if consensus_map_input:
        build_consensus_contigs_from_map(
            consensus_map_tsv_gz=Path(str(consensus_map_input)),
            samples_tsv=Path(snakemake.input.samples_tsv),
            out_contigs_fna=Path(snakemake.output.contigs_fna),
            out_contigs_tsv=Path(snakemake.output.contigs_tsv),
        )
    else:
        build_consensus_contigs(
            variants_tsv=Path(snakemake.input.variants_tsv),
            reference_fna=Path(snakemake.input.reference_fna),
            samples_tsv=Path(snakemake.input.samples_tsv),
            out_contigs_fna=Path(snakemake.output.contigs_fna),
            out_contigs_tsv=Path(snakemake.output.contigs_tsv),
            policy=str(snakemake.params.policy),
            mask_ambiguous_with_n=bool(snakemake.params.mask_ambiguous_with_n),
            majority_alt_min_af=float(snakemake.params.majority_alt_min_af),
        )
