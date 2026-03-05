from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_contigs_tsv, validate_genotyping_samples_tsv, validate_genotyping_variants_tsv
from workflow.contracts.tsv import validate_genotyping_consensus_map_tsv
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


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _iupac_code_for_bases(bases: set[str]) -> str:
    clean = {base.strip().upper() for base in bases if base and base.strip()}
    return IUPAC.get(frozenset(clean), "N")


def _call_should_apply(policy: str, call_state: str, af: float | None, majority_alt_min_af: float) -> bool:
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
    working["span_end"] = working["span_start"] + working["ref"].astype(str).str.len().clip(lower=1)
    working = working.sort_values(["sample_id", "contig_id", "span_start", "span_end", "variant_id"], kind="mergesort")
    working["is_single_base_snp"] = (
        working["var_type"].astype(str).eq("snp")
        & working["ref"].astype(str).str.len().eq(1)
        & working["alt"].astype(str).str.len().eq(1)
    )
    for (sample_id, contig_id), group in working.groupby(["sample_id", "contig_id"], sort=True):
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
            raise ValueError(f"Invalid call_base length in consensus_map at pos0={pos0}")
        seq_parts.append(base)
        if bool(row.call_ins):
            ins_seq = "" if pd.isna(row.call_ins_seq) else str(row.call_ins_seq).upper()
            if ins_seq:
                seq_parts.append(ins_seq)
        if bool(row.call_del):
            del_len = int(row.call_del_len)
            if del_len < 1:
                raise ValueError(f"call_del_len must be >= 1 when call_del=true at pos0={pos0}")
            skip_until = pos0 + del_len + 1
    return "".join(seq_parts)


def build_consensus_contigs_from_map(
    consensus_map_tsv_gz: Path,
    samples_tsv: Path,
    out_contigs_fna: Path,
    out_contigs_tsv: Path,
) -> None:
    with gzip.open(consensus_map_tsv_gz, "rt", encoding="utf-8") as handle:
        consensus_map = pd.read_csv(handle, sep="\t")
    validate_genotyping_consensus_map_tsv(consensus_map)
    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    records: list[SeqRecord] = []
    rows: list[dict[str, object]] = []
    sample_ids = sorted(samples["sample_id"].astype(str).tolist())
    for sample_id in sample_ids:
        sample_map = consensus_map[consensus_map["sample_id"].astype(str) == sample_id].copy()
        if sample_map.empty:
            raise ValueError(f"consensus_map has no rows for sample_id '{sample_id}'")
        for contig_id, contig_map in sample_map.groupby("contig_id", sort=True):
            contig_df = contig_map.sort_values(["pos0"], kind="mergesort")
            sequence = _build_consensus_sequence_from_map(contig_df)
            output_contig_id = f"{sample_id}::{contig_id}"
            records.append(
                SeqRecord(
                    Seq(sequence),
                    id=output_contig_id,
                    description=f"genome_id={sample_id}",
                )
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

    records = sorted(records, key=lambda record: record.id)
    contigs_df = pd.DataFrame(rows).sort_values(["contig_id"], kind="mergesort")
    validate_contigs_tsv(contigs_df)
    out_contigs_fna.parent.mkdir(parents=True, exist_ok=True)
    with out_contigs_fna.open("w", encoding="utf-8") as handle:
        SeqIO.write(records, handle, "fasta")
    write_tsv(contigs_df, out_contigs_tsv)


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
    variants = pd.read_csv(variants_tsv, sep="\t")
    if not variants.empty:
        validate_genotyping_variants_tsv(variants)
        variants = variants[variants["filter_status"].astype(str) == "pass"].copy()
        _assert_no_overlapping_pass_variants(variants)
    samples = pd.read_csv(samples_tsv, sep="\t")
    validate_genotyping_samples_tsv(samples[["sample_id", "fastq_r1", "fastq_r2"]])

    reference = {record.id: str(record.seq).upper() for record in SeqIO.parse(str(reference_fna), "fasta")}
    if not reference:
        raise ValueError(f"Reference FASTA contains no contigs: {reference_fna}")

    records: list[SeqRecord] = []
    rows: list[dict[str, object]] = []
    normalized_policy = str(policy)
    for sample_id in sorted(samples["sample_id"].astype(str).tolist()):
        sample_variants = variants[variants["sample_id"].astype(str) == sample_id].copy() if not variants.empty else pd.DataFrame()
        for contig_id in sorted(reference.keys()):
            seq = reference[contig_id]
            genomes = [sample_id]
            mutable_by_genome = {genome_id: seq for genome_id in genomes}
            if not sample_variants.empty:
                subset = sample_variants[sample_variants["contig_id"].astype(str) == contig_id].copy()
                subset = subset.sort_values(["pos0", "variant_id"], ascending=[False, True], kind="mergesort")
                multi_alt_group_by_leader: dict[str, dict[str, object]] = {}
                skip_variant_ids: set[str] = set()
                if not subset.empty:
                    multi_snp = subset[
                        subset["var_type"].astype(str).eq("snp")
                        & subset["ref"].astype(str).str.len().eq(1)
                        & subset["alt"].astype(str).str.len().eq(1)
                    ].copy()
                    if not multi_snp.empty:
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
                        if "ambiguous" in call_states:
                            call_state = "ambiguous"
                        else:
                            call_state = "mixed"
                        grouped_iupac_bases = {ref}
                        grouped_iupac_bases.update({str(base).upper() for base in group_info["alts"]})
                    span_start = pos0
                    span_end = pos0 + len(ref)
                    if not (0 <= span_start < len(seq)) or span_end > len(seq):
                        raise ValueError(
                            f"Consensus projection out-of-bounds for {sample_id}::{contig_id} at "
                            f"[{span_start}, {span_end})"
                        )

                    apply = _call_should_apply(
                        normalized_policy,
                        call_state,
                        af,
                        majority_alt_min_af,
                    )
                    action = "alt" if apply else "ref"
                    action_by_genome = {genome_id: action for genome_id in genomes}

                    if call_state == "ambiguous" and mask_ambiguous_with_n:
                        action_by_genome = {genome_id: "N" for genome_id in genomes}

                    for genome_id in genomes:
                        mutable = mutable_by_genome[genome_id]
                        if mutable[span_start:span_end].upper() != ref:
                            raise ValueError(
                                "Consensus projection ref mismatch for "
                                f"{genome_id}::{contig_id} at [{span_start}, {span_end}); "
                                f"expected={ref}, observed={mutable[span_start:span_end].upper()}"
                            )
                        action = action_by_genome[genome_id]
                        if action == "alt":
                            mutable = mutable[:span_start] + alt + mutable[span_end:]
                        elif action == "N":
                            mutable = _mask_with_n(mutable, span_start, span_end)
                        elif action == "ref":
                            if normalized_policy == "iupac" and len(ref) == 1 and len(alt) == 1 and call_state == "mixed":
                                code = _iupac_code_for_bases(grouped_iupac_bases or {ref, alt})
                                mutable = mutable[:span_start] + code + mutable[span_end:]
                            elif normalized_policy == "N" and len(ref) == 1 and call_state == "mixed":
                                mutable = mutable[:span_start] + "N" + mutable[span_end:]
                        mutable_by_genome[genome_id] = mutable

            for genome_id in genomes:
                mutable = mutable_by_genome[genome_id]
                output_contig_id = f"{genome_id}::{contig_id}"
                records.append(SeqRecord(Seq(mutable), id=output_contig_id, description=f"genome_id={genome_id}"))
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
