from __future__ import annotations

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
    if policy == "split_haplotypes":
        return call_state == "fixed_alt"
    raise ValueError(f"Unsupported consensus policy: {policy}")


def _mask_with_n(seq: str, start: int, end: int) -> str:
    span = max(1, int(end) - int(start))
    return seq[:start] + ("N" * span) + seq[end:]


def _split_haplotype_actions(call_state: str, af: float | None) -> tuple[str, str]:
    if call_state == "fixed_alt":
        return ("alt", "alt")
    if call_state == "mixed":
        if af is None:
            return ("N", "N")
        if af > 0.5:
            return ("alt", "ref")
        if af < 0.5:
            return ("ref", "alt")
        # Deterministic tie break at exact 0.5.
        return ("alt", "ref")
    return ("N", "N")


def _assert_no_overlapping_pass_variants(variants: pd.DataFrame) -> None:
    if variants.empty:
        return
    working = variants.copy()
    working["span_start"] = working["pos0"].astype(int)
    working["span_end"] = working["span_start"] + working["ref"].astype(str).str.len().clip(lower=1)
    working = working.sort_values(["sample_id", "contig_id", "span_start", "span_end", "variant_id"], kind="mergesort")
    for (sample_id, contig_id), group in working.groupby(["sample_id", "contig_id"], sort=True):
        prev_end = -1
        prev_variant_id: str | None = None
        for row in group.itertuples(index=False):
            start = int(row.span_start)
            end = int(row.span_end)
            variant_id = str(row.variant_id)
            if start < prev_end:
                raise ValueError(
                    "Overlapping pass variants are not allowed for consensus projection "
                    f"({sample_id}::{contig_id}; conflict between {prev_variant_id} and {variant_id})"
                )
            prev_end = end
            prev_variant_id = variant_id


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
            if normalized_policy == "split_haplotypes":
                genomes = [f"{sample_id}::plausible_a", f"{sample_id}::plausible_b"]
            mutable_by_genome = {genome_id: seq for genome_id in genomes}
            if not sample_variants.empty:
                subset = sample_variants[sample_variants["contig_id"].astype(str) == contig_id].copy()
                subset = subset.sort_values(["pos0"], ascending=False, kind="mergesort")
                for var in subset.itertuples(index=False):
                    pos0 = int(var.pos0)
                    ref = str(var.ref).upper()
                    alt = str(var.alt).upper()
                    call_state = str(var.call_state)
                    af = None if pd.isna(var.af) else float(var.af)
                    span_start = pos0
                    span_end = pos0 + len(ref)
                    if not (0 <= span_start < len(seq)) or span_end > len(seq):
                        raise ValueError(
                            f"Consensus projection out-of-bounds for {sample_id}::{contig_id} at "
                            f"[{span_start}, {span_end})"
                        )

                    if normalized_policy == "split_haplotypes":
                        action_a, action_b = _split_haplotype_actions(call_state, af)
                        action_by_genome = dict(zip(genomes, [action_a, action_b]))
                    else:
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
                                code = _iupac_code_for_bases({ref, alt})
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
