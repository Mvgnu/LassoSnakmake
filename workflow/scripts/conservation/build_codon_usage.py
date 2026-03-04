import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.contracts.tsv import (
    validate_cds_features_tsv,
    validate_contigs_tsv,
    validate_orfs_tsv,
)
from workflow.scripts.utils.translation import DEFAULT_GENETIC_TABLE

def _extract_codon_counts_from_dna(
    dna: str,
    counter: Counter[str],
    codon_to_aa: dict[str, str],
) -> None:
    seq = str(dna).upper()
    # count in-frame codons from the 0th position;
    # drop any trailing 1–2 bases
    usable = (len(seq) // 3) * 3
    # iterate over the sequence in frame 0 (0,3,6,...)
    # up to the last full codon
    for idx in range(0, usable, 3):
        # map to coordinates in sequence
        codon = seq[idx : idx + 3]
        # count only unambiguous codons present in CODON_TO_AA
        # (skip e.g. N-containing triplets)
        if codon in codon_to_aa:
            counter[codon] += 1


def _load_contig_sequences(contigs_fna: Path) -> dict[str, str]:
    return {
        str(record.id): str(record.seq).upper()
        for record in SeqIO.parse(str(contigs_fna), "fasta")
    }


def _extract_oriented_slice(
    contig: str,
    nt_start: int,
    nt_end: int,
    strand: str,
) -> str:
    start = int(nt_start)
    end = int(nt_end)
    dna = contig[start:end]
    if str(strand) == "-":
        dna = str(Seq(dna).reverse_complement())
    return dna


def _counts_from_cds(
    cds_tsv: Path,
    contigs_fna: Path,
    genome_ids: list[str],
    codon_to_aa: dict[str, str],
) -> dict[str, Counter[str]]:
    counts: dict[str, Counter[str]] = {gid: Counter() for gid in genome_ids}
    cds = pd.read_csv(cds_tsv, sep="\t")
    validate_cds_features_tsv(cds)
    contigs = _load_contig_sequences(contigs_fna)
    for row in cds.itertuples(index=False):
        contig_id = str(row.contig_id)
        genome_id = str(row.genome_id)
        counter = counts[genome_id]
        contig = contigs[contig_id]
        dna = _extract_oriented_slice(
            contig=contig,
            nt_start=int(row.nt_start_cds),
            nt_end=int(row.nt_end_cds),
            strand=str(row.strand),
        )
        _extract_codon_counts_from_dna(
            dna,
            counter,
            codon_to_aa,
        )
    return counts


def _counts_from_six_frame_highconf(
    orfs_tsv: Path,
    contigs_fna: Path,
    genome_ids: list[str],
    codon_to_aa: dict[str, str],
) -> dict[str, Counter[str]]:
    counts: dict[str, Counter[str]] = {gid: Counter() for gid in genome_ids}
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)
    if orfs.empty:
        raise ValueError(
            "six_frame_highconf basis requires non-empty ORF input; got empty orfs.tsv"
        )

    contigs = _load_contig_sequences(contigs_fna)
    for row in orfs.itertuples(index=False):
        contig_id = str(row.contig_id)
        genome_id = str(row.genome_id)
        counter = counts[genome_id]
        contig = contigs[contig_id]
        seq = _extract_oriented_slice(
            contig=contig,
            nt_start=int(row.nt_start_orf),
            nt_end=int(row.nt_end_orf),
            strand=str(row.strand),
        )
        _extract_codon_counts_from_dna(
            seq,
            counter,
            codon_to_aa,
        )
    return counts


def _profile_from_counts(
    counter: Counter[str],
    pseudocount: float,
    aa_to_codons: dict[str, list[str]],
) -> dict[str, object]:
    pc = float(pseudocount)
    aa_probs: dict[str, dict[str, float]] = {}
    for aa in sorted(aa_to_codons):  # keys is not needed
        codons = aa_to_codons[aa]
        raw_weights = [counter.get(codon, 0) + pc for codon in codons]
        denom = sum(raw_weights)
        if denom <= 0.0:
            uniform = 1.0 / len(codons)
            aa_probs[aa] = {codon: uniform for codon in codons}
        else:
            aa_probs[aa] = {
                codon: (raw_weights[idx] / denom) for idx, codon in enumerate(codons)
            }
    return {
        "total_codons": int(sum(counter.values())),
        "aa": aa_probs,
    }


def build_codon_usage(
    cds_tsv: Path,
    contigs_tsv: Path,
    contigs_fna: Path,
    out_json: Path,
    basis: str,
    scope: str,
    pseudocount: float,
    genetic_table: int = DEFAULT_GENETIC_TABLE,
    orfs_tsv: Path | None = None,
) -> None:
    contigs = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs)
    genome_ids = sorted(set(contigs["genome_id"].astype(str).tolist()))

    codon_to_aa, aa_to_codons = codon_maps_for_table(int(genetic_table))

    basis_norm = str(basis).lower()
    if basis_norm == "cds":
        counts_by_genome = _counts_from_cds(
            cds_tsv=cds_tsv,
            contigs_fna=contigs_fna,
            genome_ids=genome_ids,
            codon_to_aa=codon_to_aa,
        )
    elif basis_norm == "six_frame_highconf":
        if orfs_tsv is None:
            raise ValueError("six_frame_highconf basis requires orfs_tsv input")
        counts_by_genome = _counts_from_six_frame_highconf(
            orfs_tsv=orfs_tsv,
            contigs_fna=contigs_fna,
            genome_ids=genome_ids,
            codon_to_aa=codon_to_aa,
        )
    else:
        raise ValueError(f"Unsupported codon usage basis: {basis_norm}")

    scope_norm = str(scope).lower()
    profiles: dict[str, dict[str, object]] = {}
    if scope_norm == "per_genome":
        for genome_id in genome_ids:
            profiles[genome_id] = _profile_from_counts(
                counts_by_genome[genome_id],
                pseudocount=float(pseudocount),
                aa_to_codons=aa_to_codons,
            )
    elif scope_norm == "global":
        total = Counter()
        for counter in counts_by_genome.values():
            total.update(counter)
        profiles["__global__"] = _profile_from_counts(
            total,
            pseudocount=float(pseudocount),
            aa_to_codons=aa_to_codons,
        )
    else:
        raise ValueError(f"Unsupported codon usage scope: {scope_norm}")

    payload = {
        "schema_version": 1,
        "genetic_table": int(genetic_table),
        "basis": basis_norm,
        "scope": scope_norm,
        "pseudocount": float(pseudocount),
        "profiles": profiles,
    }
    validate_codon_usage_payload(payload)

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    orfs_raw = getattr(snakemake.input, "orfs_tsv", None)
    if isinstance(orfs_raw, (list, tuple)):
        orfs_path = Path(orfs_raw[0]) if orfs_raw else None
    elif orfs_raw:
        orfs_path = Path(orfs_raw)
    else:
        orfs_path = None

    build_codon_usage(
        cds_tsv=Path(snakemake.input.cds_tsv),
        contigs_tsv=Path(snakemake.input.contigs_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_json=Path(snakemake.output.codon_usage_json),
        basis=str(snakemake.params.basis),
        scope=str(snakemake.params.scope),
        pseudocount=float(snakemake.params.pseudocount),
        genetic_table=int(snakemake.params.genetic_table),
        orfs_tsv=orfs_path,
    )
