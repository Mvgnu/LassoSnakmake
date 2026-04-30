"""
License: MIT
Author: Magnus Ohle
"""

import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.contracts.tsv import validate_genome_ingest_status_tsv
from workflow.scripts.utils.translation import DEFAULT_GENETIC_TABLE

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
    dna = contig[int(nt_start) : int(nt_end)]
    if str(strand) == "-":
        dna = str(Seq(dna).reverse_complement())
    return dna


def _ok_genome_ids(ingest_status_tsv: Path) -> list[str]:
    ingest_status = pd.read_csv(ingest_status_tsv, sep="\t", keep_default_na=False)
    validate_genome_ingest_status_tsv(ingest_status)
    ok_rows = ingest_status[ingest_status["status"].astype(str) == "ok"].copy()
    genome_ids = sorted(ok_rows["genome_id"].astype(str).tolist())
    if not genome_ids:
        raise ValueError("codon usage requires at least one ok genome ingest shard")
    return genome_ids


def _parts_dir(ingest_status_tsv: Path) -> Path:
    return ingest_status_tsv.parent / "parts"


def _part_path(parts_dir: Path, genome_id: str, suffix: str) -> Path:
    return parts_dir / f"{genome_id}.{suffix}"


def _counts_from_cds(
    ingest_status_tsv: Path,
    codon_to_aa: dict[str, str],
) -> dict[str, Counter[str]]:
    genome_ids = _ok_genome_ids(ingest_status_tsv)
    parts_dir = _parts_dir(ingest_status_tsv)
    counts: dict[str, Counter[str]] = {genome_id: Counter() for genome_id in genome_ids}

    for genome_id in genome_ids:
        contigs = _load_contig_sequences(
            _part_path(parts_dir, genome_id, "contigs.fna")
        )
        cds = pd.read_csv(
            _part_path(parts_dir, genome_id, "cds.tsv"),
            sep="\t",
            keep_default_na=False,
        )
        counter = counts[genome_id]
        for row in cds.itertuples(index=False):
            dna = _extract_oriented_slice(
                contig=contigs[str(row.contig_id)],
                nt_start=int(row.nt_start_cds),
                nt_end=int(row.nt_end_cds),
                strand=str(row.strand),
            )
            _extract_codon_counts_from_dna(dna, counter, codon_to_aa)
    return counts


def _counts_from_six_frame_highconf(
    ingest_status_tsv: Path,
    orfs_tsv: Path,
    codon_to_aa: dict[str, str],
) -> dict[str, Counter[str]]:
    genome_ids = _ok_genome_ids(ingest_status_tsv)
    parts_dir = _parts_dir(ingest_status_tsv)
    counts: dict[str, Counter[str]] = {genome_id: Counter() for genome_id in genome_ids}
    contig_cache: dict[str, dict[str, str]] = {}
    saw_row = False

    for chunk in pd.read_csv(
        orfs_tsv, sep="\t", keep_default_na=False, chunksize=10000
    ):
        for row in chunk.itertuples(index=False):
            saw_row = True
            genome_id = str(row.genome_id)
            counter = counts[genome_id]
            genome_contigs = contig_cache.get(genome_id)
            if genome_contigs is None:
                genome_contigs = _load_contig_sequences(
                    _part_path(parts_dir, genome_id, "contigs.fna")
                )
                contig_cache[genome_id] = genome_contigs
            dna = _extract_oriented_slice(
                contig=genome_contigs[str(row.contig_id)],
                nt_start=int(row.nt_start_orf),
                nt_end=int(row.nt_end_orf),
                strand=str(row.strand),
            )
            _extract_codon_counts_from_dna(dna, counter, codon_to_aa)
    if not saw_row:
        raise ValueError(
            "six_frame_highconf basis requires non-empty ORF input; got empty orfs.tsv"
        )
    return counts


def _profile_from_counts(
    counter: Counter[str],
    pseudocount: float,
    aa_to_codons: dict[str, list[str]],
) -> dict[str, object]:
    aa_probs: dict[str, dict[str, float]] = {}
    for aa in sorted(aa_to_codons):
        codons = aa_to_codons[aa]
        raw_weights = [counter.get(codon, 0) + pseudocount for codon in codons]
        denom = sum(raw_weights)
        if denom == 0.0:
            uniform = 1.0 / len(codons)
            aa_probs[aa] = {codon: uniform for codon in codons}
        else:
            aa_probs[aa] = {
                codon: raw_weights[idx] / denom for idx, codon in enumerate(codons)
            }
    return {
        "total_codons": int(sum(counter.values())),
        "aa": aa_probs,
    }


def build_codon_usage(
    ingest_status_tsv: Path,
    out_json: Path,
    basis: str,
    scope: str,
    pseudocount: float,
    genetic_table: int = DEFAULT_GENETIC_TABLE,
    orfs_tsv: Path | None = None,
) -> None:
    genome_ids = _ok_genome_ids(ingest_status_tsv)
    codon_to_aa, aa_to_codons = codon_maps_for_table(int(genetic_table))

    basis_norm = str(basis).lower()
    if basis_norm == "cds":
        counts_by_genome = _counts_from_cds(
            ingest_status_tsv=ingest_status_tsv,
            codon_to_aa=codon_to_aa,
        )
    elif basis_norm == "six_frame_highconf":
        if orfs_tsv is None:
            raise ValueError("six_frame_highconf basis requires orfs_tsv input")
        counts_by_genome = _counts_from_six_frame_highconf(
            ingest_status_tsv=ingest_status_tsv,
            orfs_tsv=orfs_tsv,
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
        ingest_status_tsv=Path(snakemake.input.ingest_status_tsv),
        out_json=Path(snakemake.output.codon_usage_json),
        basis=str(snakemake.params.basis),
        scope=str(snakemake.params.scope),
        pseudocount=float(snakemake.params.pseudocount),
        genetic_table=int(snakemake.params.genetic_table),
        orfs_tsv=orfs_path,
    )
