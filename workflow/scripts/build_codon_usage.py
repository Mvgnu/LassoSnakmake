import json
from collections import Counter
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.contracts.tsv import validate_contigs_tsv, validate_orfs_tsv


BACTERIAL_TABLE = CodonTable.unambiguous_dna_by_id[11]
CODON_TO_AA = dict(BACTERIAL_TABLE.forward_table)
AA_TO_CODONS: dict[str, list[str]] = {}
for codon, aa in CODON_TO_AA.items():
    AA_TO_CODONS.setdefault(aa, []).append(codon)
for aa in list(AA_TO_CODONS.keys()):
    AA_TO_CODONS[aa] = sorted(AA_TO_CODONS[aa])


def _extract_codon_counts_from_dna(dna: str, counter: Counter[str]) -> None:
    seq = str(dna or "").upper()
    usable = (len(seq) // 3) * 3
    for idx in range(0, usable, 3):
        codon = seq[idx : idx + 3]
        if codon in CODON_TO_AA:
            counter[codon] += 1


def _load_contig_sequences(contigs_fna: Path) -> dict[str, str]:
    return {record.id: str(record.seq).upper() for record in SeqIO.parse(str(contigs_fna), "fasta")}


def _counts_from_cds(gbk_paths: list[Path], genome_ids: list[str]) -> dict[str, Counter[str]]:
    counts: dict[str, Counter[str]] = {gid: Counter() for gid in genome_ids}
    for gbk_path in sorted(gbk_paths):
        genome_id = gbk_path.stem
        counter = counts.setdefault(genome_id, Counter())
        for record in SeqIO.parse(str(gbk_path), "genbank"):
            for feature in record.features:
                if feature.type != "CDS" or feature.location is None:
                    continue
                if feature.location.strand not in {1, -1}:
                    continue
                dna = str(feature.extract(record.seq)).upper()
                _extract_codon_counts_from_dna(dna, counter)
    return counts


def _counts_from_six_frame_highconf(
    orfs_tsv: Path,
    contigs_fna: Path,
    min_aa: int,
    max_aa: int,
    genome_ids: list[str],
) -> dict[str, Counter[str]]:
    counts: dict[str, Counter[str]] = {gid: Counter() for gid in genome_ids}
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)

    mask = (
        orfs["has_start_codon"].astype(bool)
        & orfs["stop_codon_present"].astype(bool)
        & (orfs["aa_len"].astype(int) >= int(min_aa))
        & (orfs["aa_len"].astype(int) <= int(max_aa))
    )
    filtered = orfs[mask].copy()
    if filtered.empty:
        return counts

    contigs = _load_contig_sequences(contigs_fna)
    for row in filtered.itertuples(index=False):
        contig_id = str(row.contig_id)
        genome_id = str(row.genome_id)
        if contig_id not in contigs:
            continue
        seq = contigs[contig_id][int(row.nt_start_orf) : int(row.nt_end_orf)]
        if str(row.strand) == "-":
            seq = str(Seq(seq).reverse_complement())
        _extract_codon_counts_from_dna(seq, counts.setdefault(genome_id, Counter()))
    return counts


def _profile_from_counts(counter: Counter[str], pseudocount: float) -> dict[str, object]:
    aa_probs: dict[str, dict[str, float]] = {}
    for aa in sorted(AA_TO_CODONS.keys()):
        codons = AA_TO_CODONS[aa]
        raw_weights = [float(counter.get(codon, 0)) + float(pseudocount) for codon in codons]
        denom = float(sum(raw_weights))
        if denom <= 0.0:
            uniform = 1.0 / float(len(codons))
            aa_probs[aa] = {codon: uniform for codon in codons}
        else:
            aa_probs[aa] = {codon: (raw_weights[idx] / denom) for idx, codon in enumerate(codons)}
    return {
        "total_codons": int(sum(counter.values())),
        "aa": aa_probs,
    }


def build_codon_usage(
    gbk_paths: list[Path],
    contigs_tsv: Path,
    contigs_fna: Path,
    out_json: Path,
    basis: str,
    scope: str,
    pseudocount: float,
    six_frame_min_aa: int,
    six_frame_max_aa: int,
    orfs_tsv: Path | None = None,
) -> None:
    contigs = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs)
    genome_ids = sorted({str(genome_id) for genome_id in contigs["genome_id"].astype(str).tolist()})

    basis_norm = str(basis).lower()
    if basis_norm == "cds":
        counts_by_genome = _counts_from_cds(gbk_paths=gbk_paths, genome_ids=genome_ids)
    elif basis_norm == "six_frame_highconf":
        if orfs_tsv is None:
            raise ValueError("six_frame_highconf basis requires orfs_tsv input")
        counts_by_genome = _counts_from_six_frame_highconf(
            orfs_tsv=orfs_tsv,
            contigs_fna=contigs_fna,
            min_aa=int(six_frame_min_aa),
            max_aa=int(six_frame_max_aa),
            genome_ids=genome_ids,
        )
    else:
        raise ValueError(f"Unsupported codon usage basis: {basis}")

    scope_norm = str(scope).lower()
    profiles: dict[str, dict[str, object]] = {}
    if scope_norm == "per_genome":
        for genome_id in genome_ids:
            profiles[genome_id] = _profile_from_counts(
                counts_by_genome.get(genome_id, Counter()),
                pseudocount=float(pseudocount),
            )
    elif scope_norm == "global":
        total = Counter()
        for genome_id in genome_ids:
            total.update(counts_by_genome.get(genome_id, Counter()))
        profiles["__global__"] = _profile_from_counts(total, pseudocount=float(pseudocount))
    else:
        raise ValueError(f"Unsupported codon usage scope: {scope}")

    payload = {
        "schema_version": 1,
        "genetic_table": 11,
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
        gbk_paths=[Path(path) for path in snakemake.input.gbks],
        contigs_tsv=Path(snakemake.input.contigs_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_json=Path(snakemake.output.codon_usage_json),
        basis=str(snakemake.params.basis),
        scope=str(snakemake.params.scope),
        pseudocount=float(snakemake.params.pseudocount),
        six_frame_min_aa=int(snakemake.params.six_frame_min_aa),
        six_frame_max_aa=int(snakemake.params.six_frame_max_aa),
        orfs_tsv=orfs_path,
    )
