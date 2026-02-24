import hashlib
from pathlib import Path
import re
import sys

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_contigs_tsv, validate_holdout_cases_tsv


def _normalize_accession(value: str) -> str:
    raw = str(value or "").strip()
    if not raw:
        return ""
    if "." in raw:
        base, suffix = raw.rsplit(".", 1)
        if suffix.isdigit():
            raw = base
    return raw


def _extract_pep_accession(name: str) -> str:
    text = str(name or "")
    for part in text.split("|"):
        if part.startswith("pep="):
            return _normalize_accession(part.split("=", 1)[1])
    match = re.search(r"[A-Z]{2,5}_[0-9]+(?:\.[0-9]+)?", text)
    if match:
        return _normalize_accession(match.group(0))
    return ""


def _hash_truth_seqs(sequences: set[str]) -> str:
    joined = "\n".join(sorted({str(seq).upper() for seq in sequences if str(seq).strip()}))
    return hashlib.sha256(joined.encode("utf-8")).hexdigest()


def _case_id(
    accession: str,
    genome_id: str,
    contig_id: str,
    record_id: str,
    locus_start: int,
    locus_end: int,
) -> str:
    token = "|".join(
        [
            str(accession),
            str(genome_id),
            str(contig_id),
            str(record_id),
            str(int(locus_start)),
            str(int(locus_end)),
        ]
    )
    return hashlib.blake2b(token.encode("utf-8"), digest_size=16).hexdigest()


def build_holdout_cases(
    validated_faa: Path,
    contigs_tsv: Path,
    out_tsv: Path,
    window_nt: int,
    limit_gbks: int,
    limit_loci: int,
) -> None:
    accession_to_truth: dict[str, set[str]] = {}
    for record in SeqIO.parse(str(validated_faa), "fasta"):
        acc = _extract_pep_accession(str(record.description))
        if not acc:
            continue
        accession_to_truth.setdefault(acc, set()).add(str(record.seq).upper())
    if not accession_to_truth:
        raise ValueError("No peptidase accessions were parsed from validated FASTA headers")

    contigs = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs)
    contig_len = {str(row.contig_id): int(row.contig_len_nt) for row in contigs.itertuples(index=False)}

    source_paths = sorted({str(path) for path in contigs["source_path"].astype(str).tolist()})
    if int(limit_gbks) > 0:
        source_paths = source_paths[: int(limit_gbks)]

    targets = set(accession_to_truth.keys())
    rows: list[dict[str, object]] = []
    for gbk_path_text in source_paths:
        gbk_path = Path(gbk_path_text)
        genome_id = gbk_path.stem
        for record in SeqIO.parse(str(gbk_path), "genbank"):
            contig_local = str(record.id or record.name)
            contig_id = f"{genome_id}::{contig_local}"
            if contig_id not in contig_len:
                continue
            for feature in record.features:
                if feature.type != "CDS" or feature.location is None:
                    continue
                protein_id = feature.qualifiers.get("protein_id", [None])[0]
                acc = _normalize_accession(str(protein_id or ""))
                if acc not in targets:
                    continue
                locus_start = int(feature.location.start)
                locus_end = int(feature.location.end)
                if locus_end <= locus_start:
                    continue
                window_start = max(0, locus_start - int(window_nt))
                window_end = min(int(contig_len[contig_id]), locus_end + int(window_nt))
                rows.append(
                    {
                        "case_id": _case_id(
                            accession=acc,
                            genome_id=genome_id,
                            contig_id=contig_id,
                            record_id=str(record.id),
                            locus_start=locus_start,
                            locus_end=locus_end,
                        ),
                        "peptidase_accession": acc,
                        "genome_id": genome_id,
                        "contig_id": contig_id,
                        "record_id": str(record.id),
                        "locus_start": locus_start,
                        "locus_end": locus_end,
                        "window_start": int(window_start),
                        "window_end": int(window_end),
                        "truth_seqs_hash": _hash_truth_seqs(accession_to_truth[acc]),
                    }
                )

    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(
            columns=[
                "case_id",
                "peptidase_accession",
                "genome_id",
                "contig_id",
                "record_id",
                "locus_start",
                "locus_end",
                "window_start",
                "window_end",
                "truth_seqs_hash",
            ]
        )
    else:
        df = df.drop_duplicates(subset=["case_id"]).sort_values(
            [
                "peptidase_accession",
                "genome_id",
                "contig_id",
                "locus_start",
                "locus_end",
                "record_id",
                "case_id",
            ],
            kind="mergesort",
        )
        if int(limit_loci) > 0:
            df = df.head(int(limit_loci))
        df = df.sort_values(["case_id"], kind="mergesort")

    validate_holdout_cases_tsv(df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    build_holdout_cases(
        validated_faa=Path(snakemake.input.validated_faa),
        contigs_tsv=Path(snakemake.input.contigs_tsv),
        out_tsv=Path(snakemake.output.cases_tsv),
        window_nt=int(snakemake.params.window_nt),
        limit_gbks=int(snakemake.params.limit_gbks),
        limit_loci=int(snakemake.params.limit_loci),
    )
