"""
License: MIT
Author: Magnus Ohle
"""

import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from workflow.contracts.tsv import (
    validate_blast_orf_scores_tsv,
    validate_precursor_dataset_tsv,
)
from workflow.scripts.scoring.common import load_orf_shard, write_orf_fasta

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _clean_peptide(seq: str) -> str:
    return str(seq).strip().upper().replace("*", "")


def _normalize_accession(value: str) -> str:
    raw = str(value or "").strip()
    if not raw:
        return ""
    if "." in raw:
        base, suffix = raw.rsplit(".", 1)
        if suffix.isdigit():
            raw = base
    return raw


def _extract_pep_accession(text: str) -> str:
    raw = str(text or "")
    for part in raw.split("|"):
        if part.startswith("pep="):
            return _normalize_accession(part.split("=", 1)[1])
    match = re.search(r"[A-Za-z][A-Za-z0-9]*_[0-9]+", raw)
    if match:
        return _normalize_accession(match.group(0))
    return ""


def _records_from_dataset(dataset_tsv: Path) -> list[tuple[str, str, str]]:
    dataset = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(dataset)
    ordered = dataset.sort_values(["candidate_id"], kind="mergesort")
    records: list[tuple[str, str, str]] = []
    for row in ordered.itertuples(index=False):
        seq = _clean_peptide(str(row.peptide_seq))
        if not seq:
            raise ValueError(
                "BLAST scoring dataset contains empty peptide sequence for "
                f"candidate_id={str(row.candidate_id)}"
            )
        group_id = str(row.source_locus_id).strip() or str(row.candidate_id)
        records.append((str(row.candidate_id), seq, group_id))
    return records


def _records_from_fasta(reference_faa: Path) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    for rec in SeqIO.parse(str(reference_faa), "fasta"):
        seq = _clean_peptide(str(rec.seq))
        if not seq:
            raise ValueError(
                "BLAST scoring FASTA contains empty peptide sequence for "
                f"record_id={str(rec.id)}"
            )
        group_id = _extract_pep_accession(str(rec.description)) or str(rec.id)
        records.append((str(rec.id), seq, group_id))
    records.sort(key=lambda item: item[0])
    return records


def _write_reference_faa(records: list[tuple[str, str, str]], out_faa: Path) -> None:
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    with out_faa.open("w", encoding="utf-8") as handle:
        for ref_id, seq, _group_id in records:
            handle.write(f">{ref_id}\n{seq}\n")


def _run_blastp(
    query_faa: Path,
    subject_faa: Path,
    out_tsv: Path,
    blastp_bin: str,
    max_target_seqs: int,
) -> None:
    cmd = [
        str(blastp_bin),
        "-query",
        str(query_faa),
        "-subject",
        str(subject_faa),
        "-seg",
        "no",
        "-num_threads",
        "1",
        "-max_target_seqs",
        str(int(max_target_seqs)),
        "-outfmt",
        "6 qseqid sseqid bitscore evalue",
    ]
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8") as handle:
        subprocess.run(cmd, check=True, stdout=handle)


def _top_n_mean(values: list[float], top_n: int) -> float:
    if not values:
        return 0.0
    # use set top_n k but limited by available number of values
    k = max(1, min(int(top_n), len(values)))
    chosen = sorted(values, reverse=True)[:k]
    return float(sum(chosen) / len(chosen))


def score_blast_orfs(
    orfs_tsv: Path,
    genome_id: str,
    out_tsv: Path,
    reference_source: str,
    blast_top_n: int,
    blastp_bin: str = "blastp",
    blast_max_target_seqs: int = 0,
    dataset_tsv: Path | None = None,
    reference_faa: Path | None = None,
) -> None:
    orfs = load_orf_shard(orfs_tsv=orfs_tsv, genome_id=genome_id)

    source_norm = str(reference_source).strip().lower()
    if source_norm == "dataset":
        if dataset_tsv is None:
            raise ValueError("dataset reference source requires dataset_tsv")
        reference_records = _records_from_dataset(dataset_tsv)
    elif source_norm == "validated_faa":
        if reference_faa is None:
            raise ValueError("validated_faa reference source requires reference_faa")
        reference_records = _records_from_fasta(reference_faa)
    else:
        raise ValueError(
            f"Unsupported scoring.reference_source value for BLAST retrieval: {reference_source}"
        )
    if not reference_records:
        raise ValueError("No reference peptides available for BLAST scoring")

    work_dir = out_tsv.parent / ".blast_score"
    query_faa = work_dir / f"{genome_id}.orfs.faa"
    subject_faa = work_dir / "references.faa"
    blast_out = work_dir / f"{genome_id}.blast.tsv"
    write_orf_fasta(orfs=orfs, out_faa=query_faa)
    _write_reference_faa(reference_records, subject_faa)
    max_target_seqs = int(blast_max_target_seqs)
    if max_target_seqs <= 0:
        max_target_seqs = len(reference_records)
    _run_blastp(
        query_faa=query_faa,
        subject_faa=subject_faa,
        out_tsv=blast_out,
        blastp_bin=blastp_bin,
        max_target_seqs=max_target_seqs,
    )

    ref_group_by_id = {ref_id: group_id for ref_id, _seq, group_id in reference_records}
    best_by_orf_group: dict[str, dict[str, tuple[float, float, str]]] = {}
    best_single: dict[str, tuple[float, float, str]] = {}
    for raw in blast_out.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != 4:
            raise ValueError(f"Malformed blastp outfmt 6 line: {line}")
        qseqid, sseqid, bitscore_str, evalue_str = fields
        group_id = ref_group_by_id.get(str(sseqid))
        if group_id is None:
            continue
        bitscore = float(bitscore_str)
        evalue = float(evalue_str)

        per_group = best_by_orf_group.setdefault(str(qseqid), {})
        prev_group = per_group.get(group_id)
        if (
            prev_group is None
            or bitscore > prev_group[0]
            or (bitscore == prev_group[0] and evalue < prev_group[1])
        ):
            per_group[group_id] = (bitscore, evalue, str(sseqid))

        prev_single = best_single.get(str(qseqid))
        if (
            prev_single is None
            or bitscore > prev_single[0]
            or (bitscore == prev_single[0] and evalue < prev_single[1])
        ):
            best_single[str(qseqid)] = (bitscore, evalue, str(sseqid))

    rows: list[dict[str, object]] = []
    for row in orfs.itertuples(index=False):
        orf_id = str(row.orf_id)
        best = best_single.get(orf_id)
        grouped = best_by_orf_group.get(orf_id, {})
        rows.append(
            {
                "orf_id": orf_id,
                "genome_id": str(row.genome_id),
                "contig_id": str(row.contig_id),
                "strand": str(row.strand),
                "frame": int(row.frame),
                "nt_start_orf": int(row.nt_start_orf),
                "nt_end_orf": int(row.nt_end_orf),
                "peptide_seq": str(row.peptide_seq),
                "blast_bitscore": "" if best is None else float(best[0]),
                "blast_evalue": "" if best is None else float(best[1]),
                "blast_best_match_id": "" if best is None else str(best[2]),
                "blast_top_n_mean_similarity": ""
                if not grouped
                else _top_n_mean(
                    [item[0] for item in grouped.values()], int(blast_top_n)
                ),
            }
        )

    out_df = pd.DataFrame(rows).sort_values(
        ["genome_id", "contig_id", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    validate_blast_orf_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


_snakemake_obj = globals().get("snakemake")
if _snakemake_obj is not None:
    log_entries = getattr(_snakemake_obj, "log", [])
    if log_entries:
        sys.stderr = sys.stdout = open(str(log_entries[0]), "w", encoding="utf-8")
    dataset_path_raw = getattr(getattr(_snakemake_obj, "input"), "dataset_tsv", None)
    reference_faa_raw = getattr(getattr(_snakemake_obj, "input"), "reference_faa", None)
    dataset_path = (
        None if dataset_path_raw in (None, []) else Path(str(dataset_path_raw))
    )
    reference_faa_path = (
        None if reference_faa_raw in (None, []) else Path(str(reference_faa_raw))
    )
    score_blast_orfs(
        orfs_tsv=Path(str(getattr(getattr(_snakemake_obj, "input"), "orfs_tsv"))),
        genome_id=str(getattr(getattr(_snakemake_obj, "wildcards"), "genome_id")),
        out_tsv=Path(str(getattr(getattr(_snakemake_obj, "output"), "tsv"))),
        reference_source=str(
            getattr(getattr(_snakemake_obj, "params"), "reference_source")
        ),
        blast_top_n=int(getattr(getattr(_snakemake_obj, "params"), "blast_top_n")),
        blastp_bin=str(getattr(getattr(_snakemake_obj, "params"), "blastp_bin")),
        blast_max_target_seqs=int(
            getattr(getattr(_snakemake_obj, "params"), "blast_max_target_seqs")
        ),
        dataset_tsv=dataset_path,
        reference_faa=reference_faa_path,
    )
