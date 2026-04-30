"""
License: MIT
Author: Magnus Ohle
"""

import hashlib
import re
import sqlite3
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from workflow.contracts.ids import peptide_hash
from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite
from workflow.contracts.tsv import (
    validate_cds_features_tsv,
    validate_holdout_cases_tsv,
    validate_precursor_dataset_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


# Standard across the codebase, here not strictly necessary
def _normalize_accession(value: str) -> str:
    raw = str(value or "").strip()
    if not raw:
        return ""
    if "." in raw:
        base, suffix = raw.rsplit(".", 1)
        if suffix.isdigit():
            raw = base
    return raw


# parse from fasta and regex search with normalised accession
def _extract_pep_accession(name: str) -> str:
    text = str(name or "")
    for part in text.split("|"):
        if part.startswith("pep="):
            return _normalize_accession(part.split("=", 1)[1])
    match = re.search(r"[A-Za-z][A-Za-z0-9]*_[0-9]+", text)
    if match:
        return _normalize_accession(match.group(0))
    return ""


# hashing helper makes case id for tracking
def _case_id(genome_id: str, peptidase_accession: str) -> str:
    payload = f"{str(genome_id)}::{str(peptidase_accession)}"
    return hashlib.blake2b(payload.encode("utf-8"), digest_size=16).hexdigest()


# thin helper, but avoids heavy nesting later
def _truth_ref_id_from_fasta(accession: str, ordinal: int) -> str:
    return f"validated={accession}|seq={int(ordinal)}"


# Helper to avoid collision of imported function peptide_hash and variable name "peptide_hash"
def _truth_peptide_hash(peptide_seq: str) -> str:
    return peptide_hash(str(peptide_seq))


def _matching_genomes_for_peptide(orf_db: Path, peptide_seq: str) -> list[str]:
    peptide_hash = _truth_peptide_hash(peptide_seq)
    # fetch genome ids using peptide sequences and their hashes
    with sqlite3.connect(orf_db) as conn:
        rows = conn.execute(
            """
            SELECT DISTINCT genome_id
            FROM orfs
            WHERE peptide_hash = ? AND peptide_seq = ?
            ORDER BY genome_id ASC
            """,
            (peptide_hash, str(peptide_seq)),
        ).fetchall()
    return [str(row[0]) for row in rows]


# TODO: remove wildcard input, ruff is rough
def build_holdout_cases(
    *,
    validated_faa: Path | None = None,
    dataset_tsv: Path | None = None,
    orf_db: Path | None = None,
    cds_tsv: Path,
    out_tsv: Path,
    window_nt: int,
    limit_gbks: int,
    limit_loci: int,
    truth_source: str = "validated_faa",
    search_scope: str = "genome_wide",
) -> None:
    truth_source_norm = str(truth_source).strip().lower()
    if truth_source_norm not in {"validated_faa", "dataset"}:
        raise ValueError(f"Unsupported evaluation_holdout.truth_source: {truth_source}")
    search_scope_norm = str(search_scope).strip().lower()
    if search_scope_norm != "genome_wide":
        raise ValueError(
            "evaluation_holdout genome-holdout mode requires "
            "evaluation_holdout.search_scope=genome_wide"
        )
    _ = int(window_nt)

    rows: list[dict[str, object]] = []

    if truth_source_norm == "dataset":
        # fails laud on missing inpuat
        if dataset_tsv is None or orf_db is None:
            raise ValueError(
                "evaluation_holdout.truth_source=dataset requires dataset_tsv and orf_db inputs"
            )
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        validate_orf_index_sqlite(orf_db)

        dataset_records = dataset.sort_values(["candidate_id"], kind="mergesort")
        matched_rows: list[dict[str, object]] = []
        for truth_row in dataset_records.itertuples(index=False):
            peptide_seq = str(truth_row.peptide_seq)
            # genomes where "truthy" peptides are found fetching
            matching_genomes = _matching_genomes_for_peptide(orf_db, peptide_seq)
            for genome_id in matching_genomes:
                matched_rows.append(
                    {
                        "case_id": _case_id(genome_id, str(truth_row.anchor_id)),
                        "genome_id": genome_id,
                        "peptidase_accession": str(truth_row.anchor_id),
                        "truth_ref_id": f"candidate={str(truth_row.candidate_id)}",
                        "truth_peptide_seq": peptide_seq,
                        "truth_peptide_hash": _truth_peptide_hash(peptide_seq),
                    }
                )
        rows = matched_rows
    # this path is taken when the truth peptide dataset is brought by the "user"
    else:
        if validated_faa is None:
            raise ValueError(
                "evaluation_holdout.truth_source=validated_faa requires validated_faa input"
            )
        cds = pd.read_csv(cds_tsv, sep="\t")
        validate_cds_features_tsv(cds)

        truth_records: list[tuple[str, str, str]] = []
        accession_ordinals: dict[str, int] = {}
        invalid_headers: list[str] = []
        for record in SeqIO.parse(str(validated_faa), "fasta"):
            accession = _extract_pep_accession(str(record.description))
            if not accession:
                invalid_headers.append(str(record.description))
                continue
            ordinal = accession_ordinals.get(accession, 0) + 1
            accession_ordinals[accession] = ordinal
            truth_records.append(
                (
                    accession,
                    _truth_ref_id_from_fasta(accession, ordinal),
                    str(record.seq).upper(),
                )
            )
        if invalid_headers:
            raise ValueError(
                "Validated FASTA contains records without parseable peptidase accession "
                f"(expected pep=... in header). Example header: {invalid_headers[0]}"
            )

        cds_by_accession = {
            _normalize_accession(str(row.protein_id or "")): row
            for row in cds.itertuples(index=False)
            if _normalize_accession(str(row.protein_id or ""))
        }
        for accession, truth_ref_id, peptide_seq in truth_records:
            cds_row = cds_by_accession.get(accession)
            if cds_row is None:
                continue
            genome_id = str(cds_row.genome_id)
            rows.append(
                {
                    "case_id": _case_id(genome_id, accession),
                    "genome_id": genome_id,
                    "peptidase_accession": accession,
                    "truth_ref_id": truth_ref_id,
                    "truth_peptide_seq": peptide_seq,
                    "truth_peptide_hash": _truth_peptide_hash(peptide_seq),
                }
            )

    if not rows:
        raise ValueError(
            "Holdout case generation produced zero rows. Check truth mappings into the target genome set."
        )

    df = pd.DataFrame(rows).drop_duplicates(subset=["case_id", "truth_ref_id"])
    df = df.sort_values(
        ["genome_id", "peptidase_accession", "truth_ref_id"],
        kind="mergesort",
    )

    if int(limit_gbks) > 0:
        keep_genomes = sorted(df["genome_id"].astype(str).unique().tolist())[
            : int(limit_gbks)
        ]
        df = df[df["genome_id"].astype(str).isin(set(keep_genomes))].copy()
    if int(limit_loci) > 0:
        df = (
            df.groupby("genome_id", sort=False, group_keys=False)
            .head(int(limit_loci))
            .copy()
        )

    if df.empty:
        raise ValueError(
            "Holdout case generation became empty after applying limit_gbks/limit_loci"
        )

    df = df.sort_values(
        ["case_id", "peptidase_accession", "truth_ref_id"],
        kind="mergesort",
    ).reset_index(drop=True)
    validate_holdout_cases_tsv(df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_tsv, sep="\t", index=False)


_snakemake = globals().get("snakemake")

if _snakemake is not None:
    if _snakemake.log:
        sys.stderr = sys.stdout = open(_snakemake.log[0], "w", encoding="utf-8")
    source = str(_snakemake.params.truth_source)
    validated_faa_path: Path | None = None
    dataset_tsv_path: Path | None = None
    orf_db_path: Path | None = None
    if source == "validated_faa":
        validated_faa_path = Path(_snakemake.input.validated_faa)
    elif source == "dataset":
        dataset_tsv_path = Path(_snakemake.input.dataset_tsv)
        orf_db_path = Path(_snakemake.input.orf_db)
    build_holdout_cases(
        validated_faa=validated_faa_path,
        dataset_tsv=dataset_tsv_path,
        orf_db=orf_db_path,
        cds_tsv=Path(_snakemake.input.cds_tsv),
        out_tsv=Path(_snakemake.output.cases_tsv),
        window_nt=int(_snakemake.params.window_nt),
        limit_gbks=int(_snakemake.params.limit_gbks),
        limit_loci=int(_snakemake.params.limit_loci),
        truth_source=source,
        search_scope=str(_snakemake.params.search_scope),
    )
