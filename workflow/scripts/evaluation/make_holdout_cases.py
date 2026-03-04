import hashlib
import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from workflow.contracts.tsv import (
    validate_cds_features_tsv,
    validate_contigs_tsv,
    validate_precursor_dataset_tsv,
    validate_holdout_cases_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
    match = re.search(r"[A-Za-z][A-Za-z0-9]*_[0-9]+", text)
    if match:
        return _normalize_accession(match.group(0))
    return ""


def _hash_truth_seqs(sequences: set[str]) -> str:
    joined = "\n".join(
        sorted({str(seq).upper() for seq in sequences if str(seq).strip()})
    )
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


def _resolve_case_window(
    *,
    search_scope: str,
    locus_start: int,
    locus_end: int,
    contig_len_nt: int,
    window_nt: int,
) -> tuple[int, int]:
    if search_scope == "oracle_window":
        window_start = max(0, int(locus_start) - int(window_nt))
        window_end = min(int(contig_len_nt), int(locus_end) + int(window_nt))
    elif search_scope == "genome_wide":
        window_start = 0
        window_end = int(contig_len_nt)
    else:
        raise ValueError(
            "Unsupported evaluation_holdout.search_scope: "
            f"{search_scope} (expected oracle_window|genome_wide)"
        )

    if window_end <= window_start:
        raise ValueError(
            f"Resolved invalid holdout window [{window_start}, {window_end})"
        )
    if window_start > int(locus_start) or window_end < int(locus_end):
        raise ValueError(
            "Resolved holdout window must cover the core locus interval"
        )
    return int(window_start), int(window_end)


def _dataset_candidate_interval(row: pd.Series) -> tuple[int, int]:
    nt_start_core = int(row["nt_start_core"])
    nt_end_core = int(row["nt_end_core"])
    nterm_extension_aa = int(row["nterm_extension_aa"])
    cterm_extension_aa = int(row["cterm_extension_aa"])
    strand = str(row["strand"])

    if strand == "+":
        locus_start = nt_start_core - nterm_extension_aa * 3
        locus_end = nt_end_core + cterm_extension_aa * 3
    elif strand == "-":
        locus_start = nt_start_core - cterm_extension_aa * 3
        locus_end = nt_end_core + nterm_extension_aa * 3
    else:
        raise ValueError(
            f"Unsupported strand '{strand}' in dataset row while building holdout cases"
        )
    if locus_end <= locus_start:
        raise ValueError(
            f"Invalid dataset-derived candidate interval [{locus_start}, {locus_end})"
        )
    return int(locus_start), int(locus_end)


def build_holdout_cases(
    *,
    validated_faa: Path | None = None,
    dataset_tsv: Path | None = None,
    contigs_tsv: Path,
    cds_tsv: Path,
    out_tsv: Path,
    window_nt: int,
    limit_gbks: int,
    limit_loci: int,
    truth_source: str = "validated_faa",
    search_scope: str = "oracle_window",
) -> None:
    truth_source_norm = str(truth_source).strip().lower()
    if truth_source_norm not in {"validated_faa", "dataset"}:
        raise ValueError(
            f"Unsupported evaluation_holdout.truth_source: {truth_source}"
        )
    search_scope_norm = str(search_scope).strip().lower()
    if search_scope_norm not in {"oracle_window", "genome_wide"}:
        raise ValueError(
            "Unsupported evaluation_holdout.search_scope: "
            f"{search_scope} (expected oracle_window|genome_wide)"
        )

    contigs = pd.read_csv(contigs_tsv, sep="\t")
    validate_contigs_tsv(contigs)
    contig_len = {
        str(row.contig_id): int(row.contig_len_nt)
        for row in contigs.itertuples(index=False)
    }

    rows: list[dict[str, object]] = []
    accession_to_truth: dict[str, set[str]] = {}

    if truth_source_norm == "dataset":
        if dataset_tsv is None:
            raise ValueError(
                "evaluation_holdout.truth_source=dataset requires dataset_tsv input"
            )
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)

        if int(limit_gbks) > 0:
            genomes = sorted(set(dataset["genome_id"].astype(str).tolist()))
            keep = set(genomes[: int(limit_gbks)])
            dataset = dataset[dataset["genome_id"].astype(str).isin(keep)].copy()

        for row in dataset.itertuples(index=False):
            accession = str(row.anchor_id)
            accession_to_truth.setdefault(accession, set()).add(
                str(row.peptide_seq).upper()
            )

        for row in dataset.itertuples(index=False):
            accession = str(row.anchor_id)
            genome_id = str(row.genome_id)
            contig_id = str(row.contig_id)
            if contig_id not in contig_len:
                raise ValueError(
                    "Dataset holdout case references contig_id missing from contigs.tsv: "
                    f"{contig_id}"
                )
            record_id = contig_id
            row_series = pd.Series(row._asdict())
            locus_start, locus_end = _dataset_candidate_interval(row_series)

            # Dataset truth source defines locus from peptide coordinates.
            # Evaluation retrieval window is derived from bench scope/config.
            window_start, window_end = _resolve_case_window(
                search_scope=search_scope_norm,
                locus_start=locus_start,
                locus_end=locus_end,
                contig_len_nt=int(contig_len[contig_id]),
                window_nt=int(window_nt),
            )
            rows.append(
                {
                    "case_id": _case_id(
                        accession=accession,
                        genome_id=genome_id,
                        contig_id=contig_id,
                        record_id=record_id,
                        locus_start=locus_start,
                        locus_end=locus_end,
                    ),
                    "peptidase_accession": accession,
                    "genome_id": genome_id,
                    "contig_id": contig_id,
                    "record_id": record_id,
                    "locus_start": locus_start,
                    "locus_end": locus_end,
                    "window_start": window_start,
                    "window_end": window_end,
                    "truth_seqs_hash": _hash_truth_seqs(accession_to_truth[accession]),
                }
            )
    else:
        if validated_faa is None:
            raise ValueError(
                "evaluation_holdout.truth_source=validated_faa requires validated_faa input"
            )
        invalid_headers: list[str] = []
        for record in SeqIO.parse(str(validated_faa), "fasta"):
            acc = _extract_pep_accession(str(record.description))
            if not acc:
                invalid_headers.append(str(record.description))
            else:
                accession_to_truth.setdefault(acc, set()).add(str(record.seq).upper())
        if invalid_headers:
            example = invalid_headers[0]
            raise ValueError(
                "Validated FASTA contains records without parseable peptidase accession "
                f"(expected pep=... in header). Example header: {example}"
            )
        if not accession_to_truth:
            raise ValueError(
                "No peptidase accessions were parsed from validated FASTA headers"
            )

        cds = pd.read_csv(cds_tsv, sep="\t")
        validate_cds_features_tsv(cds)

        source_paths = sorted(
            {str(path) for path in contigs["source_path"].astype(str).tolist()}
        )
        if int(limit_gbks) > 0:
            source_paths = source_paths[: int(limit_gbks)]
        source_path_set = set(source_paths)
        if source_path_set:
            cds = cds[cds["source_path"].astype(str).isin(source_path_set)].copy()

        targets = set(accession_to_truth.keys())
        for row in cds.itertuples(index=False):
            contig_id = str(row.contig_id)
            if contig_id not in contig_len:
                raise ValueError(
                    "CDS holdout case references contig_id missing from contigs.tsv: "
                    f"{contig_id}"
                )
            acc = _normalize_accession(str(row.protein_id or ""))
            if acc in targets:
                genome_id = str(row.genome_id)
                record_id = str(row.record_id)
                locus_start = int(row.nt_start_cds)
                locus_end = int(row.nt_end_cds)
                window_start, window_end = _resolve_case_window(
                    search_scope=search_scope_norm,
                    locus_start=locus_start,
                    locus_end=locus_end,
                    contig_len_nt=int(contig_len[contig_id]),
                    window_nt=int(window_nt),
                )
                rows.append(
                    {
                        "case_id": _case_id(
                            accession=acc,
                            genome_id=genome_id,
                            contig_id=contig_id,
                            record_id=record_id,
                            locus_start=locus_start,
                            locus_end=locus_end,
                        ),
                        "peptidase_accession": acc,
                        "genome_id": genome_id,
                        "contig_id": contig_id,
                        "record_id": record_id,
                        "locus_start": locus_start,
                        "locus_end": locus_end,
                        "window_start": int(window_start),
                        "window_end": int(window_end),
                        "truth_seqs_hash": _hash_truth_seqs(accession_to_truth[acc]),
                    }
                )

    if not rows:
        raise ValueError(
            "Holdout case generation produced zero rows. Check truth source accessions "
            "and ingest CDS coverage for the selected genome scope."
        )
    df = pd.DataFrame(rows)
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
    source = str(snakemake.params.truth_source)
    validated_faa_path: Path | None = None
    dataset_tsv_path: Path | None = None
    if source == "validated_faa":
        validated_faa_path = Path(snakemake.input.validated_faa)
    elif source == "dataset":
        dataset_tsv_path = Path(snakemake.input.dataset_tsv)
    build_holdout_cases(
        validated_faa=validated_faa_path,
        dataset_tsv=dataset_tsv_path,
        contigs_tsv=Path(snakemake.input.contigs_tsv),
        cds_tsv=Path(snakemake.input.cds_tsv),
        out_tsv=Path(snakemake.output.cases_tsv),
        window_nt=int(snakemake.params.window_nt),
        limit_gbks=int(snakemake.params.limit_gbks),
        limit_loci=int(snakemake.params.limit_loci),
        truth_source=source,
        search_scope=str(snakemake.params.search_scope),
    )
