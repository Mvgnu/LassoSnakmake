"""
License: MIT
Author: Magnus Ohle
"""

import io
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import pandas as pd
from Bio import SearchIO
from workflow.contracts.tsv import (
    validate_orf_recurrence_blast_hits_tsv,
    validate_orf_recurrence_blast_queries_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


INPUT_COLUMNS = [
    "peptide_hash",
    "peptide_seq",
    "aa_len",
    "genome_count",
    "occurrence_count",
    "recurrence_score",
]

QUERY_COLUMNS = INPUT_COLUMNS + [
    "blast_query_selected",
    "blast_representative_peptide_hash",
    "blast_representative_peptide_seq",
]

HIT_COLUMNS = [
    "query_peptide_hash",
    "query_peptide_seq",
    "query_aa_len",
    "hit_rank",
    "subject_id",
    "subject_accession",
    "subject_description",
    "evalue",
    "bitscore",
    "identities",
    "positives",
    "gaps",
    "align_len",
    "query_start",
    "query_end",
    "subject_start",
    "subject_end",
]


def _best_ungapped_window_identity(shorter: str, longer: str) -> float:
    if not shorter or not longer or len(shorter) > len(longer):
        return 0.0
    if len(shorter) == len(longer):
        matches = sum(1 for a, b in zip(shorter, longer) if a == b)
        return matches / len(shorter)
    best = 0.0
    window_len = len(shorter)
    for start in range(len(longer) - window_len + 1):
        window = longer[start : start + window_len]
        matches = sum(1 for a, b in zip(shorter, window) if a == b)
        score = matches / window_len
        if score > best:
            best = score
    return best


def select_blast_representatives(
    recurrence_df: pd.DataFrame,
    min_occurrence_count: int,
    containment_identity_fraction: float,
) -> pd.DataFrame:
    required = [
        column for column in INPUT_COLUMNS if column not in recurrence_df.columns
    ]
    if required:
        raise ValueError(f"Missing recurrence report columns: {required}")
    filtered = recurrence_df.copy()
    filtered = filtered[
        pd.to_numeric(filtered["occurrence_count"], errors="coerce")
        >= int(min_occurrence_count)
    ].copy()
    if filtered.empty:
        return pd.DataFrame(columns=QUERY_COLUMNS)
    filtered = filtered.sort_values(
        [
            "aa_len",
            "occurrence_count",
            "genome_count",
            "recurrence_score",
            "peptide_hash",
        ],
        ascending=[False, False, False, False, True],
        kind="mergesort",
    ).reset_index(drop=True)

    selected: list[dict[str, Any]] = []
    query_rows: list[dict[str, Any]] = []
    for row in filtered.to_dict(orient="records"):
        rep = None
        for candidate in selected:
            score = _best_ungapped_window_identity(
                str(row["peptide_seq"]), str(candidate["peptide_seq"])
            )
            if score >= float(containment_identity_fraction):
                rep = candidate
                break
        if rep is None:
            selected.append(row)
            rep = row
            selected_flag = True
        else:
            selected_flag = False
        query_rows.append(
            {
                **{column: row[column] for column in INPUT_COLUMNS},
                "blast_query_selected": bool(selected_flag),
                "blast_representative_peptide_hash": str(rep["peptide_hash"]),
                "blast_representative_peptide_seq": str(rep["peptide_seq"]),
            }
        )

    queries = (
        pd.DataFrame(query_rows, columns=QUERY_COLUMNS)
        .sort_values(["peptide_hash"], kind="mergesort")
        .reset_index(drop=True)
    )
    return queries


def _request_text(url: str, params: dict[str, Any]) -> str:
    payload = urllib.parse.urlencode(
        {key: value for key, value in params.items() if value is not None}
    ).encode("utf-8")
    request = urllib.request.Request(
        url,
        data=payload,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
        method="POST",
    )
    with urllib.request.urlopen(request) as response:
        return response.read().decode("utf-8")


def _submit_blast_batch(
    url: str,
    fasta_query: str,
    program: str,
    database: str,
    top_hits: int,
    tool: str,
    email: str,
) -> tuple[str, int]:
    response = _request_text(
        url,
        {
            "CMD": "Put",
            "PROGRAM": program,
            "DATABASE": database,
            "QUERY": fasta_query,
            "HITLIST_SIZE": int(top_hits),
            "TOOL": tool,
            "EMAIL": email,
        },
    )
    rid_match = re.search(r"RID = ([A-Z0-9-]+)", response)
    rtoe_match = re.search(r"RTOE = (\d+)", response)
    if rid_match is None:
        raise ValueError("NCBI BLAST submission did not return RID")
    return rid_match.group(1), int(rtoe_match.group(1)) if rtoe_match else 0


def _poll_search_ready(url: str, rid: str, tool: str, email: str) -> tuple[str, bool]:
    response = _request_text(
        url,
        {
            "CMD": "Get",
            "RID": rid,
            "FORMAT_OBJECT": "SearchInfo",
            "TOOL": tool,
            "EMAIL": email,
        },
    )
    status_match = re.search(r"Status=(\w+)", response)
    status = status_match.group(1) if status_match else "UNKNOWN"
    hits_match = re.search(r"ThereAreHits=(yes|no)", response, flags=re.IGNORECASE)
    return status, bool(hits_match and hits_match.group(1).lower() == "yes")


def _fetch_blast_xml(url: str, rid: str, top_hits: int, tool: str, email: str) -> str:
    return _request_text(
        url,
        {
            "CMD": "Get",
            "RID": rid,
            "FORMAT_TYPE": "XML2_S",
            "HITLIST_SIZE": int(top_hits),
            "TOOL": tool,
            "EMAIL": email,
        },
    )


def _batch_fasta(
    selected_queries: pd.DataFrame, batch_size: int
) -> list[tuple[pd.DataFrame, str]]:
    batches: list[tuple[pd.DataFrame, str]] = []
    for start in range(0, len(selected_queries), int(batch_size)):
        batch = selected_queries.iloc[start : start + int(batch_size)].copy()
        fasta = "".join(
            f">{row.peptide_hash}\n{row.peptide_seq}\n"
            for row in batch.itertuples(index=False)
        )
        batches.append((batch, fasta))
    return batches


def _parse_blast_xml(
    xml_text: str, query_lookup: dict[str, dict[str, Any]], top_hits: int
) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for qresult in SearchIO.parse(io.StringIO(xml_text), "blast-xml"):
        query_id = str(qresult.id)
        query_row = query_lookup.get(query_id)
        if query_row is None:
            raise ValueError(f"BLAST XML returned unexpected query id '{query_id}'")
        for hit_rank, hit in enumerate(qresult[: int(top_hits)], start=1):
            if not hit.hsps:
                continue
            hsp = hit.hsps[0]
            hits.append(
                {
                    "query_peptide_hash": query_id,
                    "query_peptide_seq": str(query_row["peptide_seq"]),
                    "query_aa_len": int(query_row["aa_len"]),
                    "hit_rank": hit_rank,
                    "subject_id": str(hit.id),
                    "subject_accession": str(getattr(hit, "accession", "") or hit.id),
                    "subject_description": str(getattr(hit, "description", "") or ""),
                    "evalue": float(hsp.evalue),
                    "bitscore": float(hsp.bitscore),
                    "identities": int(getattr(hsp, "ident_num", 0) or 0),
                    "positives": int(getattr(hsp, "pos_num", 0) or 0),
                    "gaps": int(getattr(hsp, "gap_num", 0) or 0),
                    "align_len": int(hsp.aln_span),
                    "query_start": int(hsp.query_start) + 1,
                    "query_end": int(hsp.query_end),
                    "subject_start": int(hsp.hit_start) + 1,
                    "subject_end": int(hsp.hit_end),
                }
            )
    return hits


def blast_recurrence_peptides(
    recurrence_tsv: Path,
    queries_tsv: Path,
    hits_tsv: Path,
    min_occurrence_count: int = 20,
    containment_identity_fraction: float = 0.8,
    batch_size: int = 5,
    top_hits: int = 5,
    program: str = "blastp",
    database: str = "nr",
    url: str = "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
    tool: str = "LabRotation2026",
    email: str | None = None,
    submit_interval_seconds: int = 10,
    poll_interval_seconds: int = 60,
    max_wait_minutes: int = 180,
) -> None:
    recurrence = pd.read_csv(recurrence_tsv, sep="\t")
    queries = select_blast_representatives(
        recurrence,
        min_occurrence_count=int(min_occurrence_count),
        containment_identity_fraction=float(containment_identity_fraction),
    )
    queries_tsv.parent.mkdir(parents=True, exist_ok=True)
    hits_tsv.parent.mkdir(parents=True, exist_ok=True)

    if queries.empty:
        empty_queries = pd.DataFrame(columns=QUERY_COLUMNS)
        empty_hits = pd.DataFrame(columns=HIT_COLUMNS)
        validate_orf_recurrence_blast_queries_tsv(empty_queries)
        validate_orf_recurrence_blast_hits_tsv(empty_hits)
        empty_queries.to_csv(queries_tsv, sep="\t", index=False)
        empty_hits.to_csv(hits_tsv, sep="\t", index=False)
        return

    validate_orf_recurrence_blast_queries_tsv(queries)
    queries.to_csv(queries_tsv, sep="\t", index=False)

    selected_queries = queries[queries["blast_query_selected"].astype(bool)].copy()
    if selected_queries.empty:
        empty_hits = pd.DataFrame(columns=HIT_COLUMNS)
        validate_orf_recurrence_blast_hits_tsv(empty_hits)
        empty_hits.to_csv(hits_tsv, sep="\t", index=False)
        return
    if email is None or str(email).strip() == "":
        raise ValueError("NCBI BLAST recurrence querying requires a non-empty email")

    query_lookup = {
        str(row["peptide_hash"]): row
        for row in selected_queries.to_dict(orient="records")
    }
    hit_rows: list[dict[str, Any]] = []
    for batch_index, (batch_df, fasta_query) in enumerate(
        _batch_fasta(selected_queries, int(batch_size))
    ):
        if batch_index > 0:
            time.sleep(int(submit_interval_seconds))
        batch_lookup = {
            str(row["peptide_hash"]): row for row in batch_df.to_dict(orient="records")
        }
        try:
            rid, rtoe = _submit_blast_batch(
                url=url,
                fasta_query=fasta_query,
                program=program,
                database=database,
                top_hits=int(top_hits),
                tool=tool,
                email=str(email),
            )
            if rtoe > 0:
                time.sleep(
                    min(
                        max(rtoe, int(submit_interval_seconds)),
                        int(poll_interval_seconds),
                    )
                )
            deadline = time.time() + int(max_wait_minutes) * 60
            while True:
                if time.time() > deadline:
                    raise TimeoutError(f"Timed out waiting for NCBI BLAST RID {rid}")
                status, has_hits = _poll_search_ready(
                    url, rid, tool=tool, email=str(email)
                )
                if status == "READY":
                    if has_hits:
                        xml_text = _fetch_blast_xml(
                            url,
                            rid,
                            top_hits=int(top_hits),
                            tool=tool,
                            email=str(email),
                        )
                        hit_rows.extend(
                            _parse_blast_xml(
                                xml_text,
                                query_lookup=batch_lookup,
                                top_hits=int(top_hits),
                            )
                        )
                    break
                if status in {"FAILED", "UNKNOWN"}:
                    raise RuntimeError(
                        f"NCBI BLAST search {rid} failed with status={status}"
                    )
                time.sleep(int(poll_interval_seconds))
        except Exception as exc:
            batch_ids = ",".join(batch_lookup.keys())
            print(
                f"Skipping BLAST batch {batch_index + 1} for queries={batch_ids}: {exc}",
                file=sys.stderr,
            )

    hits = pd.DataFrame(hit_rows, columns=HIT_COLUMNS).sort_values(
        ["query_peptide_hash", "hit_rank", "subject_accession"],
        kind="mergesort",
    )
    if hits.empty:
        hits = pd.DataFrame(columns=HIT_COLUMNS)
    validate_orf_recurrence_blast_hits_tsv(hits)
    hits.to_csv(hits_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    blast_recurrence_peptides(
        recurrence_tsv=Path(snakemake.input.recurrence_tsv),
        queries_tsv=Path(snakemake.output.queries_tsv),
        hits_tsv=Path(snakemake.output.hits_tsv),
        min_occurrence_count=int(snakemake.params.min_occurrence_count),
        containment_identity_fraction=float(
            snakemake.params.containment_identity_fraction
        ),
        batch_size=int(snakemake.params.batch_size),
        top_hits=int(snakemake.params.top_hits),
        program=str(snakemake.params.program),
        database=str(snakemake.params.database),
        url=str(snakemake.params.url),
        tool=str(snakemake.params.tool),
        email=None if snakemake.params.email is None else str(snakemake.params.email),
        submit_interval_seconds=int(snakemake.params.submit_interval_seconds),
        poll_interval_seconds=int(snakemake.params.poll_interval_seconds),
        max_wait_minutes=int(snakemake.params.max_wait_minutes),
    )
