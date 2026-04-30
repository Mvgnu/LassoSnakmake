"""
License: MIT
Author: Magnus Ohle
"""

import json
import sys
from pathlib import Path
from typing import TypedDict

import pandas as pd
from workflow.contracts.json_contracts import validate_holdout_summary
from workflow.contracts.tsv import validate_holdout_topk_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


class RankingTopKSummary(TypedDict):
    top1: float
    top5: float


class HoldoutMethodSummary(TypedDict):
    method: str
    ranking_topk: RankingTopKSummary


def _case_rows(frame: pd.DataFrame) -> list[dict[str, object]]:
    columns = [
        "case_id",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
        "rank",
        "rank_orf_raw",
    ]
    rows: list[dict[str, object]] = []
    for row in frame[columns].itertuples(index=False):
        rows.append(
            {
                "case_id": str(row.case_id),
                "genome_id": str(row.genome_id),
                "peptidase_accession": str(row.peptidase_accession),
                "truth_ref_id": str(row.truth_ref_id),
                "truth_peptide_seq": str(row.truth_peptide_seq),
                "rank": None if pd.isna(row.rank) else int(row.rank),
                "rank_orf_raw": None
                if pd.isna(row.rank_orf_raw)
                else int(row.rank_orf_raw),
            }
        )
    return rows


def _keyed_records(frame: pd.DataFrame) -> dict[tuple[str, str], dict[str, object]]:
    records: dict[tuple[str, str], dict[str, object]] = {}
    for row in _case_rows(frame):
        records[(str(row["case_id"]), str(row["truth_ref_id"]))] = row
    return records


def compare_holdout_summaries(
    summary_paths: list[Path], topk_paths: list[Path], out_json: Path
) -> None:
    payloads: list[HoldoutMethodSummary] = []
    for path in sorted(summary_paths, key=lambda item: str(item)):
        summary = json.loads(path.read_text(encoding="utf-8"))
        validate_holdout_summary(summary)
        payloads.append(summary)

    methods = sorted(payloads, key=lambda item: str(item["method"]))
    best_method = None
    if methods:
        best = sorted(
            methods,
            key=lambda item: (
                -float(item["ranking_topk"]["top1"]),
                -float(item["ranking_topk"]["top5"]),
                str(item["method"]),
            ),
        )[0]
        best_method = str(best["method"])

    method_topk: dict[str, pd.DataFrame] = {}
    for path in sorted(topk_paths, key=lambda item: str(item)):
        frame = pd.read_csv(path, sep="\t")
        validate_holdout_topk_tsv(frame)
        observed = sorted(frame["method"].astype(str).unique().tolist())
        if len(observed) != 1:
            raise ValueError(f"Expected exactly one method in {path}, got {observed}")
        method_topk[str(observed[0])] = frame.sort_values(
            ["case_id", "truth_ref_id"], kind="mergesort"
        ).reset_index(drop=True)

    missed_top10_by_method: dict[str, list[dict[str, object]]] = {}
    no_hit_by_method: dict[str, list[dict[str, object]]] = {}
    for method, frame in sorted(method_topk.items()):
        missed_top10_by_method[method] = _case_rows(
            frame[frame["top10"].astype(int) == 0].copy()
        )
        no_hit_by_method[method] = _case_rows(frame[frame["rank"].isna()].copy())

    top10_recovery_deltas: dict[str, list[dict[str, object]]] = {}
    compared_methods = sorted(method_topk)
    for left in compared_methods:
        for right in compared_methods:
            if left == right:
                continue
            left_records = _keyed_records(method_topk[left])
            right_records = _keyed_records(method_topk[right])
            shared_keys = sorted(set(left_records) & set(right_records))
            delta_rows: list[dict[str, object]] = []
            for key in shared_keys:
                left_row = left_records[key]
                right_row = right_records[key]
                left_rank = left_row["rank"]
                right_rank = right_row["rank"]
                left_top10 = left_rank is not None and int(left_rank) <= 10
                right_top10 = right_rank is not None and int(right_rank) <= 10
                if not left_top10 or right_top10:
                    continue
                delta_rows.append(
                    {
                        "case_id": str(left_row["case_id"]),
                        "genome_id": str(left_row["genome_id"]),
                        "peptidase_accession": str(left_row["peptidase_accession"]),
                        "truth_ref_id": str(left_row["truth_ref_id"]),
                        "truth_peptide_seq": str(left_row["truth_peptide_seq"]),
                        "recovered_by": str(left),
                        "missed_by": str(right),
                        "rank_recovered_by": int(left_rank),
                        "rank_missed_by": None
                        if right_rank is None
                        else int(right_rank),
                    }
                )
            top10_recovery_deltas[f"{left}_vs_{right}"] = delta_rows

    compare = {
        "methods": methods,
        "best_method_by_top1": best_method,
        "method_count": int(len(methods)),
        "missed_top10_by_method": missed_top10_by_method,
        "no_hit_by_method": no_hit_by_method,
        "top10_recovery_deltas": top10_recovery_deltas,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(compare, indent=2, sort_keys=True), encoding="utf-8")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    summary_paths = [Path(path) for path in snakemake.input.summaries]
    topk_paths = [Path(path) for path in snakemake.input.topk]
    compare_holdout_summaries(
        summary_paths=summary_paths,
        topk_paths=topk_paths,
        out_json=Path(snakemake.output.compare_json),
    )
