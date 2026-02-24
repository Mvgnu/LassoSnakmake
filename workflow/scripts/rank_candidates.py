
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_ranked_candidates_tsv
from workflow.contracts.tsv import (
    validate_esm_scores_tsv,
    validate_hmm_scores_tsv,
    validate_precursor_dataset_tsv,
    validate_rules_scores_tsv,
)


def _maybe_load(path: Any) -> pd.DataFrame | None:
    if path is None:
        return None
    if isinstance(path, (list, tuple)):
        if not path:
            return None
        path = path[0]
    target = Path(str(path))
    if not target.exists():
        return None
    return pd.read_csv(target, sep="\t")


def rank_candidates(snakemake: Any) -> None:
    base_tsv = Path(snakemake.input.base_tsv)
    out_tsv = Path(snakemake.output.tsv)

    df = pd.read_csv(base_tsv, sep="\t").sort_values(["candidate_id"], kind="mergesort")
    validate_precursor_dataset_tsv(df)

    optional_inputs = {
        "hmm_tsv": "candidate_id",
        "rules_tsv": "candidate_id",
        "esm_tsv": "candidate_id",
    }

    for input_key, merge_key in optional_inputs.items():
        raw_path = getattr(snakemake.input, input_key, None)
        score_df = _maybe_load(raw_path)
        if score_df is not None and merge_key in score_df.columns:
            if input_key == "hmm_tsv":
                validate_hmm_scores_tsv(score_df)
            elif input_key == "rules_tsv":
                validate_rules_scores_tsv(score_df)
            elif input_key == "esm_tsv":
                validate_esm_scores_tsv(score_df)
            df = df.merge(score_df, on=merge_key, how="left")

    min_rule_score = snakemake.params.get("min_rule_score", None)
    if min_rule_score is not None and "rule_score" in df.columns:
        df = df[df["rule_score"].astype(float) >= float(min_rule_score)]

    weights = dict(snakemake.params.get("weights", {}))
    score_cols = [
        col
        for col in ["hmm_hit", "rule_score", "esm_similarity_score"]
        if col in df.columns
    ]

    composite = np.zeros((len(df),), dtype=np.float64)
    for col in score_cols:
        weight = float(weights.get(col, 1.0))
        values = df[col]
        if col == "hmm_hit":
            values = values.fillna(False).astype(bool).astype(float)
        else:
            values = pd.to_numeric(values, errors="coerce").fillna(0.0)
        composite += weight * values.to_numpy(dtype=np.float64)

    df["composite_score"] = composite
    df = df.sort_values(["composite_score", "candidate_id"], ascending=[False, True], kind="mergesort")

    top_n = int(snakemake.params.get("top_n", 0) or 0)
    if top_n > 0:
        df = df.head(top_n)

    df = df.reset_index(drop=True)
    df["candidate_rank"] = np.arange(1, len(df) + 1)

    # Stable output columns: core ranking fields first.
    rank_front = ["candidate_id", "candidate_rank", "composite_score"]
    remaining = [column for column in df.columns if column not in rank_front]
    df = df[rank_front + remaining]
    df = df.sort_values(["candidate_rank", "candidate_id"], kind="mergesort")

    validate_ranked_candidates_tsv(df[rank_front])

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    rank_candidates(snakemake)
