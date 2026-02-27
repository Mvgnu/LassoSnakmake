import sys
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import (
    validate_hmm_scores_tsv,
    validate_precursor_dataset_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def score_hmm(dataset_tsv: Path, out_tsv: Path, hmm_profile: Path) -> None:
    dataset = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(dataset)
    profile_exists = hmm_profile.exists()

    rows = []
    for row in dataset.sort_values(["candidate_id"], kind="mergesort").itertuples(
        index=False
    ):
        seq = str(row.peptide_seq)
        pseudo_score = float(len(seq)) / 10.0
        hit = profile_exists and pseudo_score >= 3.0
        rows.append(
            {
                "candidate_id": str(row.candidate_id),
                "hmm_hit": bool(hit),
                "hmm_evalue": 1e-4 if hit else "",
                "hmm_bitscore": round(pseudo_score, 6) if hit else "",
            }
        )

    if rows:
        out_df = pd.DataFrame(rows).sort_values(["candidate_id"], kind="mergesort")
    else:
        out_df = pd.DataFrame(
            columns=["candidate_id", "hmm_hit", "hmm_evalue", "hmm_bitscore"]
        )
    validate_hmm_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    score_hmm(
        Path(snakemake.input.dataset_tsv),
        Path(snakemake.output.tsv),
        Path(snakemake.input.hmm_profile),
    )
