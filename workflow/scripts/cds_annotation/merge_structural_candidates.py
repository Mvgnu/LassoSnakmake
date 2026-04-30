"""
License: MIT
Author: Magnus Ohle
"""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import STRUCTURAL_CANDIDATE_COLUMNS
from workflow.scripts.genotyping.common import write_tsv


def merge_structural_candidates(
    candidate_paths: list[Path],
    out_tsv: Path,
) -> None:
    frames: list[pd.DataFrame] = []
    for path in candidate_paths:
        frame = pd.read_csv(path, sep="\t")
        if not frame.empty:
            frames.append(frame)
    if not frames:
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return
    merged = pd.concat(frames, ignore_index=True)
    merged = (
        merged[STRUCTURAL_CANDIDATE_COLUMNS]
        .sort_values(
            [
                "contig_id",
                "strand",
                "start0",
                "end0",
                "structure_rank",
                "annotation_rank",
                "source_id",
                "source_cds_id",
            ],
            kind="mergesort",
        )
        .reset_index(drop=True)
    )
    write_tsv(merged, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    merge_structural_candidates(
        candidate_paths=[Path(path) for path in list(snakemake.input.candidate_tsvs)],
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
    )
