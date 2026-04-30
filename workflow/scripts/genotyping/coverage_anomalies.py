"""
License: MIT
Author: Magnus Ohle
"""

import gzip
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _contiguous_intervals(mask: np.ndarray) -> list[tuple[int, int]]:
    if mask.size == 0:
        return []
    padded = np.pad(mask.astype(np.int8), (1, 1), constant_values=0)
    transitions = np.diff(padded)
    starts = np.flatnonzero(transitions == 1)
    ends = np.flatnonzero(transitions == -1)
    return [(int(left), int(right)) for left, right in zip(starts, ends, strict=True)]


def build_anomaly_masks(
    depth_by_pos_tsv_gz: Path,
    mapping_qc_tsv: Path,
    out_repeat_regions_bed: Path,
    out_callable_regions_bed: Path,
    repeat_window_nt: int,
    repeat_depth_ratio: float,
    min_callable_depth: int,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    mapping_qc = pd.read_csv(mapping_qc_tsv, sep="\t")
    baseline_by_sample = {
        str(row.sample_id): float(row.median_depth)
        for row in mapping_qc.itertuples(index=False)
    }

    with gzip.open(depth_by_pos_tsv_gz, "rt", encoding="utf-8") as handle:
        depth = pd.read_csv(handle, sep="\t")
    if depth.empty:
        out_repeat_regions_bed.parent.mkdir(parents=True, exist_ok=True)
        out_repeat_regions_bed.write_text("", encoding="utf-8")
        out_callable_regions_bed.parent.mkdir(parents=True, exist_ok=True)
        out_callable_regions_bed.write_text("", encoding="utf-8")
        return

    logging.info(
        "Building coverage anomaly masks across %d sample/contig depth rows",
        len(depth),
    )

    repeat_rows: list[dict[str, object]] = []
    callable_rows: list[dict[str, object]] = []
    for (sample_id, contig_id), group in depth.groupby(
        ["sample_id", "contig_id"], sort=True
    ):
        sample = str(sample_id)
        contig = str(contig_id)
        group = group.sort_values("pos0", kind="mergesort")
        max_pos = int(group["pos0"].max()) if not group.empty else -1
        if max_pos < 0:
            continue
        arr = np.zeros((max_pos + 1,), dtype=np.int32)
        arr[group["pos0"].astype(int).to_numpy()] = (
            group["depth"].astype(int).to_numpy()
        )

        if sample not in baseline_by_sample:
            raise ValueError(
                f"Missing baseline median depth for sample '{sample}' in mapping_qc; cannot compute repeat masks"
            )
        baseline = float(baseline_by_sample[sample])
        threshold = baseline * float(repeat_depth_ratio)

        repeat_mask = np.zeros_like(arr, dtype=bool)
        if baseline > 0 and arr.size > 0:
            window = max(1, int(repeat_window_nt))
            for start in range(0, arr.size, window):
                end = min(arr.size, start + window)
                mean_depth = float(np.mean(arr[start:end])) if end > start else 0.0
                if mean_depth >= threshold:
                    repeat_mask[start:end] = True
                    depth_ratio = float(mean_depth / baseline) if baseline > 0 else 0.0
                    repeat_rows.append(
                        {
                            "sample_id": sample,
                            "contig_id": contig,
                            "start": int(start),
                            "end": int(end),
                            "depth_ratio": depth_ratio,
                            "baseline_depth": baseline,
                            "window_mean_depth": mean_depth,
                            "reason": "high_depth",
                        }
                    )

        callable_mask = (arr >= int(min_callable_depth)) & (~repeat_mask)
        for left, right in _contiguous_intervals(callable_mask):
            callable_rows.append(
                {
                    "sample_id": sample,
                    "contig_id": contig,
                    "start": int(left),
                    "end": int(right),
                }
            )

    repeat_df = pd.DataFrame(repeat_rows)
    callable_df = pd.DataFrame(callable_rows)
    if not repeat_df.empty:
        repeat_df = repeat_df.sort_values(
            ["sample_id", "contig_id", "start", "end"], kind="mergesort"
        )
    if not callable_df.empty:
        callable_df = callable_df.sort_values(
            ["sample_id", "contig_id", "start", "end"], kind="mergesort"
        )

    out_repeat_regions_bed.parent.mkdir(parents=True, exist_ok=True)
    out_callable_regions_bed.parent.mkdir(parents=True, exist_ok=True)
    if repeat_df.empty:
        out_repeat_regions_bed.write_text("", encoding="utf-8")
    else:
        repeat_df.to_csv(out_repeat_regions_bed, sep="\t", header=False, index=False)
    if callable_df.empty:
        out_callable_regions_bed.write_text("", encoding="utf-8")
    else:
        callable_df.to_csv(
            out_callable_regions_bed, sep="\t", header=False, index=False
        )
    logging.info(
        "Wrote %d repeat intervals and %d callable intervals",
        len(repeat_df),
        len(callable_df),
    )


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    build_anomaly_masks(
        depth_by_pos_tsv_gz=Path(snakemake.input.depth_by_pos_tsv),
        mapping_qc_tsv=Path(snakemake.input.mapping_qc_tsv),
        out_repeat_regions_bed=Path(snakemake.output.repeat_regions_bed),
        out_callable_regions_bed=Path(snakemake.output.callable_regions_bed),
        repeat_window_nt=int(snakemake.params.repeat_window_nt),
        repeat_depth_ratio=float(snakemake.params.repeat_depth_ratio),
        min_callable_depth=int(snakemake.params.min_callable_depth),
    )
