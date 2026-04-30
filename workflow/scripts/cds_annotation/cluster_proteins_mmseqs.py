"""
License: MIT
Author: Magnus Ohle
"""

import logging
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from workflow.scripts.genotyping.common import ensure_parent, require_binary, write_tsv
from workflow.scripts.utils.sequence_io import write_fasta_entries

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


OUTPUT_COLUMNS = [
    "orthogroup_id",
    "cds_id",
    "cluster_size",
    "identity_threshold",
    "query_cov_threshold",
    "notes",
]


def _write_proteome_fasta(proteins: pd.DataFrame, out_faa: Path) -> None:
    ensure_parent(out_faa)
    write_fasta_entries(
        [
            (str(row.cds_id), str(row.aa_sequence), "")
            for row in proteins.itertuples(index=False)
            if str(row.aa_sequence or "").strip()
        ],
        out_faa,
    )


def _run_mmseqs_cluster(
    proteins: pd.DataFrame,
    work_dir: Path,
    *,
    identity_threshold: float,
    query_cov_threshold: float,
) -> dict[str, list[str]] | None:
    mmseqs = require_binary("mmseqs")
    input_faa = work_dir / "proteome.faa"
    cluster_prefix = work_dir / "clusters"
    tmp_dir = work_dir / "tmp"
    _write_proteome_fasta(proteins, input_faa)
    subprocess.run(
        [
            str(mmseqs),
            "easy-cluster",
            str(input_faa),
            str(cluster_prefix),
            str(tmp_dir),
            "--min-seq-id",
            str(float(identity_threshold)),
            "-c",
            str(float(query_cov_threshold)),
            "--cov-mode",
            "1",
        ],
        check=True,
    )
    cluster_tsv = work_dir / "clusters_cluster.tsv"
    if not cluster_tsv.exists() or cluster_tsv.stat().st_size == 0:
        return {}
    frame = pd.read_csv(cluster_tsv, sep="\t", names=["representative_id", "cds_id"])
    if frame.empty:
        return {}
    clusters: dict[str, list[str]] = {}
    for row in frame.itertuples(index=False):
        clusters.setdefault(str(row.representative_id), []).append(str(row.cds_id))
    return clusters


def cluster_proteins_mmseqs(
    proteome_tsv: Path,
    out_tsv: Path,
    *,
    identity_threshold: float,
    query_cov_threshold: float,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    proteome = pd.read_csv(proteome_tsv, sep="\t")
    if proteome.empty:
        write_tsv(pd.DataFrame(columns=OUTPUT_COLUMNS), out_tsv)
        return

    proteins = proteome[["cds_id", "aa_sequence"]].copy()
    proteins["cds_id"] = proteins["cds_id"].astype(str)
    proteins["aa_sequence"] = proteins["aa_sequence"].fillna("").astype(str)
    with tempfile.TemporaryDirectory(prefix="cds_mmseqs_cluster_") as tmp_dir_str:
        work_dir = Path(tmp_dir_str)
        clusters = _run_mmseqs_cluster(
            proteins=proteins,
            work_dir=work_dir,
            identity_threshold=identity_threshold,
            query_cov_threshold=query_cov_threshold,
        )
        method_note = "cluster_method=mmseqs_easy_cluster"

    out_rows: list[dict[str, object]] = []
    for cluster_idx, members in enumerate(
        sorted(clusters.values(), key=lambda value: (len(value), value)), start=1
    ):
        orthogroup_id = f"og{cluster_idx:06d}"
        cluster_size = len(members)
        for cds_id in sorted(members):
            out_rows.append(
                {
                    "orthogroup_id": orthogroup_id,
                    "cds_id": cds_id,
                    "cluster_size": cluster_size,
                    "identity_threshold": float(identity_threshold),
                    "query_cov_threshold": float(query_cov_threshold),
                    "notes": method_note,
                }
            )

    out_df = pd.DataFrame(out_rows, columns=OUTPUT_COLUMNS)
    out_df = out_df.sort_values(
        ["orthogroup_id", "cds_id"], kind="mergesort"
    ).reset_index(drop=True)
    write_tsv(out_df, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    cluster_proteins_mmseqs(
        proteome_tsv=Path(snakemake.input.proteome_tsv),
        out_tsv=Path(snakemake.output.orthogroups_tsv),
        identity_threshold=float(snakemake.params.identity_threshold),
        query_cov_threshold=float(snakemake.params.query_cov_threshold),
    )
