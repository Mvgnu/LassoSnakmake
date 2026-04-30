"""
License: MIT
Author: Magnus Ohle
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from workflow.contracts.tsv import validate_precursor_dataset_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _clean_peptide(seq: str) -> str:
    clean = str(seq).strip().upper().replace("*", "")
    return clean


def _records_from_dataset(dataset_tsv: Path) -> list[tuple[str, str]]:
    frame = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(frame)
    out: list[tuple[str, str]] = []
    ordered = frame.sort_values(["candidate_id"], kind="mergesort")
    for row in ordered.itertuples(index=False):
        if pd.isna(row.peptide_seq):
            raise ValueError(
                "HMM profile build dataset contains missing peptide sequence for "
                f"candidate_id={str(row.candidate_id)}"
            )
        sequence = _clean_peptide(str(row.peptide_seq))
        if not sequence:
            raise ValueError(
                "HMM profile build dataset contains empty peptide sequence for "
                f"candidate_id={str(row.candidate_id)}"
            )
        out.append((str(row.candidate_id), sequence))
    return out


def _records_from_fasta(source_faa: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    for rec in SeqIO.parse(str(source_faa), "fasta"):
        sequence = _clean_peptide(str(rec.seq))
        if not sequence:
            raise ValueError(
                "HMM profile build FASTA contains empty peptide sequence for "
                f"record_id={str(rec.id)}"
            )
        out.append((str(rec.id), sequence))
    out.sort(key=lambda item: item[0])
    return out


def _write_fasta(records: list[tuple[str, str]], out_faa: Path) -> None:
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    with out_faa.open("w", encoding="utf-8") as handle:
        for rec_id, seq in records:
            handle.write(f">{rec_id}\n{seq}\n")


def _run_checked(cmd: list[str], stdout_path: Path | None = None) -> None:
    if stdout_path is None:
        subprocess.run(cmd, check=True)
        return
    with stdout_path.open("w", encoding="utf-8") as handle:
        subprocess.run(cmd, check=True, stdout=handle)


def build_hmm_profile(
    mode: str,
    out_hmm: Path,
    dataset_tsv: Path | None = None,
    source_faa: Path | None = None,
    hmmbuild_bin: str = "hmmbuild",
    mafft_bin: str = "mafft",
) -> None:
    mode_norm = str(mode).strip().lower()
    if mode_norm == "build_from_dataset":
        if dataset_tsv is None:
            raise ValueError("build_from_dataset requires dataset_tsv")
        records = _records_from_dataset(dataset_tsv)
    elif mode_norm == "build_from_fasta":
        if source_faa is None:
            raise ValueError("build_from_fasta requires source_faa")
        records = _records_from_fasta(source_faa)
    else:
        raise ValueError(f"Unsupported HMM profile build mode: {mode}")

    if not records:
        raise ValueError("No peptide sequences available to build HMM profile")

    work_dir = out_hmm.parent / ".hmm_build"
    raw_faa = work_dir / "candidates.raw.faa"
    aligned_faa = work_dir / "candidates.aln.faa"
    work_dir.mkdir(parents=True, exist_ok=True)
    _write_fasta(records, raw_faa)

    # make alignment with mafft_bin
    mafft_cmd = [str(mafft_bin), "--thread", "1", "--auto", str(raw_faa)]
    _run_checked(mafft_cmd, stdout_path=aligned_faa)

    out_hmm.parent.mkdir(parents=True, exist_ok=True)

    # build hmm with hmmbuild_bin
    hmmbuild_cmd = [str(hmmbuild_bin), "--amino", str(out_hmm), str(aligned_faa)]
    _run_checked(hmmbuild_cmd)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    mode = str(snakemake.params.mode)
    dataset_path: Path | None = None
    source_path: Path | None = None

    if mode == "build_from_dataset":
        dataset_path = Path(str(snakemake.input.dataset_tsv))
    elif mode == "build_from_fasta":
        source_path = Path(str(snakemake.input.source_faa))

    build_hmm_profile(
        mode=mode,
        out_hmm=Path(snakemake.output.hmm),
        dataset_tsv=dataset_path,
        source_faa=source_path,
        hmmbuild_bin=str(snakemake.params.hmmbuild_bin),
        mafft_bin=str(snakemake.params.mafft_bin),
    )
