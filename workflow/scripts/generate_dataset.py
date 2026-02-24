
import re
from pathlib import Path
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.ids import candidate_id
from workflow.contracts.tsv import validate_orfs_tsv, validate_precursor_dataset_tsv


def _normalize_peptide(text: object) -> str:
    return re.sub(r"[^A-Za-z]", "", str(text or "")).upper()


def _normalize_il(text: str) -> str:
    return text.replace("I", "L")


def _all_match_starts(sequence: str, motif: str) -> list[int]:
    starts: list[int] = []
    start = 0
    while True:
        idx = sequence.find(motif, start)
        if idx < 0:
            return starts
        starts.append(idx)
        start = idx + 1


def _extension_allowed(ext_len_aa: int, min_ext_aa: int, max_ext_aa: int) -> bool:
    if ext_len_aa == 0:
        return True
    return min_ext_aa <= ext_len_aa <= max_ext_aa


def _load_lab_core(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=None, engine="python")

    anchor_candidates = [
        "anchor_id",
        "Anchor ID",
        "Lasso peptide",
        "anchor",
        "name",
    ]
    core_candidates = [
        "core_peptide",
        "core_aa",
        "Core peptide sequence",
        "peptide_seq",
        "core",
    ]

    anchor_col = next((col for col in anchor_candidates if col in df.columns), None)
    core_col = next((col for col in core_candidates if col in df.columns), None)
    if anchor_col is None:
        anchor_col = "anchor_id"
        df[anchor_col] = [f"anchor_{idx+1:03d}" for idx in range(len(df))]
    if core_col is None:
        raise ValueError("lab_core.csv must contain a core peptide column")

    out = pd.DataFrame(
        {
            "anchor_id": df[anchor_col].astype(str),
            "core_peptide": df[core_col].map(_normalize_peptide),
        }
    )
    out = out[out["core_peptide"] != ""].reset_index(drop=True)
    return out


def _core_nt_interval(
    strand: str,
    nt_start_orf: int,
    nt_end_orf: int,
    match_index_aa: int,
    core_len_aa: int,
) -> tuple[int, int]:
    core_len_nt = core_len_aa * 3
    if strand == "+":
        nt_start_core = nt_start_orf + match_index_aa * 3
        nt_end_core = nt_start_core + core_len_nt
        return nt_start_core, nt_end_core

    nt_end_core = nt_end_orf - match_index_aa * 3
    nt_start_core = nt_end_core - core_len_nt
    return nt_start_core, nt_end_core


def build_dataset(
    lab_csv: Path,
    orfs_tsv: Path,
    contigs_fna: Path,
    out_fasta: Path,
    out_tsv: Path,
    min_core_aa: int,
    window_up_nt: int,
    window_down_nt: int,
    nterm_extension_min_aa: int,
    nterm_extension_max_aa: int,
    cterm_extension_min_aa: int,
    cterm_extension_max_aa: int,
) -> None:
    extension_cfg = [
        ("nterm", int(nterm_extension_min_aa), int(nterm_extension_max_aa)),
        ("cterm", int(cterm_extension_min_aa), int(cterm_extension_max_aa)),
    ]
    for label, min_ext, max_ext in extension_cfg:
        if min_ext < 0 or max_ext < 0:
            raise ValueError(f"{label} extension bounds must be >= 0")
        if min_ext > max_ext:
            raise ValueError(f"{label} extension min must be <= max (got {min_ext}>{max_ext})")

    anchors = _load_lab_core(lab_csv)
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)
    contig_lengths = {record.id: len(record.seq) for record in SeqIO.parse(str(contigs_fna), "fasta")}

    rows: list[dict[str, object]] = []

    for anchor in anchors.itertuples(index=False):
        anchor_id = str(anchor.anchor_id)
        core = str(anchor.core_peptide)
        if len(core) < int(min_core_aa):
            continue
        core_norm = _normalize_il(core)

        for orf in orfs.itertuples(index=False):
            if str(orf.contig_id) not in contig_lengths:
                raise ValueError(f"ORF contig_id not found in contigs FASTA: {orf.contig_id}")
            peptide_seq = str(orf.peptide_seq)
            seq_norm = _normalize_il(peptide_seq)
            for match_idx in _all_match_starts(seq_norm, core_norm):
                nterm_extension_aa = int(match_idx)
                cterm_extension_aa = len(peptide_seq) - (int(match_idx) + len(core))
                if not _extension_allowed(
                    nterm_extension_aa, int(nterm_extension_min_aa), int(nterm_extension_max_aa)
                ):
                    continue
                if not _extension_allowed(
                    cterm_extension_aa, int(cterm_extension_min_aa), int(cterm_extension_max_aa)
                ):
                    continue

                nt_start_core, nt_end_core = _core_nt_interval(
                    str(orf.strand),
                    int(orf.nt_start_orf),
                    int(orf.nt_end_orf),
                    int(match_idx),
                    len(core),
                )

                contig_len = int(contig_lengths[str(orf.contig_id)])
                nt_start_window = max(0, nt_start_core - int(window_up_nt))
                nt_end_window = min(contig_len, nt_end_core + int(window_down_nt))

                cid = candidate_id(
                    str(orf.genome_id),
                    str(orf.contig_id),
                    str(orf.strand),
                    int(orf.frame),
                    nt_start_core,
                    nt_end_core,
                    peptide_seq,
                    anchor_id,
                )

                rows.append(
                    {
                        "candidate_id": cid,
                        "peptide_seq": peptide_seq,
                        "genome_id": str(orf.genome_id),
                        "contig_id": str(orf.contig_id),
                        "strand": str(orf.strand),
                        "frame": int(orf.frame),
                        "nt_start_core": nt_start_core,
                        "nt_end_core": nt_end_core,
                        "nterm_extension_aa": nterm_extension_aa,
                        "cterm_extension_aa": cterm_extension_aa,
                        "anchor_id": anchor_id,
                        "window_up_nt": int(window_up_nt),
                        "window_down_nt": int(window_down_nt),
                        "nt_start_window": nt_start_window,
                        "nt_end_window": nt_end_window,
                        "source_locus_id": str(orf.orf_id),
                    }
                )

    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(
            columns=[
                "candidate_id",
                "peptide_seq",
                "genome_id",
                "contig_id",
                "strand",
                "frame",
                "nt_start_core",
                "nt_end_core",
                "nterm_extension_aa",
                "cterm_extension_aa",
                "anchor_id",
                "window_up_nt",
                "window_down_nt",
                "nt_start_window",
                "nt_end_window",
                "source_locus_id",
            ]
        )
    else:
        df = df.drop_duplicates(subset=["candidate_id"]).sort_values(["candidate_id"], kind="mergesort")

    validate_precursor_dataset_tsv(df)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)

    df.to_csv(out_tsv, sep="\t", index=False)

    records = [SeqRecord(Seq(str(row.peptide_seq)), id=str(row.candidate_id), description="") for row in df.itertuples(index=False)]
    with out_fasta.open("w", encoding="utf-8") as handle:
        SeqIO.write(records, handle, "fasta")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_dataset(
        Path(snakemake.input.lab_csv),
        Path(snakemake.input.orfs_tsv),
        Path(snakemake.input.contigs_fna),
        Path(snakemake.output.fasta),
        Path(snakemake.output.tsv),
        int(snakemake.params.min_core_aa),
        int(snakemake.params.window_up_nt),
        int(snakemake.params.window_down_nt),
        int(snakemake.params.nterm_extension_min_aa),
        int(snakemake.params.nterm_extension_max_aa),
        int(snakemake.params.cterm_extension_min_aa),
        int(snakemake.params.cterm_extension_max_aa),
    )
