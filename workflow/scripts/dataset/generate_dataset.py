import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from workflow.contracts.ids import candidate_id
from workflow.contracts.tsv import validate_orfs_tsv, validate_precursor_dataset_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _normalize_peptide(text: object) -> str:
    if pd.isna(text):
        return ""
    value = str(text).strip().upper()
    if not value:
        return ""
    if re.search(r"[^A-Z]", value):
        raise ValueError(
            f"Core peptide contains unsupported characters: '{text}'"
        )
    return value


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
        raise ValueError("lab_core.csv must contain an anchor identifier column")
    if core_col is None:
        raise ValueError("lab_core.csv must contain a core peptide column")

    anchor_values = df[anchor_col]
    core_values = df[core_col]
    if anchor_values.isna().any():
        raise ValueError("lab_core.csv contains missing anchor_id values")
    if core_values.isna().any():
        raise ValueError("lab_core.csv contains missing core peptide values")

    out = pd.DataFrame(
        {
            "anchor_id": anchor_values.astype(str).str.strip(),
            "core_peptide": core_values.map(_normalize_peptide),
        }
    )
    invalid_anchor = out[
        out["anchor_id"].astype(str).str.strip() == ""
    ]
    if not invalid_anchor.empty:
        raise ValueError("lab_core.csv contains empty anchor_id values")
    invalid_core = out[
        out["core_peptide"].astype(str).str.strip() == ""
    ]
    if not invalid_core.empty:
        raise ValueError("lab_core.csv contains empty core peptide values")
    out = out.reset_index(drop=True)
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


def _candidate_nt_interval(
    strand: str,
    nt_start_core: int,
    nt_end_core: int,
    nterm_extension_aa: int,
    cterm_extension_aa: int,
) -> tuple[int, int]:
    if strand == "+":
        nt_start_candidate = nt_start_core - int(nterm_extension_aa) * 3
        nt_end_candidate = nt_end_core + int(cterm_extension_aa) * 3
    else:
        nt_start_candidate = nt_start_core - int(cterm_extension_aa) * 3
        nt_end_candidate = nt_end_core + int(nterm_extension_aa) * 3
    return int(nt_start_candidate), int(nt_end_candidate)


def build_dataset(
    lab_csv: Path,
    orfs_tsv: Path,
    contigs_fna: Path,
    out_fasta: Path,
    out_tsv: Path,
    min_core_aa: int,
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
            raise ValueError(
                f"{label} extension min must be <= max (got {min_ext}>{max_ext})"
            )

    anchors = _load_lab_core(lab_csv)
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)
    contig_lengths = {
        record.id: len(record.seq) for record in SeqIO.parse(str(contigs_fna), "fasta")
    }
    anchor_pairs = [
        (str(anchor.anchor_id), str(anchor.core_peptide))
        for anchor in anchors.itertuples(index=False)
        if len(str(anchor.core_peptide)) >= int(min_core_aa)
    ]

    rows: list[dict[str, object]] = []

    # Dataset generation is ORF-driven: per genome, match AA cores against ORF AA sequences.
    # This keeps candidate extraction downstream of ingest -> ORF harvesting contracts.
    orfs_sorted = orfs.sort_values(
        ["genome_id", "contig_id", "strand", "frame", "nt_start_orf", "orf_id"],
        kind="mergesort",
    )
    for _, genome_orfs in orfs_sorted.groupby("genome_id", sort=True):
        for orf in genome_orfs.itertuples(index=False):
            if str(orf.contig_id) not in contig_lengths:
                raise ValueError(
                    f"ORF contig_id not found in contigs FASTA: {orf.contig_id}"
                )
            peptide_seq = str(orf.peptide_seq)
            for anchor_id, core in anchor_pairs:
                for match_idx in _all_match_starts(peptide_seq, core):
                    nterm_extension_aa = int(match_idx)
                    cterm_extension_aa = len(peptide_seq) - (int(match_idx) + len(core))
                    nterm_allowed = _extension_allowed(
                        nterm_extension_aa,
                        int(nterm_extension_min_aa),
                        int(nterm_extension_max_aa),
                    )
                    cterm_allowed = _extension_allowed(
                        cterm_extension_aa,
                        int(cterm_extension_min_aa),
                        int(cterm_extension_max_aa),
                    )
                    if nterm_allowed and cterm_allowed:
                        nt_start_core, nt_end_core = _core_nt_interval(
                            str(orf.strand),
                            int(orf.nt_start_orf),
                            int(orf.nt_end_orf),
                            int(match_idx),
                            len(core),
                        )

                        nt_start_candidate, nt_end_candidate = _candidate_nt_interval(
                            str(orf.strand),
                            nt_start_core,
                            nt_end_core,
                            nterm_extension_aa,
                            cterm_extension_aa,
                        )
                        if nt_end_candidate <= nt_start_candidate:
                            raise ValueError(
                                f"Invalid candidate nt interval [{nt_start_candidate}, {nt_end_candidate}) "
                                f"for ORF {orf.orf_id}"
                            )

                        # Candidate windows are peptide-derived by construction:
                        # exactly the candidate peptide span (core + allowed N/C extensions).
                        nt_start_window = int(nt_start_candidate)
                        nt_end_window = int(nt_end_candidate)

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
                "nt_start_window",
                "nt_end_window",
                "source_locus_id",
            ]
        )
    else:
        df = df.drop_duplicates(subset=["candidate_id"]).sort_values(
            ["candidate_id"], kind="mergesort"
        )

    validate_precursor_dataset_tsv(df)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)

    df.to_csv(out_tsv, sep="\t", index=False)

    records = [
        SeqRecord(Seq(str(row.peptide_seq)), id=str(row.candidate_id), description="")
        for row in df.itertuples(index=False)
    ]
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
        int(snakemake.params.nterm_extension_min_aa),
        int(snakemake.params.nterm_extension_max_aa),
        int(snakemake.params.cterm_extension_min_aa),
        int(snakemake.params.cterm_extension_max_aa),
    )
