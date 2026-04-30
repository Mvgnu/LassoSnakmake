"""
License: MIT
Author: Magnus Ohle
"""

import re
import sqlite3
import sys
from pathlib import Path

import ahocorasick
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from workflow.contracts.ids import candidate_id
from workflow.contracts.sqlite_contracts import validate_orf_index_sqlite
from workflow.contracts.tsv import validate_precursor_dataset_tsv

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
        raise ValueError(f"Core peptide contains unsupported characters: '{text}'")
    return value


# ahocorasick is a optimized, fast library to find the core sequenes
# "contained" in the orfs, WAY faster than just "contains" or looping
# over alls orfs
def _build_anchor_automaton(
    anchors: pd.DataFrame,
    min_core_aa: int,
) -> ahocorasick.Automaton:
    grouped: dict[str, list[tuple[int, str]]] = {}
    for order, anchor in enumerate(anchors.itertuples(index=False)):
        anchor_id = str(anchor.anchor_id)
        core = str(anchor.core_peptide)
        grouped.setdefault(core, []).append((order, anchor_id))

    # make an automaton
    automaton = ahocorasick.Automaton()
    # for each core in the list add the sequence ("word") to the automaton
    for core, entries in grouped.items():
        automaton.add_word(core, (len(core), tuple(entries)))
    # finish up
    automaton.make_automaton()
    return automaton


def _iter_anchor_matches(
    sequence: str,
    automaton: ahocorasick.Automaton,
) -> list[tuple[str, int, int]]:
    matches: list[tuple[int, int, str, int]] = []
    for end_idx, value in automaton.iter(sequence):
        core_len, entries = value
        # since the coordinates are 0 based add 1
        start_idx = end_idx - int(core_len) + 1
        for order, anchor_id in entries:
            matches.append((int(order), int(start_idx), str(anchor_id), int(core_len)))
    matches.sort(key=lambda item: (item[0], item[1], item[2]))
    return [
        (anchor_id, start_idx, core_len)
        for _, start_idx, anchor_id, core_len in matches
    ]


def _extension_allowed(ext_len_aa: int, min_ext_aa: int, max_ext_aa: int) -> bool:
    if ext_len_aa == 0:
        return True
    return min_ext_aa <= ext_len_aa <= max_ext_aa


def _load_lab_core(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=None, engine="python")

    # we load in the lab csv too since we need the anchor id (which is basically the
    # peptidase accession)
    anchor_candidates = [
        "anchor_id",
        "Anchor ID",
        "Lasso peptide",
        "anchor",
        "name",
    ]

    # and the core candidates
    core_candidates = [
        "core_peptide",
        "core_aa",
        "Core peptide sequence",
        "peptide_seq",
        "core",
    ]

    anchor_col = next((col for col in anchor_candidates if col in df.columns), None)
    core_col = next((col for col in core_candidates if col in df.columns), None)
    # well if someone brings different csv's and fucks up i guess right lol
    if anchor_col is None:
        raise ValueError("lab_core.csv must contain an anchor identifier column")
    if core_col is None:
        raise ValueError("lab_core.csv must contain a core peptide column")

    anchor_values = df[anchor_col]
    core_values = df[core_col]
    # now if these collums are empty, again fail loud
    if anchor_values.isna().any():
        raise ValueError("lab_core.csv contains missing anchor_id values")
    if core_values.isna().any():
        raise ValueError("lab_core.csv contains missing core peptide values")

    # emit the anchor id and core peptide seuqnece
    out = pd.DataFrame(
        {
            "anchor_id": anchor_values.astype(str).str.strip(),
            "core_peptide": core_values.map(_normalize_peptide),
        }
    )
    invalid_anchor = out[out["anchor_id"].astype(str).str.strip() == ""]
    if not invalid_anchor.empty:
        raise ValueError("lab_core.csv contains empty anchor_id values")
    invalid_core = out[out["core_peptide"].astype(str).str.strip() == ""]
    if not invalid_core.empty:
        raise ValueError("lab_core.csv contains empty core peptide values")
    out = out.reset_index(drop=True)
    return out


# self explanatory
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
    orf_db: Path,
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
    validate_orf_index_sqlite(orf_db)
    contig_ids = {str(record.id) for record in SeqIO.parse(str(contigs_fna), "fasta")}
    anchor_automaton = _build_anchor_automaton(anchors, int(min_core_aa))

    rows: list[dict[str, object]] = []

    # Dataset generation is ORF-driven: per genome, match AA cores against ORF AA sequences utilizing the sqlite database
    # and a cursor streaming in sequences to avoid OOM.
    with sqlite3.connect(orf_db) as conn:
        cursor = conn.execute(
            """
            SELECT
                orf_id,
                genome_id,
                contig_id,
                strand,
                frame,
                nt_start_orf,
                nt_end_orf,
                peptide_seq
            FROM orfs
            ORDER BY genome_id ASC, contig_id ASC, strand ASC, frame ASC, nt_start_orf ASC, orf_id ASC
            """
        )

        # straight forward, self explanatory
        for (
            orf_id_value,
            genome_id_value,
            contig_id_value,
            strand_value,
            frame_value,
            nt_start_orf_value,
            nt_end_orf_value,
            peptide_seq_value,
        ) in cursor:
            orf_id_text = str(orf_id_value)
            genome_id_text = str(genome_id_value)
            contig_id_text = str(contig_id_value)
            strand_text = str(strand_value)
            frame_int = int(frame_value)
            nt_start_orf_int = int(nt_start_orf_value)
            nt_end_orf_int = int(nt_end_orf_value)
            peptide_seq = str(peptide_seq_value)
            if contig_id_text not in contig_ids:
                raise ValueError(
                    f"ORF contig_id not found in contigs FASTA: {contig_id_text}"
                )
            for anchor_id, match_idx, core_len in _iter_anchor_matches(
                peptide_seq,
                anchor_automaton,
            ):
                nterm_extension_aa = int(match_idx)
                cterm_extension_aa = len(peptide_seq) - (int(match_idx) + int(core_len))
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
                if not (nterm_allowed and cterm_allowed):
                    continue

                nt_start_core, nt_end_core = _core_nt_interval(
                    strand_text,
                    nt_start_orf_int,
                    nt_end_orf_int,
                    int(match_idx),
                    int(core_len),
                )

                cid = candidate_id(
                    genome_id_text,
                    contig_id_text,
                    strand_text,
                    frame_int,
                    nt_start_core,
                    nt_end_core,
                    peptide_seq,
                    anchor_id,
                )

                rows.append(
                    {
                        "candidate_id": cid,
                        "peptide_seq": peptide_seq,
                        "genome_id": genome_id_text,
                        "contig_id": contig_id_text,
                        "strand": strand_text,
                        "frame": frame_int,
                        "nt_start_core": nt_start_core,
                        "nt_end_core": nt_end_core,
                        "nterm_extension_aa": nterm_extension_aa,
                        "cterm_extension_aa": cterm_extension_aa,
                        "anchor_id": anchor_id,
                        "nt_start_window": nt_start_orf_int,
                        "nt_end_window": nt_end_orf_int,
                        "source_locus_id": orf_id_text,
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
        Path(snakemake.input.orf_db),
        Path(snakemake.input.contigs_fna),
        Path(snakemake.output.fasta),
        Path(snakemake.output.tsv),
        int(snakemake.params.min_core_aa),
        int(snakemake.params.nterm_extension_min_aa),
        int(snakemake.params.nterm_extension_max_aa),
        int(snakemake.params.cterm_extension_min_aa),
        int(snakemake.params.cterm_extension_max_aa),
    )
