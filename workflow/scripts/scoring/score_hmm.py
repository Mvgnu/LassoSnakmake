import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from workflow.contracts.tsv import (
    validate_hmm_scores_tsv,
    validate_precursor_dataset_tsv,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@dataclass(frozen=True, slots=True)
class HMMHit:
    candidate_id: str
    evalue: float
    bitscore: float


def _write_candidate_fasta(dataset: pd.DataFrame, out_faa: Path) -> list[str]:
    ordered = dataset.sort_values(["candidate_id"], kind="mergesort")
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    ids: list[str] = []
    with out_faa.open("w", encoding="utf-8") as handle:
        records = ordered.to_dict(orient="records")
        for row in records:
            cid = str(row["candidate_id"])
            if pd.isna(row["peptide_seq"]):
                raise ValueError(
                    f"Dataset contains missing peptide sequence for candidate_id={cid}"
                )
            seq = str(row["peptide_seq"]).strip().upper().replace("*", "")
            if not seq:
                raise ValueError(
                    f"Dataset contains empty peptide sequence for candidate_id={cid}"
                )
            ids.append(cid)
            _ = handle.write(f">{cid}\n{seq}\n")
    return ids


def _run_hmmsearch(
    hmm_profile: Path,
    candidate_faa: Path,
    out_tbl: Path,
    hmmsearch_bin: str,
) -> None:
    cmd = [
        str(hmmsearch_bin),
        "--noali",
        "--cpu",
        "1",
        "--tblout",
        str(out_tbl),
        str(hmm_profile),
        str(candidate_faa),
    ]
    _ = subprocess.run(cmd, check=True)


def _parse_tblout(tbl_path: Path) -> dict[str, HMMHit]:
    hits: dict[str, HMMHit] = {}
    if not tbl_path.exists():
        return hits
    for raw in tbl_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            raise ValueError(f"Malformed hmmsearch --tblout line: {line}")
        cid = str(fields[0])
        evalue = float(fields[4])
        bitscore = float(fields[5])
        prev = hits.get(cid)
        if prev is None:
            hits[cid] = HMMHit(candidate_id=cid, evalue=evalue, bitscore=bitscore)
            continue
        if (bitscore > prev.bitscore) or (
            bitscore == prev.bitscore and evalue < prev.evalue
        ):
            hits[cid] = HMMHit(candidate_id=cid, evalue=evalue, bitscore=bitscore)
    return hits


def score_hmm(
    dataset_tsv: Path,
    out_tsv: Path,
    hmm_profile: Path,
    evalue_cutoff: float,
    hmmsearch_bin: str = "hmmsearch",
) -> None:
    dataset = pd.read_csv(dataset_tsv, sep="\t")
    validate_precursor_dataset_tsv(dataset)

    if not hmm_profile.exists():
        raise FileNotFoundError(f"HMM profile not found: {hmm_profile}")

    work_dir = out_tsv.parent / ".hmm_score"
    candidate_faa = work_dir / "candidates.faa"
    tblout = work_dir / "hmmsearch.tblout"
    candidate_ids = _write_candidate_fasta(dataset=dataset, out_faa=candidate_faa)

    if not candidate_ids:
        out_df = pd.DataFrame(
            columns=["candidate_id", "hmm_hit", "hmm_evalue", "hmm_bitscore"]
        )
        validate_hmm_scores_tsv(out_df)
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        out_df.to_csv(out_tsv, sep="\t", index=False)
        return

    _run_hmmsearch(
        hmm_profile=hmm_profile,
        candidate_faa=candidate_faa,
        out_tbl=tblout,
        hmmsearch_bin=hmmsearch_bin,
    )
    hits = _parse_tblout(tblout)

    rows: list[dict[str, object]] = []
    for cid in sorted(candidate_ids):
        hit = hits.get(cid)
        if hit is None:
            rows.append(
                {
                    "candidate_id": cid,
                    "hmm_hit": False,
                    "hmm_evalue": "",
                    "hmm_bitscore": "",
                }
            )
        else:
            is_hit = bool(float(hit.evalue) <= float(evalue_cutoff))
            rows.append(
                {
                    "candidate_id": cid,
                    "hmm_hit": is_hit,
                    "hmm_evalue": float(hit.evalue),
                    "hmm_bitscore": float(hit.bitscore),
                }
            )

    out_df = pd.DataFrame(rows).sort_values(["candidate_id"], kind="mergesort")
    validate_hmm_scores_tsv(out_df)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


_snakemake_obj = globals().get("snakemake")
if _snakemake_obj is not None:
    log_entries = getattr(_snakemake_obj, "log", [])
    if log_entries:
        sys.stderr = sys.stdout = open(str(log_entries[0]), "w", encoding="utf-8")
    score_hmm(
        dataset_tsv=Path(str(getattr(getattr(_snakemake_obj, "input"), "dataset_tsv"))),
        out_tsv=Path(str(getattr(getattr(_snakemake_obj, "output"), "tsv"))),
        hmm_profile=Path(str(getattr(getattr(_snakemake_obj, "input"), "hmm_profile"))),
        evalue_cutoff=float(
            getattr(getattr(_snakemake_obj, "params"), "evalue_cutoff")
        ),
        hmmsearch_bin=str(getattr(getattr(_snakemake_obj, "params"), "hmmsearch_bin")),
    )
