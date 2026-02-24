import math
import random
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import (
    validate_conservation_frameaware_tsv,
    validate_occurrences_tsv,
    validate_ranked_candidates_tsv,
)
from workflow.scripts.check_conservation import (
    _candidate_iteration_seed,
    _codon_probabilities_for_hit,
    _core_dna,
    _load_codon_usage,
    _pairwise_identity,
    _synonymous_shuffle_mode,
)


def _translate_frameaware(core_dna: str, frame: int) -> str:
    seq = (core_dna or "").upper()
    # Occurrence contract constrains frame to {0,1,2}; use as an explicit offset.
    offset = int(frame)
    if offset:
        seq = seq[offset:]
    usable = (len(seq) // 3) * 3
    if usable < 3:
        return ""
    translated = str(Seq(seq[:usable]).translate(table=11, to_stop=False))
    return translated


def _passes_stop_policy(peptide: str, stop_policy: str) -> tuple[bool, str]:
    if not peptide:
        return False, ""
    if stop_policy == "strict_no_stop":
        if "*" in peptide:
            return False, ""
        return True, peptide
    if stop_policy == "allow_terminal_stop":
        if "*" in peptide[:-1]:
            return False, ""
        if peptide.endswith("*"):
            trimmed = peptide[:-1]
            return (len(trimmed) > 0), trimmed
        return True, peptide
    raise ValueError(f"Unsupported frame-aware stop policy: {stop_policy}")


def _shuffled_core_dna_for_null(
    core_dna: str,
    frame: int,
    rng: random.Random,
    shuffle_mode: str,
    null_basis: str,
    codon_probabilities: dict[str, dict[str, float]] | None = None,
) -> str:
    seq = (core_dna or "").upper()
    basis = str(null_basis or "core_frame0").lower()
    frame_offset = int(frame)

    if basis == "core_frame0":
        return _synonymous_shuffle_mode(
            dna=seq,
            rng=rng,
            mode=shuffle_mode,
            codon_probabilities=codon_probabilities,
        )

    if basis == "translated_frame_synonymous":
        if frame_offset not in {0, 1, 2}:
            raise ValueError(f"frame must be 0/1/2 for translated_frame_synonymous null basis, got {frame_offset}")
        if frame_offset >= len(seq):
            return seq
        prefix = seq[:frame_offset]
        shifted = seq[frame_offset:]
        codon_nt = (len(shifted) // 3) * 3
        codon_region = shifted[:codon_nt]
        suffix = shifted[codon_nt:]
        shuffled_region = _synonymous_shuffle_mode(
            dna=codon_region,
            rng=rng,
            mode=shuffle_mode,
            codon_probabilities=codon_probabilities,
        )
        return prefix + shuffled_region + suffix

    raise ValueError(
        f"Unsupported conservation.frameaware_null_basis '{null_basis}'. "
        "Expected one of: core_frame0, translated_frame_synonymous"
    )


def run_conservation_frameaware(
    ranked_tsv: Path,
    occurrences_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    shuffle_iterations: int,
    top_n: int,
    seed: int,
    shuffle_mode: str = "within_aa_permutation",
    codon_usage_json: Path | None = None,
    codon_usage_scope: str = "per_genome",
    stop_policy: str = "strict_no_stop",
    null_basis: str = "core_frame0",
) -> None:
    ranked = pd.read_csv(ranked_tsv, sep="\t")
    occurrences = pd.read_csv(occurrences_tsv, sep="\t")
    validate_ranked_candidates_tsv(ranked[["candidate_id", "candidate_rank", "composite_score"]])
    validate_occurrences_tsv(occurrences)

    ranked = ranked.sort_values(["candidate_rank", "candidate_id"], kind="mergesort")
    if top_n > 0:
        ranked = ranked.head(int(top_n))

    contigs = {record.id: str(record.seq).upper() for record in SeqIO.parse(str(contigs_fna), "fasta")}
    mode_norm = str(shuffle_mode or "within_aa_permutation").lower()
    weighted_profiles: dict[str, dict[str, object]] | None = None
    weighted_scope = str(codon_usage_scope or "").lower()
    weighted_basis = ""
    if mode_norm == "weighted_synonymous_replacement":
        if codon_usage_json is None:
            raise ValueError(
                "conservation.shuffle_mode=weighted_synonymous_replacement requires codon_usage.json input"
            )
        weighted_profiles, weighted_scope, weighted_basis = _load_codon_usage(
            codon_usage_json=codon_usage_json,
            requested_scope=weighted_scope,
        )

    rows: list[dict[str, object]] = []

    for candidate in ranked.itertuples(index=False):
        cid = str(candidate.candidate_id)
        subset = occurrences[occurrences["candidate_id"] == cid].copy()
        total = int(len(subset))
        observed_recurrence = int(subset["genome_id"].nunique()) if total > 0 else 0

        observed_peptides: list[str] = []
        observed_survived = 0
        for hit in subset.itertuples(index=False):
            hit_row = pd.Series(hit._asdict())
            dna = _core_dna(hit_row, contigs)
            peptide = _translate_frameaware(dna, int(hit_row["frame"]))
            include, peptide_out = _passes_stop_policy(peptide, stop_policy)
            if include:
                observed_survived += 1
                observed_peptides.append(peptide_out)

        observed_survival = float(observed_survived / total) if total > 0 else 0.0
        observed_identity = _pairwise_identity(observed_peptides)
        if math.isnan(observed_identity):
            observed_identity = 0.0

        null_survival_scores: list[float] = []
        null_identity_scores: list[float] = []

        for iteration in range(int(shuffle_iterations)):
            iter_rng = random.Random(_candidate_iteration_seed(cid, seed, iteration))
            shuffled_peptides: list[str] = []
            survived = 0
            for hit in subset.itertuples(index=False):
                hit_row = pd.Series(hit._asdict())
                dna = _core_dna(hit_row, contigs)
                codon_probs = None
                if mode_norm == "weighted_synonymous_replacement":
                    codon_probs = _codon_probabilities_for_hit(
                        hit_row=hit_row,
                        scope=weighted_scope,
                        profiles=weighted_profiles or {},
                    )
                shuffled_dna = _shuffled_core_dna_for_null(
                    core_dna=dna,
                    frame=int(hit_row["frame"]),
                    rng=iter_rng,
                    shuffle_mode=shuffle_mode,
                    null_basis=null_basis,
                    codon_probabilities=codon_probs,
                )
                peptide = _translate_frameaware(shuffled_dna, int(hit_row["frame"]))
                include, peptide_out = _passes_stop_policy(peptide, stop_policy)
                if include:
                    survived += 1
                    shuffled_peptides.append(peptide_out)
            survival_score = float(survived / total) if total > 0 else 0.0
            identity_score = _pairwise_identity(shuffled_peptides)
            null_survival_scores.append(survival_score)
            null_identity_scores.append(0.0 if math.isnan(identity_score) else float(identity_score))

        if null_survival_scores:
            null_survival_mean = float(np.mean(null_survival_scores))
            null_survival_std = float(np.std(null_survival_scores, ddof=0))
            ge_survival = sum(1 for value in null_survival_scores if value >= observed_survival)
            p_survival = float((ge_survival + 1) / (len(null_survival_scores) + 1))
        else:
            null_survival_mean = 0.0
            null_survival_std = 0.0
            p_survival = 1.0

        if null_identity_scores:
            null_identity_mean = float(np.mean(null_identity_scores))
            null_identity_std = float(np.std(null_identity_scores, ddof=0))
            ge_identity = sum(1 for value in null_identity_scores if value >= observed_identity)
            p_identity = float((ge_identity + 1) / (len(null_identity_scores) + 1))
            z_identity = (
                float((observed_identity - null_identity_mean) / null_identity_std)
                if null_identity_std > 0
                else 0.0
            )
        else:
            null_identity_mean = 0.0
            null_identity_std = 0.0
            p_identity = 1.0
            z_identity = 0.0

        notes = (
            f"frameaware_translation_table11:{shuffle_mode}:frame_offset_0based:"
            f"stop_policy={stop_policy}:null_basis={null_basis}"
        )
        if mode_norm == "weighted_synonymous_replacement":
            notes = f"{notes}:scope={weighted_scope}:basis={weighted_basis}"

        rows.append(
            {
                "candidate_id": cid,
                "observed_recurrence": observed_recurrence,
                "observed_survival": round(observed_survival, 8),
                "observed_identity": round(float(observed_identity), 8),
                "null_N": int(shuffle_iterations),
                "null_survival_mean": round(null_survival_mean, 8),
                "null_survival_std": round(null_survival_std, 8),
                "null_identity_mean": round(null_identity_mean, 8),
                "null_identity_std": round(null_identity_std, 8),
                "p_survival": round(p_survival, 8),
                "p_identity": round(p_identity, 8),
                "z_identity": round(z_identity, 8),
                "notes": notes,
            }
        )

    out_df = pd.DataFrame(rows)
    if out_df.empty:
        out_df = pd.DataFrame(
            columns=[
                "candidate_id",
                "observed_recurrence",
                "observed_survival",
                "observed_identity",
                "null_N",
                "null_survival_mean",
                "null_survival_std",
                "null_identity_mean",
                "null_identity_std",
                "p_survival",
                "p_identity",
                "z_identity",
                "notes",
            ]
        )
    else:
        out_df = out_df.sort_values(["candidate_id"], kind="mergesort")

    validate_conservation_frameaware_tsv(
        out_df[
            [
                "candidate_id",
                "observed_recurrence",
                "observed_survival",
                "observed_identity",
                "null_N",
                "null_survival_mean",
                "null_survival_std",
                "null_identity_mean",
                "null_identity_std",
                "p_survival",
                "p_identity",
                "z_identity",
            ]
        ]
    )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    codon_usage_input = getattr(snakemake.input, "codon_usage_json", None)
    if isinstance(codon_usage_input, (list, tuple)):
        codon_usage_path = Path(codon_usage_input[0]) if codon_usage_input else None
    elif codon_usage_input:
        codon_usage_path = Path(codon_usage_input)
    else:
        codon_usage_path = None

    run_conservation_frameaware(
        Path(snakemake.input.ranked_tsv),
        Path(snakemake.input.occurrences_tsv),
        Path(snakemake.input.contigs_fna),
        Path(snakemake.output.tsv),
        int(snakemake.params.shuffle_iterations),
        int(snakemake.params.top_n),
        int(snakemake.params.seed),
        str(getattr(snakemake.params, "shuffle_mode", "within_aa_permutation")),
        codon_usage_path,
        str(getattr(snakemake.params, "codon_usage_scope", "per_genome")),
        str(getattr(snakemake.params, "stop_policy", "strict_no_stop")),
        str(getattr(snakemake.params, "null_basis", "core_frame0")),
    )
