import math
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.tsv import (
    validate_conservation_frameaware_tsv,
    validate_occurrences_tsv,
)
from workflow.scripts.conservation.check_conservation import (
    DEFAULT_GENETIC_TABLE,
    CodonUsageProfiles,
    _optional_input_path,
    _candidate_iteration_seed,
    _codon_probabilities_for_hit,
    _core_dna,
    _load_codon_usage,
    _pairwise_identity,
    _select_conservation_candidates,
    _synonymous_shuffle_mode,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _translate_frameaware(
    core_dna: str,
    frame: int,
    genetic_table: int = DEFAULT_GENETIC_TABLE,
) -> str:
    seq = str(core_dna).upper()
    if not seq:
        raise ValueError("frame-aware translation requires non-empty core DNA")
    # Occurrence contract constrains frame to {0,1,2}; use as an explicit offset.
    offset = int(frame)
    if offset:
        seq = seq[offset:]
    usable = (len(seq) // 3) * 3
    if usable < 3:
        return ""
    translated = str(
        Seq(seq[:usable]).translate(table=int(genetic_table), to_stop=False)
    )
    return translated


def _normalize_translated_peptide(peptide: str) -> tuple[bool, str]:
    if not peptide:
        return False, ""
    if "*" in peptide[:-1]:
        return False, ""
    if peptide.endswith("*"):
        peptide = peptide[:-1]
    return (len(peptide) > 0), peptide


def _shuffled_core_dna_for_null(
    core_dna: str,
    frame: int,
    rng: random.Random,
    iteration: int,
    shuffle_mode: str,
    null_basis: str,
    other_frame_selection: str,
    codon_to_aa: dict[str, str],
    aa_to_codons: dict[str, list[str]],
    codon_probabilities: dict[str, dict[str, float]] | None = None,
) -> str:
    seq = str(core_dna).upper()
    if not seq:
        raise ValueError("frame-aware null shuffling requires non-empty core DNA")
    basis = str(null_basis).strip().lower()
    if not basis:
        raise ValueError("conservation.frameaware_null_basis must be non-empty")
    frame_offset = int(frame)

    if basis == "translated_frame_synonymous":
        # Frame contract is 0/1/2; strand carries the other half of 6-frame space.
        # Current caveat: for single-genome/intra-candidate tests this null is often
        # weakly informative because it preserves translated-frame amino-acid identity
        # by construction. It is kept as a forward-compatible basis for future
        # cross-genome/inter-genome conservation analyses.
        if frame_offset not in {0, 1, 2}:
            raise ValueError(
                "frame must be 0/1/2 (with strand in a separate field) for "
                f"translated_frame_synonymous null basis, got {frame_offset}"
            )
        if frame_offset >= len(seq):
            return seq
        prefix = seq[:frame_offset]
        shifted = seq[frame_offset:]
        codon_nt = (len(shifted) // 3) * 3
        codon_region = shifted[:codon_nt]
        suffix = shifted[codon_nt:]
        if not codon_region:
            return prefix + suffix
        shuffled_region = _synonymous_shuffle_mode(
            dna=codon_region,
            rng=rng,
            mode=shuffle_mode,
            codon_probabilities=codon_probabilities,
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )
        return prefix + shuffled_region + suffix

    if basis == "frame_agnostic_other_frames":
        if frame_offset not in {0, 1, 2}:
            raise ValueError(
                "frame must be 0/1/2 (with strand in a separate field) for "
                f"frame_agnostic_other_frames null basis, got {frame_offset}"
            )
        other_frames = [offset for offset in (0, 1, 2) if offset != frame_offset]
        selection = str(other_frame_selection).strip().lower()
        if selection == "cycle":
            selected_frame = other_frames[int(iteration) % len(other_frames)]
        elif selection == "random":
            selected_frame = rng.choice(other_frames)
        else:
            raise ValueError(
                "Unsupported conservation.frameaware_other_frame_selection "
                f"'{other_frame_selection}'. Expected one of: cycle, random"
            )
        if selected_frame >= len(seq):
            return seq
        prefix = seq[:selected_frame]
        shifted = seq[selected_frame:]
        codon_nt = (len(shifted) // 3) * 3
        codon_region = shifted[:codon_nt]
        suffix = shifted[codon_nt:]
        if not codon_region:
            return prefix + suffix
        shuffled_region = _synonymous_shuffle_mode(
            dna=codon_region,
            rng=rng,
            mode=shuffle_mode,
            codon_probabilities=codon_probabilities,
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )
        return prefix + shuffled_region + suffix

    raise ValueError(
        f"Unsupported conservation.frameaware_null_basis '{null_basis}'. "
        "Expected one of: translated_frame_synonymous, frame_agnostic_other_frames"
    )


def run_conservation_frameaware(
    ranked_tsv: Path | None,
    occurrences_tsv: Path,
    contigs_fna: Path,
    out_tsv: Path,
    shuffle_iterations: int,
    top_n: int,
    seed: int,
    shuffle_mode: str = "within_aa_permutation",
    codon_usage_json: Path | None = None,
    codon_usage_scope: str = "per_genome",
    null_basis: str = "frame_agnostic_other_frames",
    other_frame_selection: str = "cycle",
    genetic_table: int = DEFAULT_GENETIC_TABLE,
    candidate_source: str = "ranking",
    esm_scores_tsv: Path | None = None,
    dataset_tsv: Path | None = None,
    selection_scope: str = "global",
) -> None:
    ranked = _select_conservation_candidates(
        ranked_tsv=ranked_tsv,
        esm_scores_tsv=esm_scores_tsv,
        dataset_tsv=dataset_tsv,
        candidate_source=candidate_source,
        selection_scope=selection_scope,
        top_n=int(top_n),
    )
    occurrences = pd.read_csv(occurrences_tsv, sep="\t")
    validate_occurrences_tsv(occurrences)
    source_norm = str(candidate_source).strip().lower()

    contigs = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(str(contigs_fna), "fasta")
    }
    codon_to_aa, aa_to_codons = codon_maps_for_table(int(genetic_table))
    mode_norm = str(shuffle_mode).strip().lower()
    if not mode_norm:
        raise ValueError("conservation.shuffle_mode must be non-empty")
    weighted_profiles: CodonUsageProfiles | None = None
    weighted_scope = str(codon_usage_scope).strip().lower()
    if not weighted_scope:
        raise ValueError("conservation.codon_usage_scope must be non-empty")
    weighted_basis = ""
    if mode_norm == "weighted_synonymous_replacement":
        if codon_usage_json is None:
            raise ValueError(
                "conservation.shuffle_mode=weighted_synonymous_replacement requires codon_usage.json input"
            )
        weighted_profiles, weighted_scope, weighted_basis, payload_table = (
            _load_codon_usage(
                codon_usage_json=codon_usage_json,
                requested_scope=weighted_scope,
            )
        )
        if int(payload_table) != int(genetic_table):
            raise ValueError(
                f"codon usage genetic_table mismatch: conservation requested '{int(genetic_table)}' "
                f"but codon_usage artifact is '{int(payload_table)}'"
            )

    rows: list[dict[str, object]] = []

    for candidate in ranked.itertuples(index=False):
        cid = str(candidate.candidate_id)
        subset = occurrences[occurrences["candidate_id"] == cid].copy()
        if subset.empty:
            raise ValueError(
                f"No mapped occurrences found for ranked candidate_id '{cid}'"
            )
        total = int(len(subset))
        observed_recurrence = int(subset["genome_id"].nunique())

        observed_peptides: list[str] = []
        observed_survived = 0
        for hit in subset.itertuples(index=False):
            hit_row = pd.Series(hit._asdict())
            dna = _core_dna(hit_row, contigs)
            peptide = _translate_frameaware(
                dna, int(hit_row["frame"]), int(genetic_table)
            )
            include, peptide_out = _normalize_translated_peptide(peptide)
            if include:
                observed_survived += 1
                observed_peptides.append(peptide_out)

        observed_survival = float(observed_survived / total) if total > 0 else 0.0
        observed_identity = _pairwise_identity(observed_peptides)
        observed_identity_was_nan = math.isnan(observed_identity)
        if math.isnan(observed_identity):
            observed_identity = 0.0

        null_survival_scores: list[float] = []
        null_identity_scores: list[float] = []
        null_identity_had_nan = False

        for iteration in range(int(shuffle_iterations)):
            iter_rng = random.Random(_candidate_iteration_seed(cid, seed, iteration))
            shuffled_peptides: list[str] = []
            survived = 0
            for hit in subset.itertuples(index=False):
                hit_row = pd.Series(hit._asdict())
                dna = _core_dna(hit_row, contigs)
                codon_probs = None
                if mode_norm == "weighted_synonymous_replacement":
                    if weighted_profiles is None:
                        raise ValueError(
                            "weighted_synonymous_replacement requires validated codon usage profiles"
                        )
                    codon_probs = _codon_probabilities_for_hit(
                        hit_row=hit_row,
                        scope=weighted_scope,
                        profiles=weighted_profiles,
                    )
                shuffled_dna = _shuffled_core_dna_for_null(
                    core_dna=dna,
                    frame=int(hit_row["frame"]),
                    rng=iter_rng,
                    iteration=iteration,
                    shuffle_mode=shuffle_mode,
                    null_basis=null_basis,
                    other_frame_selection=other_frame_selection,
                    codon_probabilities=codon_probs,
                    codon_to_aa=codon_to_aa,
                    aa_to_codons=aa_to_codons,
                )
                peptide = _translate_frameaware(
                    shuffled_dna,
                    int(hit_row["frame"]),
                    int(genetic_table),
                )
                include, peptide_out = _normalize_translated_peptide(peptide)
                if include:
                    survived += 1
                    shuffled_peptides.append(peptide_out)
            survival_score = float(survived / total) if total > 0 else 0.0
            identity_score = _pairwise_identity(shuffled_peptides)
            null_survival_scores.append(survival_score)
            if math.isnan(identity_score):
                null_identity_had_nan = True
                null_identity_scores.append(0.0)
            else:
                null_identity_scores.append(float(identity_score))

        if null_survival_scores:
            null_survival_mean = float(np.mean(null_survival_scores))
            null_survival_std = float(np.std(null_survival_scores, ddof=0))
            ge_survival = sum(
                1 for value in null_survival_scores if value >= observed_survival
            )
            p_survival = float((ge_survival + 1) / (len(null_survival_scores) + 1))
        else:
            null_survival_mean = 0.0
            null_survival_std = 0.0
            p_survival = 1.0

        if null_identity_scores:
            null_identity_mean = float(np.mean(null_identity_scores))
            null_identity_std = float(np.std(null_identity_scores, ddof=0))
            ge_identity = sum(
                1 for value in null_identity_scores if value >= observed_identity
            )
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
            f"frameaware_translation_table{int(genetic_table)}:{shuffle_mode}:frame_offset_0based:"
            f"stop_handling=trim_terminal_stop:null_basis={null_basis}:"
            f"candidate_source={source_norm}:selection_scope={selection_scope}"
        )
        if str(null_basis).strip().lower() == "frame_agnostic_other_frames":
            notes = (
                f"{notes}:other_frame_selection="
                f"{str(other_frame_selection).strip().lower()}"
            )
        if mode_norm == "weighted_synonymous_replacement":
            notes = f"{notes}:scope={weighted_scope}:basis={weighted_basis}"
        if observed_identity_was_nan:
            notes = f"{notes}:observed_identity=undefined_to_zero"
        if null_identity_had_nan:
            notes = f"{notes}:null_identity_nan_to_zero=true"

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
        ranked_tsv=_optional_input_path(getattr(snakemake.input, "ranked_tsv", None)),
        occurrences_tsv=Path(snakemake.input.occurrences_tsv),
        contigs_fna=Path(snakemake.input.contigs_fna),
        out_tsv=Path(snakemake.output.tsv),
        shuffle_iterations=int(snakemake.params.shuffle_iterations),
        top_n=int(snakemake.params.top_n),
        seed=int(snakemake.params.seed),
        shuffle_mode=str(snakemake.params.shuffle_mode),
        codon_usage_json=codon_usage_path,
        codon_usage_scope=str(snakemake.params.codon_usage_scope),
        null_basis=str(snakemake.params.null_basis),
        other_frame_selection=str(snakemake.params.other_frame_selection),
        genetic_table=int(snakemake.params.genetic_table),
        candidate_source=str(snakemake.params.candidate_source),
        esm_scores_tsv=_optional_input_path(getattr(snakemake.input, "esm_tsv", None)),
        dataset_tsv=Path(snakemake.input.dataset_tsv),
        selection_scope=str(snakemake.params.selection_scope),
    )
