import math
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.ids import peptide_hash
from workflow.contracts.tsv import (
    validate_conservation_frameaware_tsv,
    validate_orfs_tsv,
)
from workflow.scripts.conservation.check_conservation import (
    DEFAULT_GENETIC_TABLE,
    CodonUsageProfiles,
    _optional_input_path,
    _codon_probabilities_for_genome,
    _load_codon_usage,
    _orf_dna,
    _pairwise_identity,
    _select_conservation_orfs,
    _selection_iteration_seed,
    _synonymous_shuffle_mode,
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


ORF_LOCAL_SELECTED_FRAME = 0


def _translate_frameaware(
    orf_dna: str,
    frame_offset: int,
    genetic_table: int = DEFAULT_GENETIC_TABLE,
) -> str:
    seq = str(orf_dna).upper()
    if not seq:
        raise ValueError("frame-aware translation requires non-empty ORF DNA")
    offset = int(frame_offset)
    if offset not in {0, 1, 2}:
        raise ValueError(f"frame_offset must be 0/1/2, got {frame_offset}")
    if offset:
        seq = seq[offset:]
    usable = (len(seq) // 3) * 3
    if usable < 3:
        return ""
    return str(Seq(seq[:usable]).translate(table=int(genetic_table), to_stop=False))


def _normalize_translated_peptide(peptide: str) -> tuple[bool, str]:
    if not peptide:
        return False, ""
    if "*" in peptide[:-1]:
        return False, ""
    if peptide.endswith("*"):
        peptide = peptide[:-1]
    return (len(peptide) > 0), peptide


def _shuffled_orf_dna_for_null(
    orf_dna: str,
    rng: random.Random,
    iteration: int,
    shuffle_mode: str,
    null_basis: str,
    other_frame_selection: str,
    codon_to_aa: dict[str, str],
    aa_to_codons: dict[str, list[str]],
    codon_probabilities: dict[str, dict[str, float]] | None = None,
) -> str:
    seq = str(orf_dna).upper()
    if not seq:
        raise ValueError("frame-aware null shuffling requires non-empty ORF DNA")
    basis = str(null_basis).strip().lower()
    if not basis:
        raise ValueError("conservation.frameaware_null_basis must be non-empty")

    if basis == "translated_frame_synonymous":
        codon_nt = (len(seq) // 3) * 3
        codon_region = seq[:codon_nt]
        suffix = seq[codon_nt:]
        if not codon_region:
            return suffix
        shuffled_region = _synonymous_shuffle_mode(
            dna=codon_region,
            rng=rng,
            mode=shuffle_mode,
            codon_probabilities=codon_probabilities,
            codon_to_aa=codon_to_aa,
            aa_to_codons=aa_to_codons,
        )
        return shuffled_region + suffix

    if basis == "frame_agnostic_other_frames":
        other_frames = [1, 2]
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
    esm_orf_scores_tsv: Path | None,
    orfs_tsv: Path,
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
    selection_source: str = "ranking",
    selection_scope: str = "global",
    esm_score_mode: str = "top_n_mean",
) -> None:
    selected = _select_conservation_orfs(
        ranked_tsv=ranked_tsv,
        esm_orf_scores_tsv=esm_orf_scores_tsv,
        selection_source=selection_source,
        selection_scope=selection_scope,
        top_n=int(top_n),
        esm_score_mode=esm_score_mode,
    )
    orfs = pd.read_csv(orfs_tsv, sep="\t")
    validate_orfs_tsv(orfs)
    contigs = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(str(contigs_fna), "fasta")
    }
    codon_to_aa, aa_to_codons = codon_maps_for_table(int(genetic_table))
    mode_norm = str(shuffle_mode).strip().lower()
    if not mode_norm:
        raise ValueError("conservation.shuffle_mode must be non-empty")
    weighted_scope = str(codon_usage_scope).strip().lower()
    if not weighted_scope:
        raise ValueError("conservation.codon_usage_scope must be non-empty")
    weighted_profiles: CodonUsageProfiles | None = None
    weighted_basis = ""
    if mode_norm == "weighted_synonymous_replacement":
        if codon_usage_json is None:
            raise ValueError(
                "conservation.shuffle_mode=weighted_synonymous_replacement requires codon_usage.json input"
            )
        weighted_profiles, weighted_scope, weighted_basis, payload_table = _load_codon_usage(
            codon_usage_json=codon_usage_json,
            requested_scope=weighted_scope,
        )
        if int(payload_table) != int(genetic_table):
            raise ValueError(
                f"codon usage genetic_table mismatch: conservation requested '{int(genetic_table)}' but codon_usage artifact is '{int(payload_table)}'"
            )

    by_hash = {
        str(group_key): group.copy()
        for group_key, group in orfs.groupby(orfs["peptide_hash"].astype(str), sort=False)
    }
    source_norm = str(selection_source).strip().lower()
    rows: list[dict[str, object]] = []

    for selected_orf in selected.itertuples(index=False):
        selected_orf_id = str(selected_orf.orf_id)
        selected_hash = peptide_hash(str(selected_orf.peptide_seq))
        subset = by_hash[selected_hash]
        total = int(len(subset))
        observed_recurrence = int(subset["genome_id"].astype(str).nunique())

        observed_peptides: list[str] = []
        observed_survived = 0
        for hit in subset.itertuples(index=False):
            orf_dna = _orf_dna(pd.Series(hit._asdict()), contigs)
            peptide = _translate_frameaware(
                orf_dna,
                ORF_LOCAL_SELECTED_FRAME,
                int(genetic_table),
            )
            include, peptide_out = _normalize_translated_peptide(peptide)
            if include:
                observed_survived += 1
                observed_peptides.append(peptide_out)

        observed_survival = float(observed_survived / total)
        observed_identity_raw = _pairwise_identity(observed_peptides)
        observed_identity_was_nan = math.isnan(observed_identity_raw)
        observed_identity = 0.0 if observed_identity_was_nan else float(observed_identity_raw)

        null_survival_scores: list[float] = []
        null_identity_scores: list[float] = []
        null_identity_had_nan = False
        for iteration in range(int(shuffle_iterations)):
            iter_rng = random.Random(
                _selection_iteration_seed(selected_orf_id, seed, iteration)
            )
            shuffled_peptides: list[str] = []
            survived = 0
            for hit in subset.itertuples(index=False):
                orf_dna = _orf_dna(pd.Series(hit._asdict()), contigs)
                codon_probs = None
                if mode_norm == "weighted_synonymous_replacement":
                    if weighted_profiles is None:
                        raise ValueError(
                            "weighted_synonymous_replacement requires validated codon usage profiles"
                        )
                    codon_probs = _codon_probabilities_for_genome(
                        genome_id=str(hit.genome_id),
                        scope=weighted_scope,
                        profiles=weighted_profiles,
                    )
                shuffled_dna = _shuffled_orf_dna_for_null(
                    orf_dna=orf_dna,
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
                    ORF_LOCAL_SELECTED_FRAME,
                    int(genetic_table),
                )
                include, peptide_out = _normalize_translated_peptide(peptide)
                if include:
                    survived += 1
                    shuffled_peptides.append(peptide_out)
            null_survival_scores.append(float(survived / total))
            identity_score = _pairwise_identity(shuffled_peptides)
            if math.isnan(identity_score):
                null_identity_had_nan = True
                null_identity_scores.append(0.0)
            else:
                null_identity_scores.append(float(identity_score))

        null_survival_mean = float(np.mean(null_survival_scores))
        null_survival_std = float(np.std(null_survival_scores, ddof=0))
        ge_survival = sum(
            1 for value in null_survival_scores if value >= observed_survival
        )
        p_survival = float((ge_survival + 1) / (len(null_survival_scores) + 1))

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

        notes = (
            f"frameaware_translation_table{int(genetic_table)}:{shuffle_mode}:"
            "selected_frame=orf_local_0:stop_handling=trim_terminal_stop:"
            f"null_basis={null_basis}:selection_source={source_norm}:selection_scope={selection_scope}"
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
                "orf_id": selected_orf_id,
                "peptide_hash": selected_hash,
                "genome_id": str(selected_orf.genome_id),
                "contig_id": str(selected_orf.contig_id),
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
                "orf_id",
                "peptide_hash",
                "genome_id",
                "contig_id",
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
        out_df = out_df.sort_values(["genome_id", "orf_id"], kind="mergesort")

    validate_conservation_frameaware_tsv(
        out_df[
            [
                "orf_id",
                "peptide_hash",
                "genome_id",
                "contig_id",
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
        esm_orf_scores_tsv=_optional_input_path(
            getattr(snakemake.input, "esm_tsv", None)
        ),
        orfs_tsv=Path(snakemake.input.orfs_tsv),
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
        selection_source=str(snakemake.params.selection_source),
        selection_scope=str(snakemake.params.selection_scope),
        esm_score_mode=str(snakemake.params.esm_score_mode),
    )
