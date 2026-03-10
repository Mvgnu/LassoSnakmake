import hashlib
import json
import math
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from workflow.contracts.codons import codon_maps_for_table
from workflow.contracts.json_contracts import CodonUsageProfile, validate_codon_usage_payload
from workflow.contracts.tsv import (
    validate_conservation_metrics_tsv,
    validate_esm_scores_tsv,
    validate_occurrences_tsv,
    validate_precursor_dataset_tsv,
    validate_ranked_candidates_tsv,
)
from workflow.scripts.utils.translation import (
    DEFAULT_GENETIC_TABLE,  # import from translation util
)

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


CodonUsageProfiles = dict[str, CodonUsageProfile]


def _pairwise_identity(peptides: list[str]) -> float:
    if len(peptides) < 2:
        return float("nan")
    total = 0.0
    count = 0
    for i in range(len(peptides)):
        for j in range(i + 1, len(peptides)):
            p1 = peptides[i]
            p2 = peptides[j]
            m = min(len(p1), len(p2))
            if m > 0:
                matches = sum(1 for a, b in zip(p1[:m], p2[:m]) if a == b)
                total += matches / m
                count += 1
    return total / count if count else float("nan")


def _synonymous_shuffle_mode(
    dna: str,
    rng: random.Random,
    mode: str,
    codon_to_aa: dict[str, str],
    aa_to_codons: dict[str, list[str]],
    codon_probabilities: dict[str, dict[str, float]] | None = None,
) -> str:
    codon_count = len(dna) // 3
    codons = [dna[i * 3 : (i + 1) * 3] for i in range(codon_count)]
    trailing_nt_remainder = dna[codon_count * 3 :]
    if not codons:
        raise ValueError(
            "synonymous shuffle requires at least one full codon (input length must be >= 3 nt)"
        )

    mode_norm = str(mode).lower()  # no hidden defaults

    if mode_norm == "within_aa_permutation":
        aa_to_positions: dict[str, list[int]] = {}
        aa_group_codons: dict[str, list[str]] = {}
        for idx, codon in enumerate(codons):
            aa = codon_to_aa.get(codon)
            if aa is None:
                raise ValueError(
                    f"within_aa_permutation received codon '{codon}' not present in provided codon map at index {idx}"
                )
            # Keep the first codon fixed to preserve the observed start choice.
            if idx != 0:
                aa_to_positions.setdefault(aa, []).append(idx)
                aa_group_codons.setdefault(aa, []).append(codon)

        shuffled = list(codons)
        for aa, positions in aa_to_positions.items():
            codon_list = aa_group_codons[aa][:]
            if len(codon_list) >= 2:
                rng.shuffle(codon_list)
                # positions[i] gets codon_list[i]
                for pos, codon in zip(positions, codon_list):
                    shuffled[pos] = codon
        # Keep trailing 1-2 nt unchanged because they are outside codon space.
        return "".join(shuffled) + trailing_nt_remainder

    if mode_norm == "synonymous_replacement":
        replaced_codons: list[str] = []
        for codon in codons:
            aa = codon_to_aa.get(codon)
            if aa is None:
                raise ValueError(
                    f"synonymous_replacement received codon '{codon}' not present in provided codon map"
                )
            choices = aa_to_codons[aa]
            replaced_codons.append(rng.choice(choices))
        return "".join(replaced_codons) + trailing_nt_remainder

    if mode_norm == "weighted_synonymous_replacement":
        if codon_probabilities is None:
            raise ValueError(
                "weighted_synonymous_replacement requires codon probability profiles"
            )
        weighted_codons: list[str] = []
        for codon in codons:
            aa = codon_to_aa.get(codon)
            if aa is None:
                raise ValueError(
                    "weighted_synonymous_replacement received codon "
                    f"'{codon}' not present in provided codon map"
                )
            choices = aa_to_codons[aa]
            aa_probs = codon_probabilities[aa]
            weights = [float(aa_probs[codon_choice]) for codon_choice in choices]
            weighted_codons.append(rng.choices(choices, weights=weights, k=1)[0])
        return "".join(weighted_codons) + trailing_nt_remainder

    raise ValueError(
        f"Unsupported conservation.shuffle_mode '{mode}'. "
        "Expected one of: within_aa_permutation, synonymous_replacement, weighted_synonymous_replacement"
    )


def _candidate_iteration_seed(candidate_id: str, seed: int, iteration: int) -> int:
    token_raw = f"{candidate_id}:{int(iteration)}"
    token = int(
        hashlib.blake2b(token_raw.encode("utf-8"), digest_size=8).hexdigest(), 16
    )
    return token ^ int(seed)


def _load_codon_usage(
    codon_usage_json: Path,
    requested_scope: str,
) -> tuple[CodonUsageProfiles, str, str, int]:
    payload = json.loads(codon_usage_json.read_text(encoding="utf-8"))
    validate_codon_usage_payload(payload)
    payload_scope = str(payload["scope"])
    scope_norm = str(requested_scope).strip().lower()
    if scope_norm and payload_scope != scope_norm:
        raise ValueError(
            f"codon usage scope mismatch: conservation requested '{scope_norm}' "
            f"but codon_usage artifact is '{payload_scope}'"
        )
    # Payload shape is guaranteed by validate_codon_usage_payload.
    profiles: CodonUsageProfiles = payload["profiles"]
    payload_table = int(payload["genetic_table"])
    return profiles, payload_scope, str(payload["basis"]), payload_table


def _codon_probabilities_for_hit(
    hit_row: pd.Series,
    scope: str,
    profiles: CodonUsageProfiles,
) -> dict[str, dict[str, float]]:
    scope_norm = str(scope).lower()
    if scope_norm == "per_genome":
        profile_key = str(hit_row["genome_id"])
    elif scope_norm == "global":
        profile_key = "__global__"
    else:
        raise ValueError(f"Unsupported codon usage scope: {scope}")

    profile = profiles[profile_key]
    aa_map = profile["aa"]
    return {
        str(aa): {str(codon): float(prob) for codon, prob in codon_probs.items()}
        for aa, codon_probs in aa_map.items()
    }


def _core_dna(row: pd.Series, contigs: dict[str, str]) -> str:
    contig_id = str(row["contig_id"])
    contig = contigs[contig_id]
    dna = contig[int(row["nt_start_core"]) : int(row["nt_end_core"])]
    if str(row["strand"]) == "-":
        dna = str(Seq(dna).reverse_complement())
    return dna


def _select_conservation_candidates(
    ranked_tsv: Path | None,
    esm_scores_tsv: Path | None,
    dataset_tsv: Path | None,
    candidate_source: str,
    selection_scope: str,
    top_n: int,
) -> pd.DataFrame:
    source_norm = str(candidate_source).strip().lower()
    scope_norm = str(selection_scope).strip().lower()
    if scope_norm not in {"global", "per_genome"}:
        raise ValueError(
            "Unsupported conservation.selection_scope "
            f"'{selection_scope}' (expected global|per_genome)"
        )
    candidate_genomes: pd.DataFrame | None = None
    if scope_norm == "per_genome":
        if dataset_tsv is None:
            raise ValueError(
                "conservation.selection_scope=per_genome requires precursor_dataset.tsv input"
            )
        dataset = pd.read_csv(dataset_tsv, sep="\t")
        validate_precursor_dataset_tsv(dataset)
        candidate_genomes = (
            dataset[["candidate_id", "genome_id"]]
            .astype(str)
            .drop_duplicates()
            .sort_values(["candidate_id"], kind="mergesort")
        )
    if source_norm == "ranking":
        if ranked_tsv is None:
            raise ValueError(
                "conservation.candidate_source=ranking requires ranked_candidates.tsv input"
            )
        ranked = pd.read_csv(ranked_tsv, sep="\t")
        validate_ranked_candidates_tsv(
            ranked[["candidate_id", "candidate_rank", "composite_score"]]
        )
        ranked = ranked.sort_values(
            ["candidate_rank", "candidate_id"], kind="mergesort"
        ).reset_index(drop=True)
        if scope_norm == "global":
            if top_n > 0:
                ranked = ranked.head(int(top_n)).copy()
        else:
            assert candidate_genomes is not None
            ranked = ranked.merge(candidate_genomes, on="candidate_id", how="left")
            ranked = ranked.groupby("genome_id", sort=True, group_keys=False).head(
                int(top_n)
            )
            ranked = ranked.sort_values(
                ["genome_id", "candidate_rank", "candidate_id"], kind="mergesort"
            ).reset_index(drop=True)
        return ranked[["candidate_id", "candidate_rank", "composite_score"]].copy()

    if source_norm == "esm_scores":
        if esm_scores_tsv is None:
            raise ValueError(
                "conservation.candidate_source=esm_scores requires esm_scores.tsv input"
            )
        esm_scores = pd.read_csv(esm_scores_tsv, sep="\t")
        validate_esm_scores_tsv(esm_scores)
        ranked = (
            esm_scores.sort_values(
                ["esm_similarity_score", "candidate_id"],
                ascending=[False, True],
                kind="mergesort",
            )
            .reset_index(drop=True)
            .copy()
        )
        if scope_norm == "global":
            if top_n > 0:
                ranked = ranked.head(int(top_n)).copy()
        else:
            assert candidate_genomes is not None
            ranked = ranked.merge(candidate_genomes, on="candidate_id", how="left")
            ranked = ranked.groupby("genome_id", sort=True, group_keys=False).head(
                int(top_n)
            )
            ranked = ranked.sort_values(
                ["genome_id", "esm_similarity_score", "candidate_id"],
                ascending=[True, False, True],
                kind="mergesort",
            ).reset_index(drop=True)
        ranked["candidate_rank"] = np.arange(1, len(ranked) + 1, dtype=int)
        ranked["composite_score"] = ranked["esm_similarity_score"].astype(float)
        return ranked[["candidate_id", "candidate_rank", "composite_score"]].copy()

    raise ValueError(
        "Unsupported conservation.candidate_source "
        f"'{candidate_source}' (expected ranking|esm_scores)"
    )


def run_conservation(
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
    mode_norm = str(shuffle_mode).lower()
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
        # candidate_id is a stable dataset key (not the matching key itself).
        cid = str(candidate.candidate_id)
        # candidate_occurrences.tsv is already sequence-mapped upstream; filter by provenance key.
        subset = occurrences[occurrences["candidate_id"] == cid].copy()
        if subset.empty:
            raise ValueError(
                f"No mapped occurrences found for ranked candidate_id '{cid}'"
            )

        # Recurrence = number of distinct genomes with >=1 mapped occurrence for this candidate.
        observed_recurrence = int(subset["genome_id"].nunique())

        observed_dna: list[str] = []
        for hit in subset.itertuples(index=False):
            # Coordinates from mapping output re-fetch the exact core DNA window per hit.
            dna = _core_dna(pd.Series(hit._asdict()), contigs)
            observed_dna.append(dna)

        observed_identity_raw = _pairwise_identity(observed_dna)
        observed_identity_was_nan = math.isnan(observed_identity_raw)
        observed_identity = (
            0.0 if observed_identity_was_nan else float(observed_identity_raw)
        )

        null_scores: list[float] = []
        null_identity_had_nan = False

        for iteration in range(int(shuffle_iterations)):
            iter_rng = random.Random(_candidate_iteration_seed(cid, seed, iteration))
            shuffled_dna_instances: list[str] = []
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
                shuffled_dna = _synonymous_shuffle_mode(
                    dna=dna,
                    rng=iter_rng,
                    mode=shuffle_mode,
                    codon_probabilities=codon_probs,
                    codon_to_aa=codon_to_aa,
                    aa_to_codons=aa_to_codons,
                )
                shuffled_dna_instances.append(shuffled_dna)
            score = _pairwise_identity(shuffled_dna_instances)
            if math.isnan(score):
                null_identity_had_nan = True
                null_scores.append(0.0)
            else:
                null_scores.append(score)

        if null_scores:
            null_mean = float(np.mean(null_scores))
            null_std = float(np.std(null_scores, ddof=0))
            ge_count = sum(1 for value in null_scores if value >= observed_identity)
            p_value = float((ge_count + 1) / (len(null_scores) + 1))
            z_score = (
                float((observed_identity - null_mean) / null_std)
                if null_std > 0
                else 0.0
            )
        else:
            null_mean = 0.0
            null_std = 0.0
            p_value = 1.0
            z_score = 0.0

        notes = (
            f"synonymous_codon_shuffle_table{int(genetic_table)}:{shuffle_mode}:"
            f"candidate_source={source_norm}:selection_scope={selection_scope}"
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
                "observed_identity": round(float(observed_identity), 8),
                "null_N": int(shuffle_iterations),
                "null_mean": round(float(null_mean), 8),
                "null_std": round(float(null_std), 8),
                "p_value": round(float(p_value), 8),
                "z_score": round(float(z_score), 8),
                "notes": notes,
            }
        )

    out_df = pd.DataFrame(rows)
    if out_df.empty:
        out_df = pd.DataFrame(
            columns=[
                "candidate_id",
                "observed_recurrence",
                "observed_identity",
                "null_N",
                "null_mean",
                "null_std",
                "p_value",
                "z_score",
                "notes",
            ]
        )
    else:
        out_df = out_df.sort_values(["candidate_id"], kind="mergesort")

    validate_conservation_metrics_tsv(
        out_df[
            [
                "candidate_id",
                "observed_recurrence",
                "observed_identity",
                "null_N",
                "null_mean",
                "null_std",
                "p_value",
                "z_score",
            ]
        ]
    )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


def _optional_input_path(raw: object) -> Path | None:
    if isinstance(raw, (list, tuple)):
        if not raw:
            return None
        raw = raw[0]
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    return Path(text)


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

    run_conservation(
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
        genetic_table=int(snakemake.params.genetic_table),
        candidate_source=str(snakemake.params.candidate_source),
        esm_scores_tsv=_optional_input_path(getattr(snakemake.input, "esm_tsv", None)),
        dataset_tsv=Path(snakemake.input.dataset_tsv),
        selection_scope=str(snakemake.params.selection_scope),
    )
