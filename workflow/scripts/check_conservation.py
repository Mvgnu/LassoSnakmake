
import hashlib
import json
import math
import random
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.contracts.tsv import validate_conservation_metrics_tsv
from workflow.contracts.tsv import (
    validate_occurrences_tsv,
    validate_ranked_candidates_tsv,
)

BACTERIAL_TABLE = CodonTable.unambiguous_dna_by_id[11]
CODON_TO_AA = dict(BACTERIAL_TABLE.forward_table)
AA_TO_CODONS: dict[str, list[str]] = {}
for codon, aa in CODON_TO_AA.items():
    AA_TO_CODONS.setdefault(aa, []).append(codon)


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
            if m == 0:
                continue
            matches = sum(1 for a, b in zip(p1[:m], p2[:m]) if a == b)
            total += matches / m
            count += 1
    return total / count if count else float("nan")


def _synonymous_shuffle(dna: str, rng: random.Random) -> str:
    return _synonymous_shuffle_mode(dna=dna, rng=rng, mode="within_aa_permutation")


def _synonymous_shuffle_mode(
    dna: str,
    rng: random.Random,
    mode: str,
    codon_probabilities: dict[str, dict[str, float]] | None = None,
) -> str:
    codon_count = len(dna) // 3
    codons = [dna[i * 3 : (i + 1) * 3] for i in range(codon_count)]
    remainder = dna[codon_count * 3 :]
    if not codons:
        return dna

    mode_norm = str(mode or "within_aa_permutation").lower()

    if mode_norm == "within_aa_permutation":
        aa_to_positions: dict[str, list[int]] = {}
        aa_to_codons: dict[str, list[str]] = {}
        for idx, codon in enumerate(codons):
            aa = CODON_TO_AA.get(codon)
            # Keep the first codon fixed to preserve the observed start choice.
            if idx == 0 or aa is None:
                continue
            aa_to_positions.setdefault(aa, []).append(idx)
            aa_to_codons.setdefault(aa, []).append(codon)

        shuffled = list(codons)
        for aa, positions in aa_to_positions.items():
            codon_list = aa_to_codons[aa][:]
            if len(codon_list) < 2:
                continue
            rng.shuffle(codon_list)
            for pos, codon in zip(positions, codon_list):
                shuffled[pos] = codon
        return "".join(shuffled) + remainder

    if mode_norm == "synonymous_replacement":
        shuffled: list[str] = []
        for codon in codons:
            aa = CODON_TO_AA.get(codon)
            if aa is None:
                shuffled.append(codon)
                continue
            choices = AA_TO_CODONS.get(aa, [codon])
            shuffled.append(rng.choice(choices))
        return "".join(shuffled) + remainder

    if mode_norm == "weighted_synonymous_replacement":
        if codon_probabilities is None:
            raise ValueError(
                "weighted_synonymous_replacement requires codon probability profiles"
            )
        shuffled: list[str] = []
        for codon in codons:
            aa = CODON_TO_AA.get(codon)
            if aa is None:
                shuffled.append(codon)
                continue
            choices = AA_TO_CODONS.get(aa, [codon])
            aa_probs = codon_probabilities.get(aa, {})
            weights = [float(aa_probs.get(choice, 0.0)) for choice in choices]
            if sum(weights) <= 0.0:
                shuffled.append(rng.choice(choices))
            else:
                shuffled.append(rng.choices(choices, weights=weights, k=1)[0])
        return "".join(shuffled) + remainder

    raise ValueError(
        f"Unsupported conservation.shuffle_mode '{mode}'. "
        "Expected one of: within_aa_permutation, synonymous_replacement, weighted_synonymous_replacement"
    )


def _candidate_iteration_seed(candidate_id: str, seed: int, iteration: int) -> int:
    token_raw = f"{candidate_id}:{int(iteration)}"
    token = int(hashlib.blake2b(token_raw.encode("utf-8"), digest_size=8).hexdigest(), 16)
    return token ^ int(seed)


def _load_codon_usage(
    codon_usage_json: Path,
    requested_scope: str,
) -> tuple[dict[str, dict[str, object]], str, str]:
    payload = json.loads(codon_usage_json.read_text(encoding="utf-8"))
    validate_codon_usage_payload(payload)
    payload_scope = str(payload.get("scope", ""))
    scope_norm = str(requested_scope or "").lower()
    if scope_norm and payload_scope != scope_norm:
        raise ValueError(
            f"codon usage scope mismatch: conservation requested '{scope_norm}' "
            f"but codon_usage artifact is '{payload_scope}'"
        )
    profiles = payload.get("profiles", {})
    if not isinstance(profiles, dict) or not profiles:
        raise ValueError("codon usage profiles are missing or empty")
    return profiles, payload_scope, str(payload.get("basis", ""))


def _codon_probabilities_for_hit(
    hit_row: pd.Series,
    scope: str,
    profiles: dict[str, dict[str, object]],
) -> dict[str, dict[str, float]]:
    scope_norm = str(scope).lower()
    if scope_norm == "per_genome":
        profile_key = str(hit_row["genome_id"])
    elif scope_norm == "global":
        profile_key = "__global__"
    else:
        raise ValueError(f"Unsupported codon usage scope: {scope}")

    profile = profiles.get(profile_key)
    if not isinstance(profile, dict):
        raise ValueError(f"Missing codon usage profile for key '{profile_key}'")
    aa_map = profile.get("aa", {})
    if not isinstance(aa_map, dict):
        raise ValueError(f"Invalid codon usage profile format for key '{profile_key}'")
    out: dict[str, dict[str, float]] = {}
    for aa, codon_probs in aa_map.items():
        if isinstance(codon_probs, dict):
            out[str(aa)] = {str(codon): float(prob) for codon, prob in codon_probs.items()}
    return out


def _core_dna(row: pd.Series, contigs: dict[str, str]) -> str:
    contig_id = str(row["contig_id"])
    if contig_id not in contigs:
        raise ValueError(f"occurrence contig_id not found in contigs FASTA: {contig_id}")
    contig = contigs[contig_id]
    dna = contig[int(row["nt_start_core"]) : int(row["nt_end_core"])]
    if str(row["strand"]) == "-":
        dna = str(Seq(dna).reverse_complement())
    return dna


def run_conservation(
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

        observed_recurrence = int(subset["genome_id"].nunique()) if not subset.empty else 0

        observed_dna: list[str] = []
        for hit in subset.itertuples(index=False):
            dna = _core_dna(pd.Series(hit._asdict()), contigs)
            if dna:
                observed_dna.append(dna)

        observed_identity = _pairwise_identity(observed_dna)
        if math.isnan(observed_identity):
            observed_identity = 0.0

        null_scores: list[float] = []

        for iteration in range(int(shuffle_iterations)):
            iter_rng = random.Random(_candidate_iteration_seed(cid, seed, iteration))
            shuffled_dna_instances: list[str] = []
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
                shuffled_dna = _synonymous_shuffle_mode(
                    dna=dna,
                    rng=iter_rng,
                    mode=shuffle_mode,
                    codon_probabilities=codon_probs,
                )
                if shuffled_dna:
                    shuffled_dna_instances.append(shuffled_dna)
            score = _pairwise_identity(shuffled_dna_instances)
            null_scores.append(0.0 if math.isnan(score) else score)

        if null_scores:
            null_mean = float(np.mean(null_scores))
            null_std = float(np.std(null_scores, ddof=0))
            ge_count = sum(1 for value in null_scores if value >= observed_identity)
            p_value = float((ge_count + 1) / (len(null_scores) + 1))
            z_score = float((observed_identity - null_mean) / null_std) if null_std > 0 else 0.0
        else:
            null_mean = 0.0
            null_std = 0.0
            p_value = 1.0
            z_score = 0.0

        notes = f"synonymous_codon_shuffle_table11:{shuffle_mode}"
        if mode_norm == "weighted_synonymous_replacement":
            notes = f"{notes}:scope={weighted_scope}:basis={weighted_basis}"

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
    )
