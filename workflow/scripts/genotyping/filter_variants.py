"""
License: MIT
Author: Magnus Ohle
"""

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.json_contracts import (
    validate_genotyping_report,
    validate_run_manifest,
)
from workflow.contracts.tsv import (
    validate_genotyping_coverage_summary_tsv,
    validate_genotyping_mapping_qc_tsv,
    validate_genotyping_outliers_tsv,
    validate_genotyping_variants_tsv,
)
from workflow.scripts.genotyping.common import (
    parse_sample_bed_intervals,
    write_json,
    write_tsv,
)


def _variant_id(sample_id: str, contig_id: str, pos0: int, ref: str, alt: str) -> str:
    token = f"{sample_id}|{contig_id}|{int(pos0)}|{ref}|{alt}"
    return hashlib.blake2b(token.encode("utf-8"), digest_size=16).hexdigest()


def _classify_call_state(
    af: float | None, mixed_min: float, mixed_max: float, fixed_min: float
) -> str:
    if af is None:
        return "ambiguous"
    # Keep split-range boundary at fixed_min inside "mixed"; fixed_alt is strictly greater.
    if af > fixed_min:
        return "fixed_alt"
    if mixed_min <= af <= mixed_max:
        return "mixed"
    return "ambiguous"


def _overlaps(start: int, end: int, intervals: list[tuple[int, int]]) -> bool:
    for left, right in intervals:
        if right > start:
            if left >= end:
                return False
            if left < end:
                return True
    return False


def _in_callable(start: int, end: int, intervals: list[tuple[int, int]]) -> bool:
    for left, right in intervals:
        if left <= start and right >= end:
            return True
    return False


def _append_note(existing_notes: str, note: str) -> str:
    values = [token for token in str(existing_notes or "").split(";") if token]
    if note not in values:
        values.append(note)
    return ";".join(values)


def _variant_pileup_positions(row: object) -> set[int]:
    pos0 = int(getattr(row, "pos0"))
    ref = str(getattr(row, "ref")).upper()
    alt = str(getattr(row, "alt")).upper()
    if len(ref) > len(alt):
        deleted = set(range(pos0 + 1, pos0 + len(ref)))
        return deleted if deleted else {pos0}
    return {pos0}


def _load_pileup_lookup(
    pileup_by_pos_tsv_gz: Path | None,
    raw_variants: pd.DataFrame,
) -> dict[tuple[str, str, int], dict[str, object]]:
    if pileup_by_pos_tsv_gz is None or raw_variants.empty:
        return {}
    wanted: dict[tuple[str, str], set[int]] = {}
    for row in raw_variants.itertuples(index=False):
        key = (str(row.sample_id), str(row.contig_id))
        wanted.setdefault(key, set()).update(_variant_pileup_positions(row))
    if not wanted:
        return {}

    lookup: dict[tuple[str, str, int], dict[str, object]] = {}
    for chunk in pd.read_csv(pileup_by_pos_tsv_gz, sep="\t", chunksize=250_000):
        for (sample_id, contig_id), group in chunk.groupby(
            ["sample_id", "contig_id"], sort=False
        ):
            wanted_positions = wanted.get((str(sample_id), str(contig_id)))
            if not wanted_positions:
                continue
            subset = group[group["pos0"].astype(int).isin(wanted_positions)]
            for pileup_row in subset.to_dict("records"):
                lookup[
                    (
                        str(pileup_row["sample_id"]),
                        str(pileup_row["contig_id"]),
                        int(pileup_row["pos0"]),
                    )
                ] = {
                    "dp": int(pileup_row["dp"]),
                    "a": int(pileup_row["a"]),
                    "c": int(pileup_row["c"]),
                    "g": int(pileup_row["g"]),
                    "t": int(pileup_row["t"]),
                    "n": int(pileup_row["n"]),
                    "del": int(pileup_row["del"]),
                    "ins": int(pileup_row["ins"]),
                    "ins_top_seq": None
                    if pd.isna(pileup_row["ins_top_seq"])
                    else str(pileup_row["ins_top_seq"]).upper(),
                    "ins_top_count": None
                    if pd.isna(pileup_row["ins_top_count"])
                    else int(pileup_row["ins_top_count"]),
                }
    return lookup


def _pileup_base_depth(pileup_row: dict[str, object]) -> int:
    return sum(int(pileup_row[base]) for base in ["a", "c", "g", "t", "n"])


def _apply_pileup_support(
    sample_id: str,
    contig_id: str,
    pos0: int,
    ref: str,
    alt: str,
    var_type: str,
    pileup_lookup: dict[tuple[str, str, int], dict[str, object]],
    mixed_af_min: float,
    mixed_af_max: float,
    fixed_af_min: float,
) -> tuple[int | None, int | None, int | None, float | None, str | None, list[str]]:
    if not pileup_lookup:
        return None, None, None, None, None, []

    notes = ["pileup_evidence"]
    pileup_row = pileup_lookup.get((sample_id, contig_id, pos0))
    if pileup_row is None:
        return None, None, None, None, None, ["pileup_missing"]

    ref_base = ref[0].lower()
    alt_base = alt[0].lower()
    if (
        var_type == "snp"
        and len(ref) == 1
        and len(alt) == 1
        and ref_base in {"a", "c", "g", "t", "n"}
        and alt_base in {"a", "c", "g", "t", "n"}
    ):
        dp = _pileup_base_depth(pileup_row)
        ad_ref = int(pileup_row[ref_base])
        ad_alt = int(pileup_row[alt_base])
        af = float(ad_alt / dp) if dp > 0 else None
        call_state = _classify_call_state(af, mixed_af_min, mixed_af_max, fixed_af_min)
        return dp, ad_ref, ad_alt, af, call_state, notes

    if len(alt) > len(ref):
        inserted = alt[len(ref) :].upper()
        top_seq = pileup_row["ins_top_seq"]
        support = (
            int(pileup_row["ins_top_count"])
            if top_seq == inserted and pileup_row["ins_top_count"] is not None
            else 0
        )
        if support == 0:
            notes.append("pileup_insertion_not_top")
        dp = int(pileup_row["dp"])
        af = float(support / dp) if dp > 0 else None
        call_state = _classify_call_state(af, mixed_af_min, mixed_af_max, fixed_af_min)
        return dp, max(0, dp - support), support, af, call_state, notes

    if len(ref) > len(alt):
        deleted_positions = range(pos0 + 1, pos0 + len(ref))
        span_rows = [
            pileup_lookup.get((sample_id, contig_id, deleted_pos))
            for deleted_pos in deleted_positions
        ]
        if not span_rows or any(span_row is None for span_row in span_rows):
            return None, None, None, None, None, ["pileup_missing"]
        dp = min(int(span_row["dp"]) for span_row in span_rows if span_row is not None)
        support = min(
            int(span_row["del"]) for span_row in span_rows if span_row is not None
        )
        af = float(support / dp) if dp > 0 else None
        call_state = _classify_call_state(af, mixed_af_min, mixed_af_max, fixed_af_min)
        return dp, max(0, dp - support), support, af, call_state, notes

    return None, None, None, None, None, []


def filter_and_summarize_variants(
    manifest_json: Path,
    raw_variants_tsv: Path,
    mapping_qc_tsv: Path,
    coverage_summary_tsv: Path,
    repeat_regions_bed: Path,
    callable_regions_bed: Path,
    out_variants_tsv: Path,
    out_outliers_tsv: Path,
    out_report_json: Path,
    min_variant_qual: float,
    min_variant_depth: int,
    fixed_af_min: float,
    mixed_af_min: float,
    mixed_af_max: float,
    low_mapping_rate_threshold: float,
    high_unmapped_rate_threshold: float,
    large_gap_threshold: float,
    mixed_variant_fraction_warn: float,
    pileup_by_pos_tsv_gz: Path | None = None,
    pileup_summary_tsv: Path | None = None,
) -> None:
    mapping_qc = pd.read_csv(mapping_qc_tsv, sep="\t")
    validate_genotyping_mapping_qc_tsv(mapping_qc)
    coverage_summary = pd.read_csv(coverage_summary_tsv, sep="\t")
    validate_genotyping_coverage_summary_tsv(coverage_summary)
    raw_variants = pd.read_csv(raw_variants_tsv, sep="\t")
    pileup_summary = None
    if pileup_summary_tsv is not None and Path(pileup_summary_tsv).exists():
        pileup_summary = pd.read_csv(pileup_summary_tsv, sep="\t")
    pileup_lookup = _load_pileup_lookup(pileup_by_pos_tsv_gz, raw_variants)
    repeat_intervals = parse_sample_bed_intervals(repeat_regions_bed)
    callable_intervals = parse_sample_bed_intervals(callable_regions_bed)

    variant_rows: list[dict[str, object]] = []
    for row in raw_variants.itertuples(index=False):
        sample_id = str(row.sample_id)
        contig_id = str(row.contig_id)
        pos0 = int(row.pos0)
        ref = str(row.ref).upper()
        alt = str(row.alt).upper()
        qual = None if pd.isna(row.qual) else float(row.qual)
        dp = None if pd.isna(row.dp) else int(row.dp)
        ad_ref = None if pd.isna(row.ad_ref) else int(row.ad_ref)
        ad_alt = None if pd.isna(row.ad_alt) else int(row.ad_alt)
        af = None if pd.isna(row.af) else float(row.af)
        var_type = str(row.var_type)
        pileup_dp, pileup_ref, pileup_alt, pileup_af, pileup_state, pileup_notes = (
            _apply_pileup_support(
                sample_id=sample_id,
                contig_id=contig_id,
                pos0=pos0,
                ref=ref,
                alt=alt,
                var_type=var_type,
                pileup_lookup=pileup_lookup,
                mixed_af_min=mixed_af_min,
                mixed_af_max=mixed_af_max,
                fixed_af_min=fixed_af_min,
            )
        )
        if pileup_state is not None:
            dp = pileup_dp
            ad_ref = pileup_ref
            ad_alt = pileup_alt
            af = pileup_af
            call_state = pileup_state
        else:
            call_state = _classify_call_state(
                af, mixed_af_min, mixed_af_max, fixed_af_min
            )

        span_start = pos0
        span_end = pos0 + max(1, len(ref))
        sample_key = (sample_id, contig_id)
        in_repeat_region = _overlaps(
            span_start, span_end, repeat_intervals.get(sample_key, [])
        )
        in_low_coverage_region = not _in_callable(
            span_start, span_end, callable_intervals.get(sample_key, [])
        )

        notes: list[str] = list(pileup_notes)
        if call_state == "mixed":
            notes.append("mixed_allele")
        elif call_state == "ambiguous":
            notes.append("ambiguous_allele")
        if in_repeat_region:
            notes.append("repeat_region")
        if in_low_coverage_region:
            notes.append("low_coverage_region")
        if qual is None or qual < float(min_variant_qual):
            notes.append("low_qual")
        if dp is None or dp < int(min_variant_depth):
            notes.append("low_depth")
        if str(row.filter_raw).lower() not in {"pass", "."}:
            notes.append(f"raw_filter={row.filter_raw}")

        has_raw_filter = any(note.startswith("raw_filter=") for note in notes)
        filtered = ("low_qual" in notes) or ("low_depth" in notes) or has_raw_filter
        filter_status = "filtered" if filtered else "pass"

        variant_rows.append(
            {
                "variant_id": _variant_id(sample_id, contig_id, pos0, ref, alt),
                "sample_id": sample_id,
                "contig_id": contig_id,
                "pos0": int(pos0),
                "ref": ref,
                    "alt": alt,
                    "var_type": var_type,
                "qual": qual,
                "dp": dp,
                "ad_ref": ad_ref,
                "ad_alt": ad_alt,
                "af": af,
                "call_state": call_state,
                "filter_status": filter_status,
                "in_repeat_region": bool(in_repeat_region),
                "in_low_coverage_region": bool(in_low_coverage_region),
                "notes": ";".join(notes),
            }
        )

    variants = pd.DataFrame(variant_rows)
    if variants.empty:
        variants = pd.DataFrame(
            columns=[
                "variant_id",
                "sample_id",
                "contig_id",
                "pos0",
                "ref",
                "alt",
                "var_type",
                "qual",
                "dp",
                "ad_ref",
                "ad_alt",
                "af",
                "call_state",
                "filter_status",
                "in_repeat_region",
                "in_low_coverage_region",
                "notes",
            ]
        )
    else:
        variants = variants.sort_values(
            ["sample_id", "contig_id", "pos0", "variant_id"],
            kind="mergesort",
        )
        pass_mask = variants["filter_status"].astype(str) == "pass"
        pass_variants = variants[pass_mask].copy()
        conflict_indices: set[int] = set()
        if not pass_variants.empty:
            pass_variants["span_start"] = pass_variants["pos0"].astype(int)
            pass_variants["span_end"] = pass_variants["span_start"] + pass_variants[
                "ref"
            ].astype(str).str.len().clip(lower=1)
            pass_variants["is_single_base_snp"] = (
                pass_variants["var_type"].astype(str).eq("snp")
                & pass_variants["ref"].astype(str).str.len().eq(1)
                & pass_variants["alt"].astype(str).str.len().eq(1)
            )
            pass_variants = pass_variants.sort_values(
                ["sample_id", "contig_id", "span_start", "span_end", "variant_id"],
                kind="mergesort",
            )
            for (_sample_id, _contig_id), group in pass_variants.groupby(
                ["sample_id", "contig_id"], sort=True
            ):
                prev_end = -1
                prev_start = -1
                prev_idx: int | None = None
                prev_ref: str | None = None
                prev_is_single_base_snp = False
                for row in group.itertuples(index=True):
                    row_idx = int(row.Index)
                    start = int(row.span_start)
                    end = int(row.span_end)
                    same_pos_multi_alt_snp = (
                        prev_idx is not None
                        and start == prev_start
                        and end == prev_end
                        and bool(prev_is_single_base_snp)
                        and bool(row.is_single_base_snp)
                        and str(prev_ref) == str(row.ref)
                    )
                    if (
                        prev_idx is not None
                        and start < prev_end
                        and not same_pos_multi_alt_snp
                    ):
                        conflict_indices.add(prev_idx)
                        conflict_indices.add(row_idx)
                        prev_end = max(prev_end, end)
                    else:
                        prev_idx = row_idx
                        prev_end = end
                        prev_start = start
                        prev_ref = str(row.ref)
                        prev_is_single_base_snp = bool(row.is_single_base_snp)
        if conflict_indices:
            for row_idx in sorted(conflict_indices):
                notes = _append_note(
                    str(variants.at[row_idx, "notes"]), "overlap_conflict"
                )
                variants.at[row_idx, "notes"] = notes
                variants.at[row_idx, "filter_status"] = "filtered"

        pass_rows = variants[variants["filter_status"].astype(str) == "pass"].copy()
        if not pass_rows.empty:
            single_base_snp = pass_rows[
                pass_rows["var_type"].astype(str).eq("snp")
                & pass_rows["ref"].astype(str).str.len().eq(1)
                & pass_rows["alt"].astype(str).str.len().eq(1)
            ]
            if not single_base_snp.empty:
                dup_mask = single_base_snp.duplicated(
                    ["sample_id", "contig_id", "pos0", "ref"], keep=False
                )
                if dup_mask.any():
                    for row_idx in single_base_snp[dup_mask].index.tolist():
                        variants.at[row_idx, "call_state"] = "mixed"
                        variants.at[row_idx, "notes"] = _append_note(
                            str(variants.at[row_idx, "notes"]), "multi_alt_site"
                        )

        variants = variants.sort_values(
            ["sample_id", "contig_id", "pos0", "variant_id"],
            kind="mergesort",
        )
    validate_genotyping_variants_tsv(variants)

    outlier_rows: list[dict[str, object]] = []
    variant_counts = (
        variants.groupby("sample_id")["variant_id"].count().to_dict()
        if not variants.empty
        else {}
    )
    mixed_counts = (
        variants[variants["call_state"] == "mixed"]
        .groupby("sample_id")["variant_id"]
        .count()
        .to_dict()
        if not variants.empty
        else {}
    )
    repeat_nt_by_sample: dict[str, int] = {}
    for (sample_id, _contig_id), intervals in repeat_intervals.items():
        repeat_nt_by_sample[sample_id] = repeat_nt_by_sample.get(sample_id, 0) + sum(
            max(0, int(end) - int(start)) for start, end in intervals
        )
    total_nt_by_sample = (
        coverage_summary.groupby("sample_id")["contig_len_nt"]
        .sum()
        .astype(int)
        .to_dict()
        if not coverage_summary.empty
        else {}
    )

    for row in mapping_qc.itertuples(index=False):
        sample_id = str(row.sample_id)
        mapping_rate = float(row.mapping_rate)
        unmapped_rate = float(max(0.0, 1.0 - mapping_rate))
        breadth_1x = float(row.breadth_1x)

        if mapping_rate < float(low_mapping_rate_threshold):
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "low_mapping_rate",
                    "severity": "critical"
                    if mapping_rate < (float(low_mapping_rate_threshold) * 0.5)
                    else "warn",
                    "metric_name": "mapping_rate",
                    "metric_value": mapping_rate,
                    "threshold": float(low_mapping_rate_threshold),
                    "evidence_ref": str(mapping_qc_tsv),
                    "followup_hint": "inspect mapping and contamination indicators",
                }
            )
        if unmapped_rate > float(high_unmapped_rate_threshold):
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "high_unmapped_rate",
                    "severity": "warn",
                    "metric_name": "unmapped_rate",
                    "metric_value": unmapped_rate,
                    "threshold": float(high_unmapped_rate_threshold),
                    "evidence_ref": str(mapping_qc_tsv),
                    "followup_hint": "inspect unmapped reads and potential non-reference content",
                }
            )
        if (1.0 - breadth_1x) > float(large_gap_threshold):
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "large_coverage_gaps",
                    "severity": "warn",
                    "metric_name": "gap_fraction",
                    "metric_value": float(1.0 - breadth_1x),
                    "threshold": float(large_gap_threshold),
                    "evidence_ref": str(coverage_summary_tsv),
                    "followup_hint": "inspect low-coverage intervals before interpreting variant absence",
                }
            )

        repeat_nt = int(repeat_nt_by_sample.get(sample_id, 0))
        total_nt = int(total_nt_by_sample.get(sample_id, 0))
        repeat_fraction = float(repeat_nt / total_nt) if total_nt > 0 else 0.0
        if repeat_fraction > 0.2:
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "repeat_heavy",
                    "severity": "info",
                    "metric_name": "repeat_like_fraction",
                    "metric_value": repeat_fraction,
                    "threshold": 0.2,
                    "evidence_ref": str(repeat_regions_bed),
                    "followup_hint": "treat variants in repeat-like intervals cautiously",
                }
            )

        mixed = int(mixed_counts.get(sample_id, 0))
        total_variants = int(variant_counts.get(sample_id, 0))
        mixed_fraction = float(mixed / total_variants) if total_variants > 0 else 0.0
        if mixed_fraction >= float(mixed_variant_fraction_warn):
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "mixed_population_signal",
                    "severity": "warn",
                    "metric_name": "mixed_variant_fraction",
                    "metric_value": mixed_fraction,
                    "threshold": float(mixed_variant_fraction_warn),
                    "evidence_ref": str(out_variants_tsv),
                    "followup_hint": "consider mixed population or contamination follow-up",
                }
            )

        if (mapping_rate < float(low_mapping_rate_threshold)) and (
            unmapped_rate > float(high_unmapped_rate_threshold)
        ):
            outlier_rows.append(
                {
                    "sample_id": sample_id,
                    "outlier_type": "contamination_suspected",
                    "severity": "warn",
                    "metric_name": "mapping_unmapped_combined",
                    "metric_value": unmapped_rate,
                    "threshold": float(high_unmapped_rate_threshold),
                    "evidence_ref": str(mapping_qc_tsv),
                    "followup_hint": "run contamination and insertion-content follow-up on unmapped reads",
                }
            )

    outliers = pd.DataFrame(outlier_rows)
    if outliers.empty:
        outliers = pd.DataFrame(
            columns=[
                "sample_id",
                "outlier_type",
                "severity",
                "metric_name",
                "metric_value",
                "threshold",
                "evidence_ref",
                "followup_hint",
            ]
        )
    else:
        outliers = outliers.sort_values(
            ["sample_id", "outlier_type", "metric_name"], kind="mergesort"
        )
    validate_genotyping_outliers_tsv(outliers)

    manifest = json.loads(manifest_json.read_text(encoding="utf-8"))
    validate_run_manifest(manifest)
    run_id = str(manifest["run_id"])
    config_hash = str(manifest["config_sha256"])
    reference_id = (
        str(mapping_qc.iloc[0]["reference_id"]) if not mapping_qc.empty else ""
    )

    per_sample_summary: dict[str, dict[str, object]] = {}
    for sample_id in sorted(mapping_qc["sample_id"].astype(str).tolist()):
        sample_variants = variants[variants["sample_id"].astype(str) == sample_id]
        sample_outliers = outliers[outliers["sample_id"].astype(str) == sample_id]
        per_sample_summary[sample_id] = {
            "mapping_rate": float(
                mapping_qc.loc[
                    mapping_qc["sample_id"].astype(str) == sample_id, "mapping_rate"
                ].iloc[0]
            ),
            "variant_count": int(len(sample_variants)),
            "variant_fixed": int(
                (sample_variants["call_state"].astype(str) == "fixed_alt").sum()
            ),
            "variant_mixed": int(
                (sample_variants["call_state"].astype(str) == "mixed").sum()
            ),
            "variant_ambiguous": int(
                (sample_variants["call_state"].astype(str) == "ambiguous").sum()
            ),
            "outlier_count": int(len(sample_outliers)),
        }

    report = {
        "run_id": run_id,
        "config_hash": config_hash,
        "reference_id": reference_id,
        "samples_n": int(len(mapping_qc)),
        "per_sample_summary": per_sample_summary,
        "totals": {
            "variant_count_fixed": int(
                (variants["call_state"].astype(str) == "fixed_alt").sum()
            )
            if not variants.empty
            else 0,
            "variant_count_mixed": int(
                (variants["call_state"].astype(str) == "mixed").sum()
            )
            if not variants.empty
            else 0,
            "variant_count_ambiguous": int(
                (variants["call_state"].astype(str) == "ambiguous").sum()
            )
            if not variants.empty
            else 0,
        },
        "warnings": sorted(
            set(
                outliers[outliers["severity"].astype(str).isin({"warn", "critical"})][
                    "outlier_type"
                ].astype(str)
            )
        )
        if not outliers.empty
        else [],
        "evidence_summary": {
            "pileup_positions_n": int(pileup_summary["positions_n"].astype(int).sum())
            if pileup_summary is not None and not pileup_summary.empty
            else 0,
            "pileup_mean_dp": float(pileup_summary["mean_dp"].astype(float).mean())
            if pileup_summary is not None and not pileup_summary.empty
            else 0.0,
            "pileup_ins_events_n": int(pileup_summary["ins_events_n"].astype(int).sum())
            if pileup_summary is not None and not pileup_summary.empty
            else 0,
            "pileup_del_events_n": int(pileup_summary["del_events_n"].astype(int).sum())
            if pileup_summary is not None and not pileup_summary.empty
            else 0,
        },
    }
    validate_genotyping_report(report)

    write_tsv(variants, out_variants_tsv)
    write_tsv(outliers, out_outliers_tsv)
    write_json(report, out_report_json)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")
    filter_and_summarize_variants(
        manifest_json=Path(snakemake.input.manifest),
        raw_variants_tsv=Path(snakemake.input.raw_variants_tsv),
        mapping_qc_tsv=Path(snakemake.input.mapping_qc_tsv),
        coverage_summary_tsv=Path(snakemake.input.coverage_summary_tsv),
        pileup_by_pos_tsv_gz=Path(snakemake.input.pileup_by_pos_tsv_gz)
        if getattr(snakemake.input, "pileup_by_pos_tsv_gz", None)
        else None,
        pileup_summary_tsv=Path(snakemake.input.pileup_summary_tsv)
        if getattr(snakemake.input, "pileup_summary_tsv", None)
        else None,
        repeat_regions_bed=Path(snakemake.input.repeat_regions_bed),
        callable_regions_bed=Path(snakemake.input.callable_regions_bed),
        out_variants_tsv=Path(snakemake.output.variants_tsv),
        out_outliers_tsv=Path(snakemake.output.outliers_tsv),
        out_report_json=Path(snakemake.output.report_json),
        min_variant_qual=float(snakemake.params.min_variant_qual),
        min_variant_depth=int(snakemake.params.min_variant_depth),
        fixed_af_min=float(snakemake.params.fixed_af_min),
        mixed_af_min=float(snakemake.params.mixed_af_min),
        mixed_af_max=float(snakemake.params.mixed_af_max),
        low_mapping_rate_threshold=float(snakemake.params.low_mapping_rate_threshold),
        high_unmapped_rate_threshold=float(
            snakemake.params.high_unmapped_rate_threshold
        ),
        large_gap_threshold=float(snakemake.params.large_gap_threshold),
        mixed_variant_fraction_warn=float(snakemake.params.mixed_variant_fraction_warn),
    )
