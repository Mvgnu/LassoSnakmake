from __future__ import annotations

from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.contracts.tsv import validate_genotyping_variant_effects_tsv, validate_genotyping_variants_tsv
from workflow.scripts.genotyping.common import write_tsv


def _complement_base(base: str) -> str:
    return str(Seq(base).complement())


def _translate_codon(codon: str) -> str:
    if len(codon) != 3:
        return ""
    return str(Seq(codon).translate(table=11, to_stop=False))


def _load_cds_features(reference_gbk: Path) -> dict[str, list[dict[str, object]]]:
    features_by_contig: dict[str, list[dict[str, object]]] = {}
    for record in SeqIO.parse(str(reference_gbk), "genbank"):
        contig_id = str(record.id)
        seq = str(record.seq).upper()
        for feature in record.features:
            if feature.type != "CDS" or feature.location is None:
                continue
            start = int(feature.location.start)
            end = int(feature.location.end)
            strand = "+" if int(feature.location.strand or 1) == 1 else "-"
            gene_id = (
                feature.qualifiers.get("locus_tag", [None])[0]
                or feature.qualifiers.get("gene", [None])[0]
                or feature.qualifiers.get("protein_id", [None])[0]
            )
            positions = list(range(start, end)) if strand == "+" else list(range(end - 1, start - 1, -1))
            cds_seq = str(feature.extract(record.seq)).upper()
            features_by_contig.setdefault(contig_id, []).append(
                {
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "gene_id": gene_id,
                    "positions": positions,
                    "cds_seq": cds_seq,
                    "genome_seq": seq,
                }
            )
    for contig_id in list(features_by_contig.keys()):
        features_by_contig[contig_id] = sorted(
            features_by_contig[contig_id],
            key=lambda item: (int(item["start"]), int(item["end"])),
        )
    return features_by_contig


def build_variant_effects(
    variants_tsv: Path,
    reference_gbk: Path | None,
    out_effects_tsv: Path,
    effect_scope: str,
) -> None:
    variants = pd.read_csv(variants_tsv, sep="\t")
    if not variants.empty:
        validate_genotyping_variants_tsv(variants)
    cds_by_contig = _load_cds_features(reference_gbk) if reference_gbk and reference_gbk.exists() else {}

    rows: list[dict[str, object]] = []
    for row in variants.itertuples(index=False):
        variant_id = str(row.variant_id)
        sample_id = str(row.sample_id)
        contig_id = str(row.contig_id)
        pos0 = int(row.pos0)
        ref = str(row.ref).upper()
        alt = str(row.alt).upper()
        call_state = str(row.call_state)
        af = None if pd.isna(row.af) else float(row.af)
        var_type = str(row.var_type)

        effect_kind = "noncoding_or_no_orf_context"
        frame = None
        strand = None
        aa_pos = None
        aa_ref = None
        aa_alt = None
        gene_id = None
        notes: list[str] = []

        hits = [f for f in cds_by_contig.get(contig_id, []) if int(f["start"]) <= pos0 < int(f["end"])]
        if not hits:
            if call_state != "fixed_alt":
                effect_kind = "uncertain"
                notes.append("mixed_or_ambiguous_variant")
        else:
            hit = hits[0]
            strand = str(hit["strand"])
            gene_id = hit["gene_id"]
            positions = hit["positions"]
            cds_seq = str(hit["cds_seq"])
            if pos0 not in positions:
                effect_kind = "noncoding_or_no_orf_context"
            else:
                idx = int(positions.index(pos0))
                frame = int(idx % 3)
                codon_index = int(idx // 3)
                codon_start = codon_index * 3
                ref_codon = cds_seq[codon_start : codon_start + 3]
                aa_pos = int(codon_index + 1)

                if call_state != "fixed_alt":
                    effect_kind = "uncertain"
                    notes.append("mixed_or_ambiguous_variant")
                elif var_type == "snp" and len(ref) == 1 and len(alt) == 1 and len(ref_codon) == 3:
                    alt_base = alt if strand == "+" else _complement_base(alt)
                    alt_codon = (
                        ref_codon[:frame] + alt_base + ref_codon[frame + 1 :]
                    )
                    aa_ref = _translate_codon(ref_codon)
                    aa_alt = _translate_codon(alt_codon)
                    if aa_ref == aa_alt:
                        effect_kind = "synonymous"
                    elif aa_alt == "*":
                        effect_kind = "stop_gained"
                    elif aa_ref == "*" and aa_alt != "*":
                        effect_kind = "stop_lost"
                    elif codon_index == 0 and aa_ref == "M" and aa_alt != "M":
                        effect_kind = "start_lost"
                    else:
                        effect_kind = "missense"
                elif var_type in {"ins", "del", "complex"}:
                    if (abs(len(alt) - len(ref)) % 3) != 0:
                        effect_kind = "frameshift"
                    else:
                        effect_kind = "inframe_indel"
                else:
                    effect_kind = "uncertain"
                    notes.append("unsupported_variant_form_for_precise_effect")

        rows.append(
            {
                "variant_id": variant_id,
                "sample_id": sample_id,
                "contig_id": contig_id,
                "pos0": pos0,
                "ref": ref,
                "alt": alt,
                "af": af,
                "call_state": call_state,
                "effect_scope": str(effect_scope),
                "effect_kind": effect_kind,
                "frame": frame,
                "strand": strand,
                "aa_pos": aa_pos,
                "aa_ref": aa_ref,
                "aa_alt": aa_alt,
                "orf_id": None,
                "gene_id": gene_id,
                "notes": ";".join(notes),
            }
        )

    effects = pd.DataFrame(rows)
    if effects.empty:
        effects = pd.DataFrame(
            columns=[
                "variant_id",
                "sample_id",
                "contig_id",
                "pos0",
                "ref",
                "alt",
                "af",
                "call_state",
                "effect_scope",
                "effect_kind",
                "frame",
                "strand",
                "aa_pos",
                "aa_ref",
                "aa_alt",
                "orf_id",
                "gene_id",
                "notes",
            ]
        )
    else:
        effects = effects.sort_values(["sample_id", "contig_id", "pos0", "variant_id"], kind="mergesort")
    validate_genotyping_variant_effects_tsv(effects)
    write_tsv(effects, out_effects_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    raw_gbk = str(snakemake.input.reference_gbk or "").strip()
    reference_gbk = Path(raw_gbk) if raw_gbk else None
    build_variant_effects(
        variants_tsv=Path(snakemake.input.variants_tsv),
        reference_gbk=reference_gbk,
        out_effects_tsv=Path(snakemake.output.effects_tsv),
        effect_scope=str(snakemake.params.scope),
    )
