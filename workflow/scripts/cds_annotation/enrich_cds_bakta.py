"""
License: MIT
Author: Magnus Ohle
"""

import json
import logging
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.cds_annotation.common import (
    STRUCTURAL_CANDIDATE_COLUMNS,
    build_contig_lookup,
    text_or_empty,
)
from workflow.scripts.genotyping.common import ensure_parent, require_binary, write_tsv


def _write_regions_gff3(candidates: pd.DataFrame, out_gff3: Path) -> None:
    ensure_parent(out_gff3)
    with out_gff3.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        for row in candidates.itertuples(index=False):
            attributes = [f"ID={str(row.source_cds_id)}"]
            gene_id = text_or_empty(getattr(row, "gene_id", ""))
            if gene_id:
                attributes.append(f"locus_tag={gene_id}")
            handle.write(
                "\t".join(
                    [
                        # Bakta expects region seqids to match the FASTA headers it sees.
                        # Our canonical contig_id is the stable FASTA header in this pipeline.
                        str(row.contig_id),
                        "cds_annotation",
                        "CDS",
                        str(int(row.start0) + 1),
                        str(int(row.end0)),
                        ".",
                        str(row.strand),
                        str(int(row.frame)),
                        ";".join(attributes),
                    ]
                )
                + "\n"
            )


def _merge_fasta_inputs(paths: list[str], out_faa: Path) -> Path | None:
    valid = [
        Path(str(path)).expanduser().resolve() for path in paths if str(path).strip()
    ]
    if not valid:
        return None
    ensure_parent(out_faa)
    with out_faa.open("w", encoding="utf-8") as handle:
        for path in valid:
            handle.write(path.read_text(encoding="utf-8"))
            if not path.read_text(encoding="utf-8").endswith("\n"):
                handle.write("\n")
    return out_faa


def _merge_text_inputs(paths: list[str], out_path: Path) -> Path | None:
    valid = [
        Path(str(path)).expanduser().resolve() for path in paths if str(path).strip()
    ]
    if not valid:
        return None
    ensure_parent(out_path)
    with out_path.open("w", encoding="utf-8") as handle:
        for path in valid:
            handle.write(path.read_text(encoding="utf-8"))
            if not path.read_text(encoding="utf-8").endswith("\n"):
                handle.write("\n")
    return out_path


def _feature_partial_flags(feature: dict[str, object]) -> tuple[bool, bool]:
    truncated = str(feature.get("truncated", "") or "").lower()
    partial_5p = truncated in {"5", "5p", "5'", "both"}
    partial_3p = truncated in {"3", "3p", "3'", "both"}
    return partial_5p, partial_3p


def _bakta_supports_regions(bakta_bin: str) -> bool:
    try:
        result = subprocess.run(
            [str(bakta_bin), "--help"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        logging.warning(
            "Could not probe Bakta CLI capabilities, assuming no --regions support: %s",
            exc,
        )
        return False
    return "--regions" in str(result.stdout)


def _parse_bakta_json(
    json_path: Path,
    contigs_fna: Path,
    *,
    default_translation_table: int,
    structure_source: str,
    structure_rank: int,
    annotation_rank: int,
) -> pd.DataFrame:
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    _, aliases = build_contig_lookup(contigs_fna)
    rows: list[dict[str, object]] = []
    for idx, feature in enumerate(list(payload.get("features", [])), start=1):
        if str(feature.get("type", "")).lower() != "cds":
            continue
        contig_token = str(
            feature.get("sequence", "") or feature.get("contig", "")
        ).strip()
        contig_id = aliases.get(contig_token)
        if contig_id is None:
            logging.warning(
                "Skipping Bakta CDS feature for unknown contig %s", contig_token
            )
            continue
        raw_frame = int(feature.get("frame", 0) or 0)
        frame = raw_frame - 1 if raw_frame in {1, 2, 3} else raw_frame
        strand = str(feature.get("strand", "+") or "+")
        start = int(feature.get("start"))
        stop = int(feature.get("stop"))
        start0 = min(start, stop) - 1
        end0 = max(start, stop)
        partial_5p, partial_3p = _feature_partial_flags(feature)
        locus = text_or_empty(feature.get("locus", ""))
        gene = text_or_empty(feature.get("gene", ""))
        product = text_or_empty(feature.get("product", ""))
        protein_id = text_or_empty(feature.get("id", "")) or locus or f"bakta_cds_{idx}"
        genome_id = contig_id.split("::", 1)[0] if "::" in contig_id else contig_id
        rows.append(
            {
                "source_id": "bakta",
                "source_kind": "annotation_enrichment",
                "structure_source": structure_source,
                "structure_rank": int(structure_rank),
                "annotation_source": "bakta",
                "annotation_rank": int(annotation_rank),
                "genome_id": genome_id,
                "contig_id": contig_id,
                "record_id": contig_token or contig_id,
                "source_cds_id": protein_id,
                "start0": start0,
                "end0": end0,
                "strand": strand,
                "frame": int(frame),
                "translation_table": int(
                    feature.get("translation_table", default_translation_table)
                    or default_translation_table
                ),
                "is_partial_5p": partial_5p,
                "is_partial_3p": partial_3p,
                "gene_id": locus or protein_id,
                "gene_symbol": gene,
                "product": product,
                "family_id": text_or_empty(feature.get("psc", ""))
                or text_or_empty(feature.get("pscc", "")),
                "notes": "imported_from=bakta",
            }
        )
    frame = pd.DataFrame(rows, columns=STRUCTURAL_CANDIDATE_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(
            ["contig_id", "strand", "start0", "end0", "source_cds_id"],
            kind="mergesort",
        ).reset_index(drop=True)
    return frame


def enrich_cds_bakta(
    contigs_fna: Path,
    seed_structural_candidates_tsv: Path,
    out_tsv: Path,
    *,
    enabled: bool,
    bakta_db: str | None,
    use_regions_from_structural_catalog: bool,
    default_translation_table: int,
    structure_source: str,
    structure_rank: int,
    annotation_rank: int,
    protein_library_paths: list[str],
    hmm_library_paths: list[str],
    meta_mode: bool,
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if not enabled:
        write_tsv(pd.DataFrame(columns=STRUCTURAL_CANDIDATE_COLUMNS), out_tsv)
        return

    bakta = require_binary("bakta")
    db = str(bakta_db or "").strip()
    if not db:
        raise ValueError("bakta enrichment requires a configured database path")

    seed_candidates = pd.read_csv(seed_structural_candidates_tsv, sep="\t")
    prefix = "cds_annotation"

    with tempfile.TemporaryDirectory(prefix="cds_bakta_") as tmp_dir_str:
        work_dir = Path(tmp_dir_str)
        cmd = [
            str(bakta),
            "--db",
            db,
            "--output",
            str(work_dir),
            "--prefix",
            prefix,
            "--force",
            "--threads",
            "1",
            "--keep-contig-headers",
            "--skip-trna",
            "--skip-tmrna",
            "--skip-rrna",
            "--skip-ncrna",
            "--skip-ncrna-region",
            "--skip-crispr",
            "--skip-gap",
            "--skip-ori",
            "--skip-plot",
        ]
        if meta_mode:
            cmd.append("--meta")
        if int(default_translation_table) in {4, 11, 25}:
            cmd.extend(["--translation-table", str(int(default_translation_table))])

        supports_regions = _bakta_supports_regions(str(bakta))
        if (
            use_regions_from_structural_catalog
            and not seed_candidates.empty
            and supports_regions
        ):
            regions_gff3 = work_dir / "regions.gff3"
            _write_regions_gff3(seed_candidates, regions_gff3)
            cmd.extend(["--regions", str(regions_gff3)])
        elif (
            use_regions_from_structural_catalog
            and not seed_candidates.empty
            and not supports_regions
        ):
            logging.warning(
                "Configured Bakta regions seeding, but installed Bakta does not support --regions; continuing without seeded regions"
            )

        proteins_path = _merge_fasta_inputs(
            protein_library_paths, work_dir / "trusted_proteins.faa"
        )
        if proteins_path is not None:
            cmd.extend(["--proteins", str(proteins_path)])
        hmms_path = _merge_text_inputs(
            hmm_library_paths, work_dir / "trusted_families.hmm"
        )
        if hmms_path is not None:
            cmd.extend(["--hmms", str(hmms_path)])

        cmd.append(str(contigs_fna))
        logging.info("Running Bakta enrichment: %s", " ".join(cmd))
        subprocess.run(cmd, check=True)

        bakta_json = work_dir / f"{prefix}.json"
        if not bakta_json.exists():
            raise FileNotFoundError(
                f"Bakta did not produce expected JSON output: {bakta_json}"
            )

        frame = _parse_bakta_json(
            json_path=bakta_json,
            contigs_fna=contigs_fna,
            default_translation_table=int(default_translation_table),
            structure_source=structure_source,
            structure_rank=int(structure_rank),
            annotation_rank=int(annotation_rank),
        )
    logging.info("Parsed %d CDS candidates from Bakta JSON output", len(frame))
    write_tsv(frame, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    enrich_cds_bakta(
        contigs_fna=Path(snakemake.input.contigs_fna),
        seed_structural_candidates_tsv=Path(
            snakemake.input.seed_structural_candidates_tsv
        ),
        out_tsv=Path(snakemake.output.structural_candidates_tsv),
        enabled=bool(snakemake.params.enabled),
        bakta_db=getattr(snakemake.params, "bakta_db", None),
        use_regions_from_structural_catalog=bool(
            snakemake.params.use_regions_from_structural_catalog
        ),
        default_translation_table=int(snakemake.params.default_translation_table),
        structure_source=str(snakemake.params.structure_source),
        structure_rank=int(snakemake.params.structure_rank),
        annotation_rank=int(snakemake.params.annotation_rank),
        protein_library_paths=list(
            getattr(snakemake.params, "protein_library_paths", [])
        ),
        hmm_library_paths=list(getattr(snakemake.params, "hmm_library_paths", [])),
        meta_mode=bool(snakemake.params.meta_mode),
    )
