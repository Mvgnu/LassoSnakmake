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
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from workflow.scripts.genotyping.common import ensure_parent, require_binary, write_tsv
from workflow.scripts.utils.sequence_io import write_fasta_entries

OUTPUT_COLUMNS = [
    "cds_id",
    "library_id",
    "engine",
    "target_id",
    "target_description",
    "identity",
    "query_cov",
    "subject_cov",
    "transfer_gene_symbol",
    "transfer_product",
    "transfer_family_id",
    "notes",
]


def _read_protein_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    for record in SeqIO.parse(str(path), "fasta"):
        protein_id = str(record.id).strip()
        description = str(record.description or "").strip()
        if not protein_id:
            continue
        records.append((protein_id, description))
    return records


def _parse_description_fields(description: str) -> dict[str, str]:
    values: dict[str, str] = {}
    for token in str(description).split():
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        key_norm = str(key).strip().lower()
        value_norm = str(value).strip()
        if key_norm and value_norm:
            values[key_norm] = value_norm
    return values


def _iter_enabled_libraries(raw_libraries: object) -> list[dict[str, object]]:
    enabled: list[dict[str, object]] = []
    for raw in list(raw_libraries or []):
        if not isinstance(raw, dict):
            continue
        use_for = {str(value).strip() for value in list(raw.get("use_for", []))}
        if not ({"rescue", "naming"} & use_for):
            continue
        path = raw.get("path")
        if path is None or str(path).strip() == "":
            continue
        enabled.append(dict(raw))
    return enabled


def _normalize_engine(value: object) -> str:
    token = str(value or "diamond").strip().lower()
    if token in {"mmseqs2", "mmseqs"}:
        return "mmseqs2"
    return "diamond"


def _write_query_fasta(query_df: pd.DataFrame, out_faa: Path) -> None:
    entries = [
        (str(row.cds_id), str(row.aa_sequence), "")
        for row in query_df.itertuples(index=False)
        if str(row.aa_sequence or "").strip()
    ]
    ensure_parent(out_faa)
    write_fasta_entries(entries, out_faa)


def _run_diamond_search(
    query_faa: Path,
    library_path: Path,
    out_tsv: Path,
    *,
    min_identity: float,
    min_query_cov: float,
) -> pd.DataFrame:
    diamond = require_binary("diamond")
    db_prefix = out_tsv.parent / f"{library_path.stem}.dmnd"
    subprocess.run(
        [
            str(diamond),
            "makedb",
            "--in",
            str(library_path),
            "--db",
            str(db_prefix),
        ],
        check=True,
    )
    subprocess.run(
        [
            str(diamond),
            "blastp",
            "--query",
            str(query_faa),
            "--db",
            str(db_prefix),
            "--out",
            str(out_tsv),
            "--max-target-seqs",
            "1",
            "--id",
            str(int(round(float(min_identity) * 100.0))),
            "--query-cover",
            str(int(round(float(min_query_cov) * 100.0))),
            "--outfmt",
            "6",
            "qseqid",
            "sseqid",
            "pident",
            "qcovhsp",
            "scovhsp",
            "bitscore",
            "evalue",
        ],
        check=True,
    )
    if not out_tsv.exists() or out_tsv.stat().st_size == 0:
        return pd.DataFrame(
            columns=[
                "cds_id",
                "target_id",
                "identity",
                "query_cov",
                "subject_cov",
                "bitscore",
                "evalue",
            ]
        )
    frame = pd.read_csv(
        out_tsv,
        sep="\t",
        names=[
            "cds_id",
            "target_id",
            "identity",
            "query_cov",
            "subject_cov",
            "bitscore",
            "evalue",
        ],
    )
    if frame.empty:
        return frame
    frame["identity"] = frame["identity"].astype(float) / 100.0
    frame["query_cov"] = frame["query_cov"].astype(float) / 100.0
    frame["subject_cov"] = frame["subject_cov"].astype(float) / 100.0
    return frame


def _run_mmseqs_search(
    query_faa: Path,
    library_path: Path,
    out_tsv: Path,
    *,
    min_identity: float,
    min_query_cov: float,
) -> pd.DataFrame:
    mmseqs = require_binary("mmseqs")
    tmp_dir = out_tsv.parent / f"{library_path.stem}.mmseqs_tmp"
    ensure_parent(tmp_dir / "placeholder")
    subprocess.run(
        [
            str(mmseqs),
            "easy-search",
            str(query_faa),
            str(library_path),
            str(out_tsv),
            str(tmp_dir),
            "--min-seq-id",
            str(float(min_identity)),
            "-c",
            str(float(min_query_cov)),
            "--cov-mode",
            "1",
            "--format-output",
            "query,target,pident,qcov,tcov,bits,evalue",
        ],
        check=True,
    )
    if not out_tsv.exists() or out_tsv.stat().st_size == 0:
        return pd.DataFrame(
            columns=[
                "cds_id",
                "target_id",
                "identity",
                "query_cov",
                "subject_cov",
                "bitscore",
                "evalue",
            ]
        )
    frame = pd.read_csv(
        out_tsv,
        sep="\t",
        names=[
            "cds_id",
            "target_id",
            "identity",
            "query_cov",
            "subject_cov",
            "bitscore",
            "evalue",
        ],
    )
    if frame.empty:
        return frame
    frame["identity"] = frame["identity"].astype(float) / 100.0
    frame["query_cov"] = frame["query_cov"].astype(float) / 100.0
    frame["subject_cov"] = frame["subject_cov"].astype(float) / 100.0
    return frame


def _tool_search(
    engine: str,
    query_df: pd.DataFrame,
    library_path: Path,
    work_dir: Path,
    *,
    min_identity: float,
    min_query_cov: float,
) -> pd.DataFrame | None:
    query_faa = work_dir / f"{library_path.stem}.query.faa"
    _write_query_fasta(query_df, query_faa)
    out_tsv = work_dir / f"{library_path.stem}.{engine}.tsv"
    if engine == "mmseqs2":
        return _run_mmseqs_search(
            query_faa=query_faa,
            library_path=library_path,
            out_tsv=out_tsv,
            min_identity=min_identity,
            min_query_cov=min_query_cov,
        )
    return _run_diamond_search(
        query_faa=query_faa,
        library_path=library_path,
        out_tsv=out_tsv,
        min_identity=min_identity,
        min_query_cov=min_query_cov,
    )


def rescue_cds_with_diamond(
    proteome_tsv: Path,
    out_tsv: Path,
    *,
    libraries: list[dict[str, object]],
) -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    proteome = pd.read_csv(proteome_tsv, sep="\t")
    active_libraries = _iter_enabled_libraries(libraries)
    if proteome.empty or not active_libraries:
        write_tsv(pd.DataFrame(columns=OUTPUT_COLUMNS), out_tsv)
        return

    query_df = proteome[
        proteome["product"].fillna("").astype(str).str.strip().eq("")
        | proteome["gene_symbol"].fillna("").astype(str).str.strip().eq("")
        | proteome["gene_id"].fillna("").astype(str).str.strip().eq("")
    ].copy()
    if query_df.empty:
        logging.info("No low-annotation CDS rows require homology rescue")
        write_tsv(pd.DataFrame(columns=OUTPUT_COLUMNS), out_tsv)
        return

    rows: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(prefix="cds_homology_search_") as tmp_dir_str:
        work_dir = Path(tmp_dir_str)
        for library in active_libraries:
            library_id = str(library.get("id", "protein_library"))
            library_path = Path(str(library["path"])).expanduser().resolve()
            engine = _normalize_engine(library.get("engine", "diamond"))
            min_identity = float(library.get("min_identity", 0.9))
            min_query_cov = float(library.get("min_query_cov", 0.8))
            logging.info(
                "Searching %d CDS proteins against library %s (%s) with %s",
                len(query_df),
                library_id,
                library_path,
                engine,
            )
            target_map = {
                protein_id: description
                for protein_id, description in _read_protein_fasta(library_path)
            }
            tool_hits = _tool_search(
                engine=engine,
                query_df=query_df,
                library_path=library_path,
                work_dir=work_dir,
                min_identity=min_identity,
                min_query_cov=min_query_cov,
            )

            for hit in tool_hits.itertuples(index=False):
                target_description = target_map.get(str(hit.target_id), "")
                desc = _parse_description_fields(target_description)
                rows.append(
                    {
                        "cds_id": str(hit.cds_id),
                        "library_id": library_id,
                        "engine": engine,
                        "target_id": str(hit.target_id),
                        "target_description": target_description,
                        "identity": round(float(hit.identity), 6),
                        "query_cov": round(float(hit.query_cov), 6),
                        "subject_cov": round(float(hit.subject_cov), 6),
                        "transfer_gene_symbol": desc.get(
                            "gene", desc.get("gene_symbol", "")
                        ),
                        "transfer_product": desc.get("product", ""),
                        "transfer_family_id": desc.get(
                            "family_id", desc.get("family", "")
                        ),
                        "notes": f"search_method={engine}",
                    }
                )

    out_df = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    if not out_df.empty:
        out_df = out_df.sort_values(
            ["cds_id", "library_id", "identity", "query_cov", "target_id"],
            ascending=[True, True, False, False, True],
            kind="mergesort",
        ).reset_index(drop=True)
    write_tsv(out_df, out_tsv)


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    rescue_cds_with_diamond(
        proteome_tsv=Path(snakemake.input.proteome_tsv),
        out_tsv=Path(snakemake.output.homology_hits_tsv),
        libraries=[
            dict(value) for value in json.loads(str(snakemake.params.libraries_json))
        ],
    )
