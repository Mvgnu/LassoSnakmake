import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import types

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pandas as pd
import pytest

from workflow.scripts.cds_annotation.build_cds_catalog import build_cds_catalog
from workflow.scripts.cds_annotation.call_cds_pyrodigal import call_cds_pyrodigal
from workflow.scripts.cds_annotation.cluster_proteins_mmseqs import cluster_proteins_mmseqs
from workflow.scripts.cds_annotation.emit_reference_proteome import emit_reference_proteome
from workflow.scripts.cds_annotation.enrich_cds_bakta import enrich_cds_bakta
from workflow.scripts.cds_annotation.finalize_cds_catalog import finalize_cds_catalog
from workflow.scripts.cds_annotation.import_structural_genbank import import_structural_genbank
from workflow.scripts.cds_annotation.import_structural_gff3 import import_structural_gff3
from workflow.scripts.cds_annotation.import_pgap_annotation import import_pgap_annotation
from workflow.scripts.cds_annotation.import_structural_tsv import import_structural_tsv
from workflow.scripts.cds_annotation.normalize_cds_sources import normalize_cds_sources
from workflow.scripts.cds_annotation.rescue_cds_with_diamond import rescue_cds_with_diamond
from workflow.scripts.cds_annotation.scan_domains_hmmer import scan_domains_hmmer

REPO_ROOT = Path(__file__).resolve().parents[1]


def _write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def _write_manifest(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            {
                "run_id": "run_1",
                "timestamp_utc": "2026-03-01T00:00:00+00:00",
                "config_sha256": "a" * 64,
            }
        ),
        encoding="utf-8",
    )


def _write_fasta(path: Path, name: str, sequence: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{name}\n{sequence}\n", encoding="utf-8")


def _require_tool_or_skip(name: str) -> str:
    resolved = shutil.which(name)
    if resolved is None:
        pytest.skip(f"{name} not available in PATH")
    return resolved


def _require_bakta_integration_or_skip() -> tuple[str, Path]:
    configured = os.environ.get("BAKTA_TEST_BIN", "").strip()
    candidates = [
        configured,
        str(REPO_ROOT / ".venv-bakta" / "bin" / "bakta"),
        shutil.which("bakta") or "",
    ]
    bakta_bin = next((candidate for candidate in candidates if candidate and Path(candidate).exists()), "")
    if not bakta_bin:
        pytest.skip("No Bakta binary available for integration test")

    help_result = subprocess.run(
        [bakta_bin, "--help"],
        check=True,
        capture_output=True,
        text=True,
    )
    if "--regions" not in help_result.stdout:
        pytest.skip(f"Bakta binary does not support --regions: {bakta_bin}")

    db_token = os.environ.get("BAKTA_TEST_DB", "").strip()
    db_path = Path(db_token) if db_token else REPO_ROOT / "tests" / "tmp" / "bakta_db_v6" / "db-light"
    if not db_path.exists():
        pytest.skip(f"Bakta test DB not available: {db_path}")

    version_json = db_path / "version.json"
    if not version_json.exists():
        pytest.skip(f"Bakta test DB version file missing: {version_json}")
    payload = json.loads(version_json.read_text(encoding="utf-8"))
    if int(payload.get("major", 0) or 0) < 6:
        pytest.skip(f"Bakta test DB schema too old for current integration test: {db_path}")

    return bakta_bin, db_path.resolve()


def test_build_cds_catalog_clusters_startsite_variants_by_three_prime_anchor(tmp_path: Path) -> None:
    manifest_json = tmp_path / "manifest.json"
    structural_candidates_tsv = tmp_path / "structural_candidates.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_manifest(manifest_json)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAAATGAAAACCCTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "rank2",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "genome_ingest",
                    "structure_rank": 2,
                    "annotation_source": "genome_ingest",
                    "annotation_rank": 2,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_long",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_long",
                    "gene_symbol": "gl",
                    "product": "long",
                    "family_id": "",
                    "notes": "long",
                },
                {
                    "source_id": "rank1",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_short",
                    "start0": 3,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_short",
                    "gene_symbol": "gs",
                    "product": "short",
                    "family_id": "",
                    "notes": "short",
                },
            ]
        ),
        structural_candidates_tsv,
    )

    build_cds_catalog(
        manifest_json=manifest_json,
        structural_candidates_tsv=structural_candidates_tsv,
        contigs_fna=contigs_fna,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
    )

    catalog = pd.read_csv(out_catalog_tsv, sep="\t")
    assert len(catalog) == 1
    assert int(catalog.iloc[0]["start0"]) == 3
    assert int(catalog.iloc[0]["end0"]) == 21
    assert str(catalog.iloc[0]["structure_source"]) == "imported_curated"
    assert str(catalog.iloc[0]["gene_id"]) == "gene_short"

    qc = pd.read_csv(out_qc_tsv, sep="\t")
    assert set(qc["decision"].astype(str)) == {"selected", "suppressed_startsite_variant"}

    report = json.loads(out_report_json.read_text(encoding="utf-8"))
    assert int(report["clusters_with_startsite_drift_n"]) == 1


def test_build_cds_catalog_breaks_equal_rank_ties_by_source_id_deterministically(tmp_path: Path) -> None:
    manifest_json = tmp_path / "manifest.json"
    structural_candidates_tsv = tmp_path / "structural_candidates.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_manifest(manifest_json)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAAATGAAAACCCTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "b_source",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_b",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_b",
                    "gene_symbol": "gb",
                    "product": "from_b",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "source_id": "a_source",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_a",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_a",
                    "gene_symbol": "ga",
                    "product": "from_a",
                    "family_id": "",
                    "notes": "",
                },
            ]
        ),
        structural_candidates_tsv,
    )

    build_cds_catalog(
        manifest_json=manifest_json,
        structural_candidates_tsv=structural_candidates_tsv,
        contigs_fna=contigs_fna,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
    )

    catalog = pd.read_csv(out_catalog_tsv, sep="\t")
    assert len(catalog) == 1
    assert str(catalog.iloc[0]["gene_id"]) == "gene_a"
    assert str(catalog.iloc[0]["gene_symbol"]) == "ga"
    assert str(catalog.iloc[0]["product"]) == "from_a"

    report = json.loads(out_report_json.read_text(encoding="utf-8"))
    assert int(report["structure_rank_ties_n"]) == 1
    assert int(report["annotation_rank_ties_n"]) == 1


def test_build_cds_catalog_prefers_descriptive_annotation_over_hypothetical_string(tmp_path: Path) -> None:
    manifest_json = tmp_path / "manifest.json"
    structural_candidates_tsv = tmp_path / "structural_candidates.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_manifest(manifest_json)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "a_source",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_hypothetical",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_a",
                    "gene_symbol": "ga",
                    "product": "hypothetical protein",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "source_id": "z_source",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_descriptive",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_z",
                    "gene_symbol": "lasA",
                    "product": "lassopeptide precursor",
                    "family_id": "lassopeptide",
                    "notes": "",
                },
            ]
        ),
        structural_candidates_tsv,
    )

    build_cds_catalog(
        manifest_json=manifest_json,
        structural_candidates_tsv=structural_candidates_tsv,
        contigs_fna=contigs_fna,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
    )

    catalog = pd.read_csv(out_catalog_tsv, sep="\t")
    assert len(catalog) == 1
    assert str(catalog.iloc[0]["product"]) == "lassopeptide precursor"
    assert str(catalog.iloc[0]["family_id"]) == "lassopeptide"
    assert "annotation_tiebreak=" in str(catalog.iloc[0]["notes"])


def test_build_cds_catalog_prefers_shorter_start_when_support_is_otherwise_tied(tmp_path: Path) -> None:
    manifest_json = tmp_path / "manifest.json"
    structural_candidates_tsv = tmp_path / "structural_candidates.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_manifest(manifest_json)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAAATGAAAACCCTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "a_long",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_long",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_long",
                    "gene_symbol": "gl",
                    "product": "long",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "source_id": "b_short",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds_short",
                    "start0": 3,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene_short",
                    "gene_symbol": "gs",
                    "product": "short",
                    "family_id": "",
                    "notes": "",
                },
            ]
        ),
        structural_candidates_tsv,
    )

    build_cds_catalog(
        manifest_json=manifest_json,
        structural_candidates_tsv=structural_candidates_tsv,
        contigs_fna=contigs_fna,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
    )

    catalog = pd.read_csv(out_catalog_tsv, sep="\t")
    assert len(catalog) == 1
    assert int(catalog.iloc[0]["start0"]) == 3
    assert "structure_tiebreak=" in str(catalog.iloc[0]["notes"])


def test_build_cds_catalog_caches_sequence_metrics_for_duplicate_coordinates(tmp_path: Path, monkeypatch) -> None:
    manifest_json = tmp_path / "manifest.json"
    structural_candidates_tsv = tmp_path / "structural_candidates.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_manifest(manifest_json)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "src1",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds1",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene1",
                    "gene_symbol": "g1",
                    "product": "x",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "source_id": "src2",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "genome_ingest",
                    "structure_rank": 2,
                    "annotation_source": "genome_ingest",
                    "annotation_rank": 2,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "cds2",
                    "start0": 0,
                    "end0": 21,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "gene2",
                    "gene_symbol": "g2",
                    "product": "y",
                    "family_id": "",
                    "notes": "",
                },
            ]
        ),
        structural_candidates_tsv,
    )

    original = build_cds_catalog.__globals__["compute_sequence_metrics"]
    calls = {"n": 0}

    def _counting_compute_sequence_metrics(**kwargs):
        calls["n"] += 1
        return original(**kwargs)

    monkeypatch.setitem(
        build_cds_catalog.__globals__,
        "compute_sequence_metrics",
        _counting_compute_sequence_metrics,
    )

    build_cds_catalog(
        manifest_json=manifest_json,
        structural_candidates_tsv=structural_candidates_tsv,
        contigs_fna=contigs_fna,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
    )

    assert calls["n"] == 1


def test_emit_reference_proteome_tolerates_unsorted_catalog_input(tmp_path: Path) -> None:
    cds_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_faa = tmp_path / "proteome.faa"
    out_tsv = tmp_path / "proteome.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c2",
                    "cds_id": "cds_b",
                    "start0": 20,
                    "end0": 29,
                    "strand": "+",
                    "frame": 2,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 9,
                    "cds_sha256": "a" * 64,
                    "aa_len": 3,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKT",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "parent_cds_id": "",
                    "gene_id": "gB",
                    "gene_symbol": "b",
                    "product": "beta",
                    "family_id": "",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds_a",
                    "start0": 10,
                    "end0": 19,
                    "strand": "+",
                    "frame": 1,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 9,
                    "cds_sha256": "c" * 64,
                    "aa_len": 3,
                    "aa_sha256": "d" * 64,
                    "aa_sequence": "MKA",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "parent_cds_id": "",
                    "gene_id": "gA",
                    "gene_symbol": "a",
                    "product": "alpha",
                    "family_id": "",
                    "notes": "",
                },
            ]
        ),
        cds_catalog_tsv,
    )

    emit_reference_proteome(
        cds_catalog_tsv=cds_catalog_tsv,
        out_faa=out_faa,
        out_tsv=out_tsv,
    )

    proteome = pd.read_csv(out_tsv, sep="\t")
    assert proteome["cds_id"].tolist() == ["cds_a", "cds_b"]
    assert ">cds_a" in out_faa.read_text(encoding="utf-8")


def test_import_structural_tsv_logs_and_skips_problematic_rows(tmp_path: Path, caplog) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_tsv = tmp_path / "source.cds.tsv"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAAACCAAATTTGGGTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "src1",
                    "source_kind": "genome_ingest_cds",
                    "path": str(source_tsv),
                    "format": "tsv",
                    "scope": "reference",
                    "structure_source": "genome_ingest",
                    "structure_rank": 1,
                    "annotation_source": "genome_ingest",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "cds_id": "ok1",
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "strand": "+",
                    "frame": 0,
                    "nt_start_cds": 0,
                    "nt_end_cds": 9,
                    "start_codon_triplet": "ATG",
                    "stop_codon_triplet": "ACC",
                    "protein_id": "p1",
                    "locus_tag": "lt1",
                    "gene": "g1",
                    "source_path": "x.gbk",
                },
                {
                    "cds_id": "bad1",
                    "genome_id": "g1",
                    "contig_id": "g1::missing",
                    "record_id": "c1",
                    "strand": "+",
                    "frame": 0,
                    "nt_start_cds": 0,
                    "nt_end_cds": 9,
                    "start_codon_triplet": "ATG",
                    "stop_codon_triplet": "ACC",
                    "protein_id": "p2",
                    "locus_tag": "lt2",
                    "gene": "g2",
                    "source_path": "x.gbk",
                },
            ]
        ),
        source_tsv,
    )

    with caplog.at_level(logging.WARNING):
        import_structural_tsv(
            normalized_sources_tsv=normalized_sources_tsv,
            contigs_fna=contigs_fna,
            out_tsv=out_tsv,
            genetic_table=11,
        )

    imported = pd.read_csv(out_tsv, sep="\t")
    assert len(imported) == 1
    assert str(imported.iloc[0]["source_cds_id"]) == "ok1"
    assert any("Skipping TSV CDS row source=src1 cds_id=bad1" in msg for msg in caplog.messages)


def test_normalize_cds_sources_call_only_excludes_import_paths(tmp_path: Path) -> None:
    ingest_cds_tsv = tmp_path / "ingest.cds.tsv"
    out_tsv = tmp_path / "normalized.tsv"
    imported_gbk = tmp_path / "input.gbk"
    reference_gbk = tmp_path / "reference.gbk"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "cds_id": "cds1",
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "strand": "+",
                    "frame": 0,
                    "nt_start_cds": 0,
                    "nt_end_cds": 9,
                    "start_codon_triplet": "ATG",
                    "stop_codon_triplet": "TAA",
                    "protein_id": "p1",
                    "locus_tag": "lt1",
                    "gene": "g1",
                    "source_path": "x.gbk",
                }
            ]
        ),
        ingest_cds_tsv,
    )
    imported_gbk.write_text("LOCUS       test\n", encoding="utf-8")
    reference_gbk.write_text("LOCUS       ref\n", encoding="utf-8")

    normalize_cds_sources(
        ingest_cds_tsv=ingest_cds_tsv,
        out_tsv=out_tsv,
        mode="call_only",
        imported_gbk=imported_gbk,
        imported_gff3=None,
        imported_cds_tsv=None,
        reference_gbk=reference_gbk,
        structure_precedence=["imported_curated", "pyrodigal", "genome_ingest"],
        annotation_precedence=["imported_curated", "pyrodigal", "genome_ingest"],
    )

    normalized = pd.read_csv(out_tsv, sep="\t")
    assert normalized.empty


def test_import_structural_gff3_parses_cds_rows(tmp_path: Path) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_gff3 = tmp_path / "source.gff3"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "gff_src",
                    "source_kind": "imported_structural_annotation",
                    "path": str(source_gff3),
                    "format": "gff3",
                    "scope": "reference",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )
    source_gff3.write_text(
        "##gff-version 3\n"
        "c1\tRefSeq\tCDS\t1\t12\t.\t+\t0\tID=cds1;locus_tag=LT1;gene=abc;product=test protein;transl_table=11\n",
        encoding="utf-8",
    )

    import_structural_gff3(
        normalized_sources_tsv=normalized_sources_tsv,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        genetic_table=11,
    )

    imported = pd.read_csv(out_tsv, sep="\t")
    assert len(imported) == 1
    row = imported.iloc[0]
    assert str(row["contig_id"]) == "g1::c1"
    assert str(row["source_cds_id"]) == "LT1"
    assert str(row["gene_symbol"]) == "abc"
    assert str(row["product"]) == "test protein"
    assert int(row["translation_table"]) == 11


def test_import_structural_gff3_normalizes_phase_to_repo_frame_semantics(tmp_path: Path) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_gff3 = tmp_path / "source.gff3"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "AATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "gff_src",
                    "source_kind": "imported_structural_annotation",
                    "path": str(source_gff3),
                    "format": "gff3",
                    "scope": "reference",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )
    source_gff3.write_text(
        "##gff-version 3\n"
        "c1\tRefSeq\tCDS\t2\t13\t.\t+\t2\tID=cds1;locus_tag=LT1;gene=abc;product=test protein;transl_table=11\n",
        encoding="utf-8",
    )

    import_structural_gff3(
        normalized_sources_tsv=normalized_sources_tsv,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        genetic_table=11,
    )

    imported = pd.read_csv(out_tsv, sep="\t")
    assert len(imported) == 1
    row = imported.iloc[0]
    assert int(row["frame"]) == 1
    assert "gff_phase=2" in str(row["notes"])


def test_import_structural_gff3_propagates_unexpected_errors(tmp_path: Path, monkeypatch) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_gff3 = tmp_path / "source.gff3"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "gff_src",
                    "source_kind": "imported_structural_annotation",
                    "path": str(source_gff3),
                    "format": "gff3",
                    "scope": "reference",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )
    source_gff3.write_text(
        "##gff-version 3\n"
        "c1\tRefSeq\tCDS\t1\t12\t.\t+\t0\tID=cds1;locus_tag=LT1\n",
        encoding="utf-8",
    )

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.import_structural_gff3.canonical_frame",
        lambda start0, end0, strand: (_ for _ in ()).throw(RuntimeError("boom")),
    )

    with pytest.raises(RuntimeError, match="boom"):
        import_structural_gff3(
            normalized_sources_tsv=normalized_sources_tsv,
            contigs_fna=contigs_fna,
            out_tsv=out_tsv,
            genetic_table=11,
        )


def test_import_structural_genbank_normalizes_codon_start_to_repo_frame_semantics(tmp_path: Path) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_gbk = tmp_path / "source.gbk"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "gbk_src",
                    "source_kind": "imported_structural_annotation",
                    "path": str(source_gbk),
                    "format": "gbk",
                    "scope": "reference",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )

    record = SeqRecord(Seq("ATGAAATTTTAA"), id="c1", name="c1", description="test")
    record.annotations["molecule_type"] = "DNA"
    feature = SeqFeature(
        FeatureLocation(0, 12, strand=1),
        type="CDS",
        qualifiers={
            "protein_id": ["P1"],
            "locus_tag": ["LT1"],
            "gene": ["abc"],
            "product": ["test protein"],
            "codon_start": ["2"],
            "transl_table": ["11"],
        },
    )
    record.features = [feature]
    with source_gbk.open("w", encoding="utf-8") as handle:
        SeqIO.write(record, handle, "genbank")

    import_structural_genbank(
        normalized_sources_tsv=normalized_sources_tsv,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        genetic_table=11,
    )

    imported = pd.read_csv(out_tsv, sep="\t")
    assert len(imported) == 1
    row = imported.iloc[0]
    assert int(row["frame"]) == 0
    assert "genbank_codon_start=2" in str(row["notes"])


def test_import_structural_genbank_propagates_unexpected_errors(tmp_path: Path, monkeypatch) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    source_gbk = tmp_path / "source.gbk"
    out_tsv = tmp_path / "imported.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "gbk_src",
                    "source_kind": "imported_structural_annotation",
                    "path": str(source_gbk),
                    "format": "gbk",
                    "scope": "reference",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                }
            ]
        ),
        normalized_sources_tsv,
    )

    record = SeqRecord(Seq("ATGAAATTTTAA"), id="c1", name="c1", description="test")
    record.annotations["molecule_type"] = "DNA"
    feature = SeqFeature(
        FeatureLocation(0, 12, strand=1),
        type="CDS",
        qualifiers={"protein_id": ["P1"]},
    )
    record.features = [feature]
    with source_gbk.open("w", encoding="utf-8") as handle:
        SeqIO.write(record, handle, "genbank")

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.import_structural_genbank.canonical_frame",
        lambda start0, end0, strand: (_ for _ in ()).throw(RuntimeError("boom")),
    )

    with pytest.raises(RuntimeError, match="boom"):
        import_structural_genbank(
            normalized_sources_tsv=normalized_sources_tsv,
            contigs_fna=contigs_fna,
            out_tsv=out_tsv,
            genetic_table=11,
        )


def test_call_cds_pyrodigal_emits_structural_candidates_with_fake_module(
    tmp_path: Path,
    monkeypatch,
) -> None:
    normalized_sources_tsv = tmp_path / "normalized_sources.tsv"
    contigs_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "pyrodigal.tsv"

    _write_tsv(pd.DataFrame(columns=["source_id"]), normalized_sources_tsv)
    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")

    class FakeGene:
        def __init__(self) -> None:
            self.begin = 2
            self.end = 13
            self.strand = 1
            self.translation_table = 11
            self.partial_begin = False
            self.partial_end = False
            self.score = 42.0
            self.start_type = "ATG"

        def confidence(self) -> float:
            return 98.5

    class FakeGenes(list):
        def __init__(self, genes) -> None:
            super().__init__(genes)
            self.training_info = types.SimpleNamespace(translation_table=11)

    class FakeGeneFinder:
        def __init__(self, **kwargs) -> None:
            self.kwargs = kwargs

        def train(self, *seqs, translation_table: int):
            return types.SimpleNamespace(translation_table=translation_table)

        def find_genes(self, sequence: str):
            return FakeGenes([FakeGene()])

    fake_module = types.SimpleNamespace(GeneFinder=FakeGeneFinder)
    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.call_cds_pyrodigal._load_pyrodigal",
        lambda: fake_module,
    )

    call_cds_pyrodigal(
        normalized_sources_tsv=normalized_sources_tsv,
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        enabled=True,
        mode="call_only",
        pyrodigal_mode="single",
        translation_table="auto",
        min_gene_nt=90,
        mask_unknown_regions=True,
        closed_ends=False,
        training_file=None,
        default_translation_table=11,
        structure_rank=2,
        annotation_rank=3,
    )

    called = pd.read_csv(out_tsv, sep="\t")
    assert len(called) == 1
    row = called.iloc[0]
    assert str(row["source_id"]) == "pyrodigal_call"
    assert str(row["structure_source"]) == "pyrodigal"
    assert str(row["source_cds_id"]) == "c1_pyrodigal_1"
    assert int(row["start0"]) == 1
    assert int(row["end0"]) == 13
    assert int(row["frame"]) == 1


def test_import_pgap_annotation_reuses_format_specific_parsers(tmp_path: Path) -> None:
    contigs_fna = tmp_path / "contigs.fna"
    pgap_gff3 = tmp_path / "pgap.gff3"
    out_tsv = tmp_path / "pgap.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    pgap_gff3.write_text(
        "##gff-version 3\n"
        "c1\tPGAP\tCDS\t1\t12\t.\t+\t0\tID=cds1;locus_tag=PGAP1;gene=pg;product=pgap protein\n",
        encoding="utf-8",
    )

    import_pgap_annotation(
        contigs_fna=contigs_fna,
        out_tsv=out_tsv,
        enabled=True,
        pgap_gbk=None,
        pgap_gff3=pgap_gff3,
        genetic_table=11,
        structure_rank=1,
        annotation_rank=1,
    )

    imported = pd.read_csv(out_tsv, sep="\t")
    assert len(imported) == 1
    assert str(imported.iloc[0]["structure_source"]) == "pgap_import"
    assert str(imported.iloc[0]["gene_id"]) == "PGAP1"


def test_rescue_cds_with_diamond_fails_when_tool_unavailable(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    library_faa = tmp_path / "library.faa"
    out_tsv = tmp_path / "homology_hits.tsv"

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.rescue_cds_with_diamond.require_binary",
        lambda name: (_ for _ in ()).throw(RuntimeError("tool unavailable")),
    )

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKI*",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                }
            ]
        ),
        proteome_tsv,
    )
    library_faa.write_text(
        ">lib_hit gene=abc product=test_protein family_id=fam1\nMKI*\n"
        ">lib_other gene=xyz product=other family_id=fam2\nAAAA\n",
        encoding="utf-8",
    )

    with pytest.raises(RuntimeError, match="tool unavailable"):
        rescue_cds_with_diamond(
            proteome_tsv=proteome_tsv,
            out_tsv=out_tsv,
            libraries=[
                {
                    "id": "species_curated",
                    "path": str(library_faa),
                    "engine": "diamond",
                    "min_identity": 0.9,
                    "min_query_cov": 0.8,
                    "use_for": ["rescue", "naming"],
                }
            ],
        )


def test_rescue_cds_with_diamond_raises_when_tool_run_fails(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    library_faa = tmp_path / "library.faa"
    out_tsv = tmp_path / "homology_hits.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 8,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKTAYIAK",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                }
            ]
        ),
        proteome_tsv,
    )
    library_faa.write_text(">lib_hit gene=kat product=kinase family_id=famK\nMKTAYIAK\n", encoding="utf-8")

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.rescue_cds_with_diamond.require_binary",
        lambda name: f"/usr/bin/{name}",
    )

    def _failing_run(cmd, check):
        raise subprocess.CalledProcessError(returncode=1, cmd=cmd)

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.rescue_cds_with_diamond.subprocess.run",
        _failing_run,
    )

    with pytest.raises(subprocess.CalledProcessError):
        rescue_cds_with_diamond(
            proteome_tsv=proteome_tsv,
            out_tsv=out_tsv,
            libraries=[
                {
                    "id": "species_curated",
                    "path": str(library_faa),
                    "engine": "diamond",
                    "min_identity": 0.9,
                    "min_query_cov": 0.8,
                    "use_for": ["rescue", "naming"],
                }
            ],
        )


def test_cluster_proteins_mmseqs_fails_when_tool_unavailable(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    out_tsv = tmp_path / "orthogroups.tsv"

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.cluster_proteins_mmseqs.require_binary",
        lambda name: (_ for _ in ()).throw(RuntimeError("tool unavailable")),
    )

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds2",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
            ]
        ),
        proteome_tsv,
    )

    with pytest.raises(RuntimeError, match="tool unavailable"):
        cluster_proteins_mmseqs(
            proteome_tsv=proteome_tsv,
            out_tsv=out_tsv,
            identity_threshold=0.9,
            query_cov_threshold=0.8,
        )


def test_cluster_proteins_mmseqs_raises_when_tool_run_fails(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    out_tsv = tmp_path / "orthogroups.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {"cds_id": "cds1", "aa_sequence": "MKTAYIAK"},
                {"cds_id": "cds2", "aa_sequence": "MKTAYIAK"},
            ]
        ),
        proteome_tsv,
    )

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.cluster_proteins_mmseqs.require_binary",
        lambda name: f"/usr/bin/{name}",
    )

    def _failing_run(cmd, check):
        raise subprocess.CalledProcessError(returncode=1, cmd=cmd)

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.cluster_proteins_mmseqs.subprocess.run",
        _failing_run,
    )

    with pytest.raises(subprocess.CalledProcessError):
        cluster_proteins_mmseqs(
            proteome_tsv=proteome_tsv,
            out_tsv=out_tsv,
            identity_threshold=0.9,
            query_cov_threshold=0.8,
        )


def test_rescue_cds_with_diamond_uses_tool_runner_when_available(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    library_faa = tmp_path / "library.faa"
    out_tsv = tmp_path / "homology_hits.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                }
            ]
        ),
        proteome_tsv,
    )
    library_faa.write_text(">lib_hit gene=abc product=test_protein family_id=fam1\nMKIA\n", encoding="utf-8")

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.rescue_cds_with_diamond.require_binary",
        lambda name: f"/usr/bin/{name}",
    )

    def _fake_run(cmd, check):
        if "blastp" in cmd:
            out_path = Path(cmd[cmd.index("--out") + 1])
            out_path.write_text("cds1\tlib_hit\t100.0\t100.0\t100.0\t42.0\t1e-20\n", encoding="utf-8")
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.rescue_cds_with_diamond.subprocess.run",
        _fake_run,
    )

    rescue_cds_with_diamond(
        proteome_tsv=proteome_tsv,
        out_tsv=out_tsv,
        libraries=[
            {
                "id": "species_curated",
                "path": str(library_faa),
                "engine": "diamond",
                "min_identity": 0.9,
                "min_query_cov": 0.8,
                "use_for": ["rescue", "naming"],
            }
        ],
    )

    hits = pd.read_csv(out_tsv, sep="\t")
    assert len(hits) == 1
    assert str(hits.iloc[0]["notes"]) == "search_method=diamond"


def test_cluster_proteins_mmseqs_uses_tool_runner_when_available(tmp_path: Path, monkeypatch) -> None:
    proteome_tsv = tmp_path / "proteome.tsv"
    out_tsv = tmp_path / "orthogroups.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds2",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 4,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
            ]
        ),
        proteome_tsv,
    )

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.cluster_proteins_mmseqs.require_binary",
        lambda name: f"/usr/bin/{name}",
    )

    def _fake_run(cmd, check):
        cluster_tsv = Path(cmd[2]).parent / "clusters_cluster.tsv"
        cluster_tsv.parent.mkdir(parents=True, exist_ok=True)
        cluster_tsv.write_text("rep1\tcds1\nrep1\tcds2\n", encoding="utf-8")
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.cluster_proteins_mmseqs.subprocess.run",
        _fake_run,
    )

    cluster_proteins_mmseqs(
        proteome_tsv=proteome_tsv,
        out_tsv=out_tsv,
        identity_threshold=0.9,
        query_cov_threshold=0.8,
    )

    groups = pd.read_csv(out_tsv, sep="\t")
    assert set(groups["cds_id"].astype(str)) == {"cds1", "cds2"}
    assert set(groups["notes"].astype(str)) == {"cluster_method=mmseqs_easy_cluster"}


def test_rescue_cds_with_diamond_runs_real_binary(tmp_path: Path) -> None:
    _require_tool_or_skip("diamond")

    proteome_tsv = tmp_path / "proteome.tsv"
    library_faa = tmp_path / "library.faa"
    out_tsv = tmp_path / "homology_hits.tsv"
    peptide = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": len(peptide),
                    "aa_sha256": "a" * 64,
                    "aa_sequence": peptide,
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                }
            ]
        ),
        proteome_tsv,
    )
    library_faa.write_text(
        f">lib_hit gene=kat product=kinase family_id=famK\n{peptide}\n"
        ">lib_other gene=other product=other family_id=famO\nGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG\n",
        encoding="utf-8",
    )

    rescue_cds_with_diamond(
        proteome_tsv=proteome_tsv,
        out_tsv=out_tsv,
        libraries=[
            {
                "id": "species_curated",
                "path": str(library_faa),
                "engine": "diamond",
                "min_identity": 0.9,
                "min_query_cov": 0.8,
                "use_for": ["rescue", "naming"],
            }
        ],
    )

    hits = pd.read_csv(out_tsv, sep="\t")
    assert len(hits) == 1
    row = hits.iloc[0]
    assert str(row["target_id"]) == "lib_hit"
    assert str(row["notes"]) == "search_method=diamond"


def test_rescue_cds_with_mmseqs_runs_real_binary(tmp_path: Path) -> None:
    _require_tool_or_skip("mmseqs")

    proteome_tsv = tmp_path / "proteome.tsv"
    library_faa = tmp_path / "library.faa"
    out_tsv = tmp_path / "homology_hits.tsv"
    peptide = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": len(peptide),
                    "aa_sha256": "a" * 64,
                    "aa_sequence": peptide,
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                }
            ]
        ),
        proteome_tsv,
    )
    library_faa.write_text(
        f">lib_hit gene=kat product=kinase family_id=famK\n{peptide}\n"
        ">lib_other gene=other product=other family_id=famO\nGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG\n",
        encoding="utf-8",
    )

    rescue_cds_with_diamond(
        proteome_tsv=proteome_tsv,
        out_tsv=out_tsv,
        libraries=[
            {
                "id": "species_curated",
                "path": str(library_faa),
                "engine": "mmseqs2",
                "min_identity": 0.9,
                "min_query_cov": 0.8,
                "use_for": ["rescue", "naming"],
            }
        ],
    )

    hits = pd.read_csv(out_tsv, sep="\t")
    assert len(hits) == 1
    row = hits.iloc[0]
    assert str(row["target_id"]) == "lib_hit"
    assert str(row["notes"]) == "search_method=mmseqs2"


def test_cluster_proteins_mmseqs_runs_real_binary(tmp_path: Path) -> None:
    _require_tool_or_skip("mmseqs")

    proteome_tsv = tmp_path / "proteome.tsv"
    out_tsv = tmp_path / "orthogroups.tsv"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 8,
                    "aa_sha256": "a" * 64,
                    "aa_sequence": "MKTAYIAK",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds2",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 8,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKTAYIAK",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds3",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "aa_len": 8,
                    "aa_sha256": "c" * 64,
                    "aa_sequence": "GGGGGGGG",
                    "structure_source": "pyrodigal",
                    "annotation_source": "pyrodigal",
                    "notes": "",
                },
            ]
        ),
        proteome_tsv,
    )

    cluster_proteins_mmseqs(
        proteome_tsv=proteome_tsv,
        out_tsv=out_tsv,
        identity_threshold=0.9,
        query_cov_threshold=0.8,
    )

    groups = pd.read_csv(out_tsv, sep="\t")
    assert set(groups["notes"].astype(str)) == {"cluster_method=mmseqs_easy_cluster"}
    memberships = groups.groupby("orthogroup_id")["cds_id"].apply(set).tolist()
    assert {frozenset(values) for values in memberships} == {frozenset({"cds1", "cds2"}), frozenset({"cds3"})}


def test_scan_domains_hmmer_runs_real_binary(tmp_path: Path) -> None:
    _require_tool_or_skip("hmmbuild")
    _require_tool_or_skip("hmmsearch")

    proteome_faa = tmp_path / "proteome.faa"
    msa_faa = tmp_path / "family.aln.faa"
    hmm_path = tmp_path / "family.hmm"
    out_tsv = tmp_path / "domain_hits.tsv"

    proteome_faa.write_text(">cds1\nMKTAYIAK\n>cds2\nGGGGGGGG\n", encoding="utf-8")
    msa_faa.write_text(">a\nMKTAYIAK\n>b\nMKTAYIAK\n", encoding="utf-8")

    import subprocess

    subprocess.run(["hmmbuild", str(hmm_path), str(msa_faa)], check=True)

    scan_domains_hmmer(
        proteome_faa=proteome_faa,
        out_tsv=out_tsv,
        hmms=[
            {
                "id": "famlib",
                "path": str(hmm_path),
                "engine": "hmmer",
                "evalue": 1e-3,
                "use_for": ["family"],
            }
        ],
        hmmsearch_bin="hmmsearch",
    )

    hits = pd.read_csv(out_tsv, sep="\t")
    assert not hits.empty
    assert "cds1" in set(hits["cds_id"].astype(str))


def test_finalize_cds_catalog_applies_homology_and_domain_evidence(tmp_path: Path) -> None:
    raw_catalog_tsv = tmp_path / "cds.catalog.raw.tsv"
    raw_qc_tsv = tmp_path / "cds_qc.raw.tsv"
    raw_report_json = tmp_path / "report.raw.json"
    homology_hits_tsv = tmp_path / "homology_hits.tsv"
    domain_hits_tsv = tmp_path / "domain_hits.tsv"
    out_catalog_tsv = tmp_path / "cds.catalog.tsv"
    out_qc_tsv = tmp_path / "cds_qc.tsv"
    out_report_json = tmp_path / "report.json"

    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cds_id": "cds1",
                    "start0": 0,
                    "end0": 12,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "start_codon": "ATG",
                    "stop_codon": "TAA",
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "has_internal_stop": False,
                    "cds_len_nt": 12,
                    "cds_sha256": "a" * 64,
                    "aa_len": 4,
                    "aa_sha256": "b" * 64,
                    "aa_sequence": "MKIA",
                    "structure_source": "pyrodigal",
                    "structure_rank": 4,
                    "annotation_source": "pyrodigal",
                    "annotation_rank": 4,
                    "parent_cds_id": "",
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                }
            ]
        ),
        raw_catalog_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "cluster_id": "cluster1",
                    "source_id": "src1",
                    "source_cds_id": "cds1",
                    "decision": "selected",
                    "structure_source": "pyrodigal",
                    "structure_rank": 4,
                    "annotation_source": "pyrodigal",
                    "annotation_rank": 4,
                    "notes": "",
                }
            ]
        ),
        raw_qc_tsv,
    )
    raw_report_json.write_text(json.dumps({"catalog_cds_n": 1}), encoding="utf-8")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "cds_id": "cds1",
                    "library_id": "lib1",
                    "engine": "diamond",
                    "target_id": "hit1",
                    "target_description": "x",
                    "identity": 1.0,
                    "query_cov": 1.0,
                    "subject_cov": 1.0,
                    "transfer_gene_symbol": "abc",
                    "transfer_product": "enzyme",
                    "transfer_family_id": "",
                    "notes": "",
                }
            ]
        ),
        homology_hits_tsv,
    )
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "cds_id": "cds1",
                    "library_id": "hmm1",
                    "hmm_id": "famA",
                    "evalue": 1e-10,
                    "bitscore": 42.0,
                    "notes": "",
                }
            ]
        ),
        domain_hits_tsv,
    )

    finalize_cds_catalog(
        raw_catalog_tsv=raw_catalog_tsv,
        raw_qc_tsv=raw_qc_tsv,
        raw_report_json=raw_report_json,
        homology_hits_tsv=homology_hits_tsv,
        domain_hits_tsv=domain_hits_tsv,
        out_catalog_tsv=out_catalog_tsv,
        out_qc_tsv=out_qc_tsv,
        out_report_json=out_report_json,
        diamond_rank=4,
        hmmer_rank=5,
    )

    finalized = pd.read_csv(out_catalog_tsv, sep="\t")
    row = finalized.iloc[0]
    assert str(row["gene_symbol"]) == "abc"
    assert str(row["product"]) == "enzyme"
    assert str(row["family_id"]) == "famA"
    assert "diamond_target=hit1" in str(row["notes"])
    assert "hmmer_hit=famA" in str(row["notes"])

    report = json.loads(out_report_json.read_text(encoding="utf-8"))
    assert int(report["diamond_annotation_transfers_n"]) == 1
    assert int(report["hmmer_family_assignments_n"]) == 1


def test_enrich_cds_bakta_parses_json_output_from_fake_runner(tmp_path: Path, monkeypatch) -> None:
    contigs_fna = tmp_path / "contigs.fna"
    seed_tsv = tmp_path / "seed.tsv"
    out_tsv = tmp_path / "bakta.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "seed",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "seed1",
                    "start0": 0,
                    "end0": 12,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "",
                    "gene_symbol": "",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                }
            ]
        ),
        seed_tsv,
    )

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.enrich_cds_bakta.require_binary",
        lambda name: "/usr/bin/bakta",
    )

    def _fake_run(cmd, check, **kwargs):
        if "--help" in cmd:
            return types.SimpleNamespace(returncode=0, stdout="usage: bakta [--regions REGIONS]\n")
        out_dir = Path(cmd[cmd.index("--output") + 1])
        prefix = cmd[cmd.index("--prefix") + 1]
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / f"{prefix}.json").write_text(
            json.dumps(
                {
                    "features": [
                        {
                            "type": "cds",
                            "contig": "c1",
                            "start": 1,
                            "stop": 12,
                            "strand": "+",
                            "locus": "BAKTA_00001",
                            "gene": "abc",
                            "product": "annotated protein",
                        }
                    ]
                }
            ),
            encoding="utf-8",
        )
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.enrich_cds_bakta.subprocess.run",
        _fake_run,
    )

    enrich_cds_bakta(
        contigs_fna=contigs_fna,
        seed_structural_candidates_tsv=seed_tsv,
        out_tsv=out_tsv,
        enabled=True,
        bakta_db="/tmp/bakta-db",
        use_regions_from_structural_catalog=True,
        default_translation_table=11,
        structure_source="bakta_regions",
        structure_rank=3,
        annotation_rank=3,
        protein_library_paths=[],
        hmm_library_paths=[],
        meta_mode=False,
    )

    enriched = pd.read_csv(out_tsv, sep="\t")
    assert len(enriched) == 1
    row = enriched.iloc[0]
    assert str(row["structure_source"]) == "bakta_regions"
    assert str(row["annotation_source"]) == "bakta"
    assert str(row["gene_symbol"]) == "abc"
    assert str(row["product"]) == "annotated protein"


def test_enrich_cds_bakta_runs_real_binary(tmp_path: Path, monkeypatch) -> None:
    bakta_bin, bakta_db = _require_bakta_integration_or_skip()

    contigs_fna = tmp_path / "contigs.fna"
    seed_tsv = tmp_path / "seed.tsv"
    out_tsv = tmp_path / "bakta.tsv"

    _write_fasta(contigs_fna, "g1::c1", "ATGAAATTTGGGCCCTAAATGAAATTTGGGCCCTAA")
    _write_tsv(
        pd.DataFrame(
            [
                {
                    "source_id": "seed",
                    "source_kind": "imported_structural_annotation",
                    "structure_source": "imported_curated",
                    "structure_rank": 1,
                    "annotation_source": "imported_curated",
                    "annotation_rank": 1,
                    "genome_id": "g1",
                    "contig_id": "g1::c1",
                    "record_id": "c1",
                    "source_cds_id": "seed1",
                    "start0": 0,
                    "end0": 18,
                    "strand": "+",
                    "frame": 0,
                    "translation_table": 11,
                    "is_partial_5p": False,
                    "is_partial_3p": False,
                    "gene_id": "SEED_00001",
                    "gene_symbol": "",
                    "product": "",
                    "family_id": "",
                    "notes": "",
                }
            ]
        ),
        seed_tsv,
    )

    tool_path = f"{Path(bakta_bin).parent}:{REPO_ROOT / '.venv' / 'bin'}:{os.environ.get('PATH', '')}"
    monkeypatch.setenv("PATH", tool_path)
    monkeypatch.setattr(
        "workflow.scripts.cds_annotation.enrich_cds_bakta.require_binary",
        lambda name: bakta_bin,
    )

    enrich_cds_bakta(
        contigs_fna=contigs_fna,
        seed_structural_candidates_tsv=seed_tsv,
        out_tsv=out_tsv,
        enabled=True,
        bakta_db=str(bakta_db),
        use_regions_from_structural_catalog=True,
        default_translation_table=11,
        structure_source="bakta_regions",
        structure_rank=3,
        annotation_rank=3,
        protein_library_paths=[],
        hmm_library_paths=[],
        meta_mode=False,
    )

    enriched = pd.read_csv(out_tsv, sep="\t")
    assert not enriched.empty
    row = enriched.iloc[0]
    assert str(row["structure_source"]) == "bakta_regions"
    assert str(row["annotation_source"]) == "bakta"
    assert str(row["contig_id"]) == "g1::c1"
