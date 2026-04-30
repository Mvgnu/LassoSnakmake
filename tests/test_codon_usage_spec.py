from pathlib import Path
import json

import pytest

from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.scripts.conservation.build_codon_usage import build_codon_usage
from workflow.scripts.genomes.ingest_genomes import ingest_single_gbk, merge_ingest_parts


def _ingest_parts(tmp_path: Path, gbks: list[Path]) -> Path:
    parts_dir = tmp_path / "genomes" / "parts"
    part_contigs_fna: list[Path] = []
    part_contigs_tsv: list[Path] = []
    part_cds_tsv: list[Path] = []
    part_status_json: list[Path] = []

    for gbk_path in gbks:
        stem = gbk_path.stem
        contigs_fna = parts_dir / f"{stem}.contigs.fna"
        contigs_tsv = parts_dir / f"{stem}.contigs.tsv"
        cds_tsv = parts_dir / f"{stem}.cds.tsv"
        status_json = parts_dir / f"{stem}.ingest_status.json"
        ingest_single_gbk(gbk_path, contigs_fna, contigs_tsv, cds_tsv, status_json)
        part_contigs_fna.append(contigs_fna)
        part_contigs_tsv.append(contigs_tsv)
        part_cds_tsv.append(cds_tsv)
        part_status_json.append(status_json)

    merge_ingest_parts(
        part_contigs_fna=part_contigs_fna,
        part_contigs_tsv=part_contigs_tsv,
        part_cds_tsv=part_cds_tsv,
        part_status_json=part_status_json,
        out_contigs_fna=tmp_path / "genomes" / "contigs.fna",
        out_contigs_tsv=tmp_path / "genomes" / "contigs.tsv",
        out_cds_tsv=tmp_path / "genomes" / "cds.tsv",
        out_status_tsv=tmp_path / "genomes" / "ingest_status.tsv",
    )
    return tmp_path / "genomes" / "ingest_status.tsv"


def test_build_codon_usage_cds_per_genome_is_deterministic(tmp_path: Path) -> None:
    ingest_status_tsv = _ingest_parts(
        tmp_path,
        [
            Path("tests/fixtures/gbk/mini1.gbk"),
            Path("tests/fixtures/gbk/mini2.gbk"),
        ],
    )
    out1 = tmp_path / "codon_usage1.json"
    out2 = tmp_path / "codon_usage2.json"

    build_codon_usage(
        ingest_status_tsv=ingest_status_tsv,
        out_json=out1,
        basis="cds",
        scope="per_genome",
        pseudocount=1.0,
    )
    build_codon_usage(
        ingest_status_tsv=ingest_status_tsv,
        out_json=out2,
        basis="cds",
        scope="per_genome",
        pseudocount=1.0,
    )

    payload = json.loads(out1.read_text(encoding="utf-8"))
    validate_codon_usage_payload(payload)
    assert payload["scope"] == "per_genome"
    assert set(payload["profiles"].keys()) == {"mini1", "mini2"}
    assert out1.read_text(encoding="utf-8") == out2.read_text(encoding="utf-8")


def test_build_codon_usage_six_frame_requires_orfs_tsv(tmp_path: Path) -> None:
    ingest_status_tsv = _ingest_parts(tmp_path, [Path("tests/fixtures/gbk/mini1.gbk")])
    out = tmp_path / "codon_usage.json"

    with pytest.raises(ValueError):
        build_codon_usage(
            ingest_status_tsv=ingest_status_tsv,
            out_json=out,
            basis="six_frame_highconf",
            scope="per_genome",
            pseudocount=1.0,
            orfs_tsv=None,
        )


def test_build_codon_usage_reads_from_ingest_parts(tmp_path: Path) -> None:
    ingest_status_tsv = _ingest_parts(tmp_path, [Path("tests/fixtures/gbk/mini_cds.gbk")])
    out = tmp_path / "codon_usage.json"

    build_codon_usage(
        ingest_status_tsv=ingest_status_tsv,
        out_json=out,
        basis="cds",
        scope="per_genome",
        pseudocount=0.0,
    )

    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["profiles"]["mini_cds"]["total_codons"] > 0


def test_build_codon_usage_six_frame_rejects_empty_orfs(tmp_path: Path) -> None:
    ingest_status_tsv = _ingest_parts(tmp_path, [Path("tests/fixtures/gbk/mini1.gbk")])
    orfs_tsv = tmp_path / "orfs.empty.tsv"
    out = tmp_path / "codon_usage.json"

    orfs_tsv.write_text(
        "\t".join(
            [
                "orf_id",
                "peptide_hash",
                "genome_id",
                "contig_id",
                "strand",
                "frame",
                "nt_start_orf",
                "nt_end_orf",
                "aa_len",
                "start_codon_triplet",
                "has_start_codon",
                "stop_codon_present",
                "source",
                "peptide_seq",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="non-empty ORF input"):
        build_codon_usage(
            ingest_status_tsv=ingest_status_tsv,
            out_json=out,
            basis="six_frame_highconf",
            scope="per_genome",
            pseudocount=1.0,
            orfs_tsv=orfs_tsv,
        )
