from pathlib import Path
import json

import pytest

from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.scripts.build_codon_usage import build_codon_usage
from workflow.scripts.ingest_genomes import ingest_genomes


def test_build_codon_usage_cds_per_genome_is_deterministic(tmp_path: Path) -> None:
    gbks = [
        Path("tests/fixtures/gbk/mini1.gbk"),
        Path("tests/fixtures/gbk/mini2.gbk"),
    ]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    out1 = tmp_path / "codon_usage1.json"
    out2 = tmp_path / "codon_usage2.json"

    ingest_genomes(gbk_paths=gbks, contigs_fna=contigs_fna, contigs_tsv=contigs_tsv)

    build_codon_usage(
        gbk_paths=gbks,
        contigs_tsv=contigs_tsv,
        contigs_fna=contigs_fna,
        out_json=out1,
        basis="cds",
        scope="per_genome",
        pseudocount=1.0,
        six_frame_min_aa=90,
        six_frame_max_aa=600,
    )
    build_codon_usage(
        gbk_paths=gbks,
        contigs_tsv=contigs_tsv,
        contigs_fna=contigs_fna,
        out_json=out2,
        basis="cds",
        scope="per_genome",
        pseudocount=1.0,
        six_frame_min_aa=90,
        six_frame_max_aa=600,
    )

    payload = json.loads(out1.read_text(encoding="utf-8"))
    validate_codon_usage_payload(payload)
    assert payload["scope"] == "per_genome"
    assert set(payload["profiles"].keys()) == {"mini1", "mini2"}
    assert out1.read_text(encoding="utf-8") == out2.read_text(encoding="utf-8")


def test_build_codon_usage_six_frame_requires_orfs_tsv(tmp_path: Path) -> None:
    gbks = [Path("tests/fixtures/gbk/mini1.gbk")]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    out = tmp_path / "codon_usage.json"
    ingest_genomes(gbk_paths=gbks, contigs_fna=contigs_fna, contigs_tsv=contigs_tsv)

    with pytest.raises(ValueError):
        build_codon_usage(
            gbk_paths=gbks,
            contigs_tsv=contigs_tsv,
            contigs_fna=contigs_fna,
            out_json=out,
            basis="six_frame_highconf",
            scope="per_genome",
            pseudocount=1.0,
            six_frame_min_aa=90,
            six_frame_max_aa=600,
            orfs_tsv=None,
        )
