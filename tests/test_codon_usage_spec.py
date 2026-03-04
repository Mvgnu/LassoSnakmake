from pathlib import Path
import json

import pytest

from workflow.contracts.json_contracts import validate_codon_usage_payload
from workflow.scripts.conservation.build_codon_usage import build_codon_usage
from workflow.scripts.genomes.ingest_genomes import ingest_genomes


def test_build_codon_usage_cds_per_genome_is_deterministic(tmp_path: Path) -> None:
    gbks = [
        Path("tests/fixtures/gbk/mini1.gbk"),
        Path("tests/fixtures/gbk/mini2.gbk"),
    ]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out1 = tmp_path / "codon_usage1.json"
    out2 = tmp_path / "codon_usage2.json"

    ingest_genomes(gbk_paths=gbks, contigs_fna=contigs_fna, contigs_tsv=contigs_tsv, cds_tsv=cds_tsv)

    build_codon_usage(
        cds_tsv=cds_tsv,
        contigs_tsv=contigs_tsv,
        contigs_fna=contigs_fna,
        out_json=out1,
        basis="cds",
        scope="per_genome",
        pseudocount=1.0,
    )
    build_codon_usage(
        cds_tsv=cds_tsv,
        contigs_tsv=contigs_tsv,
        contigs_fna=contigs_fna,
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
    gbks = [Path("tests/fixtures/gbk/mini1.gbk")]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out = tmp_path / "codon_usage.json"
    ingest_genomes(gbk_paths=gbks, contigs_fna=contigs_fna, contigs_tsv=contigs_tsv, cds_tsv=cds_tsv)

    with pytest.raises(ValueError):
        build_codon_usage(
            cds_tsv=cds_tsv,
            contigs_tsv=contigs_tsv,
            contigs_fna=contigs_fna,
            out_json=out,
            basis="six_frame_highconf",
            scope="per_genome",
            pseudocount=1.0,
            orfs_tsv=None,
        )


def test_build_codon_usage_rejects_unknown_genome_ids_in_cds(tmp_path: Path) -> None:
    gbks = [Path("tests/fixtures/gbk/mini1.gbk")]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    bad_cds_tsv = tmp_path / "cds.bad.tsv"
    out = tmp_path / "codon_usage.json"
    ingest_genomes(gbk_paths=gbks, contigs_fna=contigs_fna, contigs_tsv=contigs_tsv, cds_tsv=cds_tsv)

    contig_id = contigs_tsv.read_text(encoding="utf-8").splitlines()[1].split("\t")[1]
    bad_cds_tsv.write_text(
        "\t".join(
            [
                "cds_id",
                "genome_id",
                "contig_id",
                "record_id",
                "strand",
                "frame",
                "nt_start_cds",
                "nt_end_cds",
                "start_codon_triplet",
                "stop_codon_triplet",
                "protein_id",
                "locus_tag",
                "gene",
                "source_path",
            ]
        )
        + "\n"
        + "\t".join(
            [
                "cds-test-1",
                "unexpected_genome",
                contig_id,
                "record1",
                "+",
                "0",
                "0",
                "3",
                "ATG",
                "TAA",
                "prot1",
                "locus1",
                "gene1",
                "tests/fixtures/gbk/mini1.gbk",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    with pytest.raises(KeyError):
        build_codon_usage(
            cds_tsv=bad_cds_tsv,
            contigs_tsv=contigs_tsv,
            contigs_fna=contigs_fna,
            out_json=out,
            basis="cds",
            scope="per_genome",
            pseudocount=1.0,
        )


def test_build_codon_usage_six_frame_rejects_empty_orfs(tmp_path: Path) -> None:
    gbks = [Path("tests/fixtures/gbk/mini1.gbk")]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    orfs_tsv = tmp_path / "orfs.empty.tsv"
    out = tmp_path / "codon_usage.json"

    ingest_genomes(
        gbk_paths=gbks,
        contigs_fna=contigs_fna,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
    )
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
            cds_tsv=cds_tsv,
            contigs_tsv=contigs_tsv,
            contigs_fna=contigs_fna,
            out_json=out,
            basis="six_frame_highconf",
            scope="per_genome",
            pseudocount=1.0,
            orfs_tsv=orfs_tsv,
        )
