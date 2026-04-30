
from pathlib import Path

import pandas as pd
import pytest

from workflow.scripts.orfs.extract_orfs import harvest_orfs
from workflow.scripts.genomes.ingest_genomes import ingest_genomes


def test_orf_harvesting_include_cds_adds_cds_source(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_cds.gbk")

    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out_faa = tmp_path / "orfs.faa"
    out_tsv = tmp_path / "orfs.tsv"

    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    harvest_orfs(
        contigs_fna=contigs_fna,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_faa=out_faa,
        out_tsv=out_tsv,
        min_aa=2,
        max_aa=50,
        include_cds=True,
        start_codons={"ATG", "GTG", "TTG"},
    )

    df = pd.read_csv(out_tsv, sep="\t")
    assert (df["source"] == "cds").any()


def test_orf_harvesting_rejects_invalid_contigs_contract(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_cds.gbk")
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out_faa = tmp_path / "orfs.faa"
    out_tsv = tmp_path / "orfs.tsv"

    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    # Break contract by replacing contigs.tsv with missing required columns.
    pd.DataFrame([{"contig_id": "mini_cds::contig1"}]).to_csv(contigs_tsv, sep="\t", index=False)

    with pytest.raises(ValueError):
        harvest_orfs(
            contigs_fna=contigs_fna,
            contigs_tsv=contigs_tsv,
            cds_tsv=cds_tsv,
            out_faa=out_faa,
            out_tsv=out_tsv,
            min_aa=2,
            max_aa=50,
            include_cds=True,
            start_codons={"ATG", "GTG", "TTG"},
        )


def test_orf_harvesting_rejects_cds_contig_missing_from_fasta(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_cds.gbk")
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out_faa = tmp_path / "orfs.faa"
    out_tsv = tmp_path / "orfs.tsv"

    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    cds = pd.read_csv(cds_tsv, sep="\t")
    cds.loc[0, "contig_id"] = "mini_cds::missing"
    cds.to_csv(cds_tsv, sep="\t", index=False)

    with pytest.raises(ValueError, match="contig_id not present in contigs FASTA"):
        harvest_orfs(
            contigs_fna=contigs_fna,
            contigs_tsv=contigs_tsv,
            cds_tsv=cds_tsv,
            out_faa=out_faa,
            out_tsv=out_tsv,
            min_aa=2,
            max_aa=50,
            include_cds=True,
            start_codons={"ATG", "GTG", "TTG"},
        )


def test_orf_harvesting_can_emit_single_genome_shard(tmp_path: Path) -> None:
    gbk_paths = [
        Path("tests/fixtures/gbk/mini1.gbk"),
        Path("tests/fixtures/gbk/mini_cds.gbk"),
    ]
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    out_faa = tmp_path / "mini1.faa"
    out_tsv = tmp_path / "mini1.tsv"

    ingest_genomes(gbk_paths, contigs_fna, contigs_tsv, cds_tsv)
    harvest_orfs(
        contigs_fna=contigs_fna,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_faa=out_faa,
        out_tsv=out_tsv,
        min_aa=2,
        max_aa=50,
        include_cds=False,
        start_codons={"ATG", "GTG", "TTG"},
        genome_id="mini1",
    )

    df = pd.read_csv(out_tsv, sep="\t")
    assert set(df["genome_id"].astype(str).tolist()) == {"mini1"}
