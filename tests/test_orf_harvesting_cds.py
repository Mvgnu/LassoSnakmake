
from pathlib import Path

import pandas as pd
import pytest

from workflow.scripts.extract_orfs import harvest_orfs
from workflow.scripts.ingest_genomes import ingest_genomes


def test_orf_harvesting_include_cds_adds_cds_source(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_cds.gbk")

    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    out_faa = tmp_path / "orfs.faa"
    out_tsv = tmp_path / "orfs.tsv"

    ingest_genomes([gbk_path], contigs_fna, contigs_tsv)
    harvest_orfs(
        contigs_fna=contigs_fna,
        contigs_tsv=contigs_tsv,
        gbk_paths=[gbk_path],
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
    out_faa = tmp_path / "orfs.faa"
    out_tsv = tmp_path / "orfs.tsv"

    ingest_genomes([gbk_path], contigs_fna, contigs_tsv)
    # Break contract by replacing contigs.tsv with missing required columns.
    pd.DataFrame([{"contig_id": "mini_cds::contig1"}]).to_csv(contigs_tsv, sep="\t", index=False)

    with pytest.raises(ValueError):
        harvest_orfs(
            contigs_fna=contigs_fna,
            contigs_tsv=contigs_tsv,
            gbk_paths=[gbk_path],
            out_faa=out_faa,
            out_tsv=out_tsv,
            min_aa=2,
            max_aa=50,
            include_cds=True,
            start_codons={"ATG", "GTG", "TTG"},
        )
