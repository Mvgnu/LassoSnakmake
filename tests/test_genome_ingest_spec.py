
import hashlib
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from workflow.scripts.ingest_genomes import ingest_genomes


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def test_genome_ingest_multi_record_namespaces_contigs_and_sorts(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_multi.gbk")
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    ingest_genomes([gbk_path], out_fna, out_tsv)

    df = pd.read_csv(out_tsv, sep="\t")
    assert len(df) == 2
    assert df["contig_id"].is_monotonic_increasing
    assert all(contig_id.startswith("mini_multi::") for contig_id in df["contig_id"].astype(str))

    fasta_ids = [record.id for record in SeqIO.parse(str(out_fna), "fasta")]
    assert fasta_ids == sorted(fasta_ids)

    row = df.iloc[0]
    matching_seq = next(
        str(record.seq).upper()
        for record in SeqIO.parse(str(out_fna), "fasta")
        if record.id == row["contig_id"]
    )
    assert row["contig_sha256"] == _sha256(matching_seq)


def test_genome_ingest_empty_input_writes_header_only(tmp_path: Path) -> None:
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"

    ingest_genomes([], out_fna, out_tsv)

    df = pd.read_csv(out_tsv, sep="\t")
    assert len(df) == 0
    assert df.columns.tolist() == [
        "genome_id",
        "contig_id",
        "contig_len_nt",
        "source_path",
        "contig_sha256",
    ]
    fasta_records = list(SeqIO.parse(str(out_fna), "fasta"))
    assert len(fasta_records) == 0
