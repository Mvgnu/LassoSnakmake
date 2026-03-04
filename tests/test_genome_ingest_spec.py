
import hashlib
import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from workflow.scripts.conservation.build_codon_usage import build_codon_usage
from workflow.scripts.genomes.ingest_genomes import ingest_genomes


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def test_genome_ingest_multi_record_namespaces_contigs_and_sorts(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_multi.gbk")
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"
    out_cds_tsv = tmp_path / "cds.tsv"

    ingest_genomes([gbk_path], out_fna, out_tsv, out_cds_tsv)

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
    cds_df = pd.read_csv(out_cds_tsv, sep="\t")
    assert cds_df.columns.tolist() == [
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
    assert cds_df["cds_id"].is_unique


def test_genome_ingest_empty_input_writes_header_only(tmp_path: Path) -> None:
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"
    out_cds_tsv = tmp_path / "cds.tsv"

    ingest_genomes([], out_fna, out_tsv, out_cds_tsv)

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
    cds_df = pd.read_csv(out_cds_tsv, sep="\t")
    assert len(cds_df) == 0
    assert cds_df.columns.tolist() == [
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


def test_genome_ingest_logs_malformed_gbk_and_keeps_valid_inputs(tmp_path: Path) -> None:
    good_gbk = Path("tests/fixtures/gbk/mini_cds.gbk")
    bad_gbk = tmp_path / "bad.gbk"
    bad_gbk.write_text("this is not a valid genbank file", encoding="utf-8")

    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"
    out_cds_tsv = tmp_path / "cds.tsv"
    out_status_tsv = tmp_path / "ingest_status.tsv"

    ingest_genomes(
        [good_gbk, bad_gbk],
        out_fna,
        out_tsv,
        out_cds_tsv,
        ingest_status_tsv=out_status_tsv,
    )

    contigs_df = pd.read_csv(out_tsv, sep="\t")
    assert len(contigs_df) >= 1
    assert all(
        contig_id.startswith("mini_cds::")
        for contig_id in contigs_df["contig_id"].astype(str).tolist()
    )

    status_df = pd.read_csv(out_status_tsv, sep="\t")
    assert len(status_df) == 2
    status_by_genome = {
        str(row.genome_id): str(row.status) for row in status_df.itertuples(index=False)
    }
    assert status_by_genome["mini_cds"] == "ok"
    assert status_by_genome["bad"] == "failed"
    failed_row = status_df[status_df["genome_id"].astype(str) == "bad"].iloc[0]
    assert str(failed_row["error_message"]).strip() != ""


def test_cds_coordinates_are_0_based_half_open_and_downstream_slice_matches(tmp_path: Path) -> None:
    gbk_path = Path("tests/fixtures/gbk/mini_cds.gbk")
    out_fna = tmp_path / "contigs.fna"
    out_tsv = tmp_path / "contigs.tsv"
    out_cds_tsv = tmp_path / "cds.tsv"
    codon_usage_json = tmp_path / "codon_usage.json"

    ingest_genomes([gbk_path], out_fna, out_tsv, out_cds_tsv)

    cds_df = pd.read_csv(out_cds_tsv, sep="\t")
    assert len(cds_df) == 1
    cds_row = cds_df.iloc[0]

    # GenBank "1..9" must become 0-based half-open [0,9) for downstream slicing.
    assert int(cds_row["nt_start_cds"]) == 0
    assert int(cds_row["nt_end_cds"]) == 9
    assert str(cds_row["strand"]) == "+"

    contig_seq = next(SeqIO.parse(str(out_fna), "fasta")).seq
    cds_seq = str(contig_seq[int(cds_row["nt_start_cds"]) : int(cds_row["nt_end_cds"])]).upper()
    assert cds_seq == "ATGAAAACC"
    assert str(cds_row["start_codon_triplet"]) == cds_seq[:3]
    assert str(cds_row["stop_codon_triplet"]) == cds_seq[-3:]

    # Downstream consumer must infer codons from emitted coordinates consistently.
    build_codon_usage(
        cds_tsv=out_cds_tsv,
        contigs_tsv=out_tsv,
        contigs_fna=out_fna,
        out_json=codon_usage_json,
        basis="cds",
        scope="per_genome",
        pseudocount=0.0,
    )
    payload = json.loads(codon_usage_json.read_text(encoding="utf-8"))
    profile = payload["profiles"]["mini_cds"]
    assert int(profile["total_codons"]) == 3
    assert float(profile["aa"]["M"]["ATG"]) == 1.0
    assert float(profile["aa"]["K"]["AAA"]) == 1.0
    assert float(profile["aa"]["K"]["AAG"]) == 0.0
    assert float(profile["aa"]["T"]["ACC"]) == 1.0
