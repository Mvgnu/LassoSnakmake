
import hashlib
import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from workflow.scripts.conservation.build_codon_usage import build_codon_usage
from workflow.scripts.genomes.ingest_genomes import (
    ingest_genomes,
    ingest_single_gbk,
    merge_ingest_parts,
)


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _ingest_part_and_status(tmp_path: Path, gbk_path: Path) -> Path:
    parts_dir = tmp_path / "parts"
    contigs_fna = parts_dir / f"{gbk_path.stem}.contigs.fna"
    contigs_tsv = parts_dir / f"{gbk_path.stem}.contigs.tsv"
    cds_tsv = parts_dir / f"{gbk_path.stem}.cds.tsv"
    status_json = parts_dir / f"{gbk_path.stem}.ingest_status.json"
    ingest_single_gbk(gbk_path, contigs_fna, contigs_tsv, cds_tsv, status_json)
    status_tsv = tmp_path / "ingest_status.tsv"
    merge_ingest_parts(
        part_contigs_fna=[contigs_fna],
        part_contigs_tsv=[contigs_tsv],
        part_cds_tsv=[cds_tsv],
        part_status_json=[status_json],
        out_contigs_fna=tmp_path / "merged.contigs.fna",
        out_contigs_tsv=tmp_path / "merged.contigs.tsv",
        out_cds_tsv=tmp_path / "merged.cds.tsv",
        out_status_tsv=status_tsv,
    )
    return status_tsv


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
    ingest_status_tsv = _ingest_part_and_status(tmp_path, gbk_path)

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
        ingest_status_tsv=ingest_status_tsv,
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


def test_merge_ingest_parts_streams_part_outputs_deterministically(tmp_path: Path) -> None:
    gbk_a = Path("tests/fixtures/gbk/mini_cds.gbk")
    gbk_b = Path("tests/fixtures/gbk/mini_multi.gbk")
    parts_dir = tmp_path / "parts"
    part_paths: list[tuple[Path, Path, Path, Path]] = []

    for gbk_path in [gbk_b, gbk_a]:
        stem = gbk_path.stem
        contigs_fna = parts_dir / f"{stem}.contigs.fna"
        contigs_tsv = parts_dir / f"{stem}.contigs.tsv"
        cds_tsv = parts_dir / f"{stem}.cds.tsv"
        status_json = parts_dir / f"{stem}.ingest_status.json"
        ingest_single_gbk(
            gbk_path=gbk_path,
            contigs_fna=contigs_fna,
            contigs_tsv=contigs_tsv,
            cds_tsv=cds_tsv,
            status_json=status_json,
        )
        part_paths.append((contigs_fna, contigs_tsv, cds_tsv, status_json))

    out_fna = tmp_path / "merged.contigs.fna"
    out_tsv = tmp_path / "merged.contigs.tsv"
    out_cds_tsv = tmp_path / "merged.cds.tsv"
    out_status_tsv = tmp_path / "merged.ingest_status.tsv"

    merge_ingest_parts(
        part_contigs_fna=[paths[0] for paths in part_paths],
        part_contigs_tsv=[paths[1] for paths in part_paths],
        part_cds_tsv=[paths[2] for paths in part_paths],
        part_status_json=[paths[3] for paths in part_paths],
        out_contigs_fna=out_fna,
        out_contigs_tsv=out_tsv,
        out_cds_tsv=out_cds_tsv,
        out_status_tsv=out_status_tsv,
    )

    contigs_df = pd.read_csv(out_tsv, sep="\t")
    status_df = pd.read_csv(out_status_tsv, sep="\t")
    fasta_ids = [record.id for record in SeqIO.parse(str(out_fna), "fasta")]

    assert contigs_df["contig_id"].tolist() == sorted(contigs_df["contig_id"].tolist())
    assert status_df["genome_id"].tolist() == sorted(status_df["genome_id"].astype(str).tolist())
    assert fasta_ids == sorted(fasta_ids)
