import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from workflow.scripts.genomes.ingest_genomes import ingest_genomes
from workflow.scripts.evaluation.make_holdout_cases import build_holdout_cases
from workflow.scripts.evaluation.run_holdout_identity import run_holdout_identity
from workflow.scripts.evaluation.compare_holdout import compare_holdout_summaries


def _write_gbk(path: Path) -> None:
    record = SeqRecord(Seq("ATG" * 30), id="REC1", name="REC1", description="test")
    record.annotations["molecule_type"] = "DNA"
    feature = SeqFeature(
        location=FeatureLocation(9, 30, strand=1),
        type="CDS",
        qualifiers={
            "protein_id": ["WP_000001.1"],
            "translation": ["MKTMKTM"],
        },
    )
    record.features.append(feature)
    with path.open("w", encoding="utf-8") as handle:
        SeqIO.write([record], handle, "genbank")


def test_evaluation_holdout_cases_and_identity_method(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"
    cases_tsv_1 = tmp_path / "cases1.tsv"
    cases_tsv_2 = tmp_path / "cases2.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    summary_json = tmp_path / "summary.json"
    compare_json = tmp_path / "compare.json"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")

    build_holdout_cases(
        validated_faa=validated_faa,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv_1,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
    )
    build_holdout_cases(
        validated_faa=validated_faa,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv_2,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
    )
    cases_1 = pd.read_csv(cases_tsv_1, sep="\t")
    cases_2 = pd.read_csv(cases_tsv_2, sep="\t")
    assert cases_1.equals(cases_2)
    assert len(cases_1) == 1
    assert str(cases_1.iloc[0]["peptidase_accession"]) == "WP_000001"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKT",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 15,
                "nt_end_orf": 27,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    manifest_json.write_text(
        json.dumps({"run_id": "run_test", "config_sha256": "a" * 64}),
        encoding="utf-8",
    )

    run_holdout_identity(
        cases_tsv=cases_tsv_1,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_summary_json=summary_json,
        method="identity_loo",
        cluster_hits=False,
    )
    topk = pd.read_csv(topk_tsv, sep="\t")
    assert len(topk) == 1
    assert int(topk.iloc[0]["top1"]) == 1
    assert int(topk.iloc[0]["holdout_match_count"]) == 1

    summary = json.loads(summary_json.read_text(encoding="utf-8"))
    assert summary["run_id"] == "run_test"
    assert summary["cluster_hits"] is False
    assert summary["ranking_topk"]["top1"] == 1.0

    compare_holdout_summaries([summary_json], compare_json)
    compare = json.loads(compare_json.read_text(encoding="utf-8"))
    assert int(compare["method_count"]) == 1
    assert compare["best_method_by_top1"] == "identity_loo"


def test_evaluation_holdout_dataset_truth_source(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    summary_json = tmp_path / "summary.json"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 0,
                "nt_end_window": 33,
                "source_locus_id": "orf_1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        contigs_tsv=contigs_tsv,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
    )
    cases = pd.read_csv(cases_tsv, sep="\t")
    assert len(cases) == 1
    assert str(cases.iloc[0]["peptidase_accession"]) == "a1"

    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 21,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MKT",
            }
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)

    manifest_json.write_text(
        json.dumps({"run_id": "run_test", "config_sha256": "a" * 64}),
        encoding="utf-8",
    )

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_summary_json=summary_json,
        method="identity_loo",
        cluster_hits=False,
        truth_source="dataset",
    )
    topk = pd.read_csv(topk_tsv, sep="\t")
    assert len(topk) == 1
    assert int(topk.iloc[0]["top1"]) == 1
    assert int(topk.iloc[0]["holdout_match_count"]) == 1


def test_evaluation_holdout_cluster_hits_collapses_duplicate_sequences(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    out_no_cluster = tmp_path / "topk_no_cluster.tsv"
    summary_no_cluster = tmp_path / "summary_no_cluster.json"
    out_cluster = tmp_path / "topk_cluster.tsv"
    summary_cluster = tmp_path / "summary_cluster.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 60,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 3,
                "nt_end_orf": 15,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAAA",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    validated_faa.write_text(">v1|pep=WP_000001\nAAAA\n", encoding="utf-8")
    manifest_json.write_text(
        json.dumps({"run_id": "run_test", "config_sha256": "a" * 64}),
        encoding="utf-8",
    )

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_no_cluster,
        out_summary_json=summary_no_cluster,
        method="identity_loo",
        cluster_hits=False,
    )
    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_cluster,
        out_summary_json=summary_cluster,
        method="identity_loo",
        cluster_hits=True,
    )

    no_cluster = pd.read_csv(out_no_cluster, sep="\t")
    cluster = pd.read_csv(out_cluster, sep="\t")
    assert int(no_cluster.iloc[0]["candidate_count"]) == 2
    assert int(cluster.iloc[0]["candidate_count"]) == 1
    assert int(cluster.iloc[0]["holdout_match_count"]) == 1
    assert json.loads(summary_cluster.read_text(encoding="utf-8"))["cluster_hits"] is True


def test_evaluation_holdout_cluster_hits_keeps_i_and_l_distinct(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orfs_tsv = tmp_path / "orfs.tsv"
    validated_faa = tmp_path / "validated.faa"
    manifest_json = tmp_path / "manifest.json"
    out_cluster = tmp_path / "topk_cluster.tsv"
    summary_cluster = tmp_path / "summary_cluster.json"

    pd.DataFrame(
        [
            {
                "case_id": "c1",
                "peptidase_accession": "WP_000001",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "record_id": "REC1",
                "locus_start": 0,
                "locus_end": 30,
                "window_start": 0,
                "window_end": 60,
                "truth_seqs_hash": "a" * 64,
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 0,
                "nt_end_orf": 12,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MIIK",
            },
            {
                "orf_id": "o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 3,
                "nt_end_orf": 15,
                "aa_len": 4,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "MLLK",
            },
        ]
    ).to_csv(orfs_tsv, sep="\t", index=False)
    validated_faa.write_text(">v1|pep=WP_000001\nMIIK\n", encoding="utf-8")
    manifest_json.write_text(
        json.dumps({"run_id": "run_test", "config_sha256": "a" * 64}),
        encoding="utf-8",
    )

    run_holdout_identity(
        cases_tsv=cases_tsv,
        orfs_tsv=orfs_tsv,
        validated_faa=validated_faa,
        run_manifest_json=manifest_json,
        out_topk_tsv=out_cluster,
        out_summary_json=summary_cluster,
        method="identity_loo",
        cluster_hits=True,
    )

    cluster = pd.read_csv(out_cluster, sep="\t")
    assert int(cluster.iloc[0]["candidate_count"]) == 2
