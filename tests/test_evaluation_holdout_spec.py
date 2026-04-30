import json
from pathlib import Path

import pandas as pd
import pytest
import torch
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from workflow.scripts.evaluation.compare_holdout import compare_holdout_summaries
from workflow.scripts.evaluation.make_holdout_cases import (
    _extract_pep_accession as extract_pep_accession_cases,
)
from workflow.scripts.evaluation.make_holdout_cases import build_holdout_cases
from workflow.scripts.evaluation.run_holdout_esm import (
    _extract_pep_accession as extract_pep_accession_esm,
)
from workflow.scripts.evaluation.run_holdout_esm import run_holdout_esm
from workflow.contracts.ids import peptide_hash
from workflow.scripts.genomes.ingest_genomes import ingest_genomes
from workflow.scripts.orfs.index_orfs import build_index


class FakeEmbedder:
    def __init__(self, vectors: dict[str, list[float]]) -> None:
        self.vectors = {
            str(key): torch.tensor(value, dtype=torch.float32)
            for key, value in vectors.items()
        }

    def embed_batch(self, sequences: list[str]) -> torch.Tensor:
        return torch.stack([self.vectors[str(sequence)] for sequence in sequences], dim=0)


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


def _write_manifest(path: Path) -> None:
    path.write_text(
        json.dumps(
            {
                "run_id": "run_test",
                "timestamp_utc": "2026-03-01T00:00:00+00:00",
                "git_commit": None,
                "config_sha256": "a" * 64,
                "config_normalized_path": "output/provenance/config.normalized.yaml",
                "config_normalized": {"evaluation_holdout": {"enabled": True}},
                "enabled_domains": {"evaluation_holdout": True},
                "input_checksums": {"input/validated_precursors.faa": "b" * 64},
                "software_versions": {"python": "3.14.2", "snakemake": "9.13.4"},
            }
        ),
        encoding="utf-8",
    )


def _write_orfs(path: Path, rows: list[dict[str, object]]) -> None:
    normalized = []
    for row in rows:
        row_copy = dict(row)
        row_copy["peptide_hash"] = peptide_hash(str(row_copy["peptide_seq"]))
        normalized.append(row_copy)
    pd.DataFrame(normalized).to_csv(path, sep="\t", index=False)


def _build_orf_index(shard_tsvs: list[Path], db_path: Path, recurrence_tsv: Path) -> None:
    build_index(shard_tsvs, db_path, recurrence_tsv)


def test_holdout_accession_fallback_parser_is_not_prefix_length_restricted() -> None:
    header = "record|something ABCDEFG123_987654.3 desc"
    assert extract_pep_accession_cases(header) == "ABCDEFG123_987654"
    assert extract_pep_accession_esm(header) == "ABCDEFG123_987654"


def test_build_holdout_cases_groups_dataset_truths_by_genome(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    orf_db = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"
    g1_orfs_tsv = tmp_path / "g1.tsv"
    g2_orfs_tsv = tmp_path / "g2.tsv"
    cases_tsv = tmp_path / "cases.tsv"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "source1",
                "contig_id": "source1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 12,
                "nt_end_window": 21,
                "source_locus_id": "orf_1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "TTT",
                "genome_id": "source2",
                "contig_id": "source2::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 24,
                "nt_end_core": 33,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 24,
                "nt_end_window": 33,
                "source_locus_id": "orf_2",
            },
            {
                "candidate_id": "c3",
                "peptide_seq": "VVV",
                "genome_id": "source3",
                "contig_id": "source3::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 36,
                "nt_end_core": 45,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a3",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 36,
                "nt_end_window": 45,
                "source_locus_id": "orf_3",
            },
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    _write_orfs(
        g1_orfs_tsv,
        [
            {
                "orf_id": "g1_o1",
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
                "orf_id": "g1_o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 24,
                "nt_end_orf": 33,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "TTT",
            },
        ],
    )
    _write_orfs(
        g2_orfs_tsv,
        [
            {
                "orf_id": "g2_o1",
                "peptide_hash": "h3",
                "genome_id": "g2",
                "contig_id": "g2::REC1",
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
        ],
    )
    _build_orf_index([g1_orfs_tsv, g2_orfs_tsv], orf_db, recurrence_tsv)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        orf_db=orf_db,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="genome_wide",
    )

    cases = pd.read_csv(cases_tsv, sep="\t")
    assert list(cases.columns) == [
        "case_id",
        "genome_id",
        "peptidase_accession",
        "truth_ref_id",
        "truth_peptide_seq",
        "truth_peptide_hash",
    ]
    assert cases.groupby("genome_id").size().to_dict() == {"g1": 2, "g2": 1}
    assert cases.groupby("case_id")["genome_id"].nunique().tolist() == [1, 1]
    g1_rows = cases[cases["genome_id"].astype(str) == "g1"]
    assert g1_rows["truth_peptide_seq"].astype(str).tolist() == ["MKT", "TTT"]


def test_build_holdout_cases_rejects_non_genome_wide_scope(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    validated_faa = tmp_path / "validated.faa"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)
    validated_faa.write_text(">v1|pep=WP_000001\nMKT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="search_scope=genome_wide"):
        build_holdout_cases(
            validated_faa=validated_faa,
            dataset_tsv=None,
            orf_db=None,
            cds_tsv=cds_tsv,
            out_tsv=tmp_path / "cases.tsv",
            window_nt=12,
            limit_gbks=0,
            limit_loci=0,
            truth_source="validated_faa",
            search_scope="oracle_window",
        )


def test_run_holdout_esm_reports_rank_per_heldout_truth_for_each_genome(tmp_path: Path) -> None:
    gbk_path = tmp_path / "g1.gbk"
    contigs_fna = tmp_path / "contigs.fna"
    contigs_tsv = tmp_path / "contigs.tsv"
    cds_tsv = tmp_path / "cds.tsv"
    dataset_tsv = tmp_path / "dataset.tsv"
    cases_tsv = tmp_path / "cases.tsv"
    orf_db = tmp_path / "orfs.sqlite"
    recurrence_tsv = tmp_path / "recurrence.tsv"
    orf_shards_dir = tmp_path / "orf_shards"
    orf_shards_dir.mkdir()
    g1_orfs_tsv = orf_shards_dir / "g1.tsv"
    manifest_json = tmp_path / "manifest.json"
    topk_tsv = tmp_path / "topk.tsv"
    top_hits_tsv = tmp_path / "top_hits.tsv"
    summary_json = tmp_path / "summary.json"
    compare_json = tmp_path / "compare.json"

    _write_gbk(gbk_path)
    ingest_genomes([gbk_path], contigs_fna, contigs_tsv, cds_tsv)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "source1",
                "contig_id": "source1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 12,
                "nt_end_window": 21,
                "source_locus_id": "orf_1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "TTT",
                "genome_id": "source2",
                "contig_id": "source2::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 24,
                "nt_end_core": 33,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 24,
                "nt_end_window": 33,
                "source_locus_id": "orf_2",
            },
            {
                "candidate_id": "c3",
                "peptide_seq": "VVV",
                "genome_id": "source3",
                "contig_id": "source3::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 36,
                "nt_end_core": 45,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a3",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 36,
                "nt_end_window": 45,
                "source_locus_id": "orf_3",
            },
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    _write_orfs(
        g1_orfs_tsv,
        [
            {
                "orf_id": "g1_o1",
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
                "orf_id": "g1_o2",
                "peptide_hash": "h2",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 24,
                "nt_end_orf": 33,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "TTT",
            },
            {
                "orf_id": "g1_o3",
                "peptide_hash": "h3",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 36,
                "nt_end_orf": 45,
                "aa_len": 3,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAA",
            },
        ],
    )
    _build_orf_index([g1_orfs_tsv], orf_db, recurrence_tsv)

    build_holdout_cases(
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        orf_db=orf_db,
        cds_tsv=cds_tsv,
        out_tsv=cases_tsv,
        window_nt=12,
        limit_gbks=0,
        limit_loci=0,
        truth_source="dataset",
        search_scope="genome_wide",
    )
    _write_manifest(manifest_json)

    run_holdout_esm(
        cases_tsv=cases_tsv,
        orf_shards_dir=orf_shards_dir,
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_top_hits_tsv=top_hits_tsv,
        out_summary_json=summary_json,
        method="esm_cosine_loo",
        cluster_hits=False,
        truth_source="dataset",
        top_k_candidates=3,
        reference_top_n=1,
        search_scope="genome_wide",
        embedder=FakeEmbedder(
            {
                "MKT": [1.0, 0.0],
                "TTT": [0.9, 0.1],
                "VVV": [0.95, 0.05],
                "AAA": [0.0, 1.0],
            }
        ),
    )

    topk = pd.read_csv(topk_tsv, sep="\t")
    top_hits = pd.read_csv(top_hits_tsv, sep="\t")
    summary = json.loads(summary_json.read_text(encoding="utf-8"))

    assert topk["truth_ref_id"].astype(str).tolist() == ["candidate=c1", "candidate=c2"]
    assert topk["rank"].astype(int).tolist() == [1, 2]
    assert topk["top1"].astype(int).tolist() == [1, 0]
    assert topk["top5"].astype(int).tolist() == [1, 1]
    assert topk["holdout_match_count"].astype(int).tolist() == [1, 1]
    assert top_hits["candidate_orf_id"].astype(str).tolist() == ["g1_o1", "g1_o2", "g1_o3"]
    assert top_hits["is_holdout"].astype(int).tolist() == [1, 1, 0]
    assert summary["cases_evaluated"] == 1
    assert summary["heldout_truths_evaluated"] == 2
    assert summary["search_scope"] == "genome_wide"
    assert summary["ranking_topk"]["top1"] == 0.5

    compare_holdout_summaries([summary_json], compare_json)
    compare = json.loads(compare_json.read_text(encoding="utf-8"))
    assert compare["best_method_by_top1"] == "esm_cosine_loo"


def test_run_holdout_esm_clusters_hits_by_overlap_not_peptide_identity(tmp_path: Path) -> None:
    cases_tsv = tmp_path / "cases.tsv"
    orf_shards_dir = tmp_path / "orf_shards"
    orf_shards_dir.mkdir()
    g1_orfs_tsv = orf_shards_dir / "g1.tsv"
    manifest_json = tmp_path / "manifest.json"
    dataset_tsv = tmp_path / "dataset.tsv"
    topk_tsv = tmp_path / "topk.tsv"
    top_hits_tsv = tmp_path / "top_hits.tsv"
    summary_json = tmp_path / "summary.json"

    pd.DataFrame(
        [
            {
                "case_id": "case_g1",
                "genome_id": "g1",
                "peptidase_accession": "a1",
                "truth_ref_id": "candidate=c1",
                "truth_peptide_seq": "MKT",
                "truth_peptide_hash": "h_truth",
            }
        ]
    ).to_csv(cases_tsv, sep="\t", index=False)

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "MKT",
                "genome_id": "source1",
                "contig_id": "source1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 12,
                "nt_end_core": 21,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 12,
                "nt_end_window": 21,
                "source_locus_id": "orf_1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "VVV",
                "genome_id": "source2",
                "contig_id": "source2::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 24,
                "nt_end_core": 33,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 12,
                "window_down_nt": 12,
                "nt_start_window": 24,
                "nt_end_window": 33,
                "source_locus_id": "orf_2",
            },
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    _write_orfs(
        g1_orfs_tsv,
        [
            {
                "orf_id": "o1",
                "peptide_hash": "h1",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 12,
                "nt_end_orf": 42,
                "aa_len": 10,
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
                "nt_end_orf": 39,
                "aa_len": 8,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "QQQ",
            },
            {
                "orf_id": "o3",
                "peptide_hash": "h3",
                "genome_id": "g1",
                "contig_id": "g1::REC1",
                "strand": "+",
                "frame": 0,
                "nt_start_orf": 60,
                "nt_end_orf": 90,
                "aa_len": 10,
                "start_codon_triplet": "ATG",
                "has_start_codon": True,
                "stop_codon_present": True,
                "source": "six_frame",
                "peptide_seq": "AAA",
            },
        ],
    )
    _write_manifest(manifest_json)

    run_holdout_esm(
        cases_tsv=cases_tsv,
        orf_shards_dir=orf_shards_dir,
        validated_faa=None,
        dataset_tsv=dataset_tsv,
        run_manifest_json=manifest_json,
        out_topk_tsv=topk_tsv,
        out_top_hits_tsv=top_hits_tsv,
        out_summary_json=summary_json,
        truth_source="dataset",
        cluster_hits=True,
        top_k_candidates=5,
        reference_top_n=1,
        search_scope="genome_wide",
        embedder=FakeEmbedder(
            {
                "MKT": [1.0, 0.0],
                "VVV": [0.9, 0.1],
                "QQQ": [0.95, 0.05],
                "AAA": [0.0, 1.0],
            }
        ),
    )

    top_hits = pd.read_csv(top_hits_tsv, sep="\t")
    assert top_hits["candidate_orf_id"].astype(str).tolist() == ["o2", "o3"]
