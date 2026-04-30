from __future__ import annotations

from Bio.Seq import Seq

from workflow.scripts.orfs.orf_extraction import chunk_orfs


def test_chunk_orfs_supports_alt_start_and_emits_start_stop_only() -> None:
    seq = Seq("GTGGAAGAATAACCCATGAAAAAA")
    hits = list(
        chunk_orfs(
            seq,
            "+",
            0,
            len(seq),
            min_aa=2,
            max_aa=50,
            start_codons={"ATG", "GTG", "TTG"},
        )
    )

    assert any(hit.start_codon == "GTG" and hit.stop_codon_present for hit in hits)
    assert all(hit.has_start_codon for hit in hits)
    assert all(hit.stop_codon_present for hit in hits)


def test_chunk_orfs_respects_start_codon_configuration() -> None:
    seq = Seq("GTGGAAGAATAA")
    hits = list(
        chunk_orfs(
            seq,
            "+",
            0,
            len(seq),
            min_aa=2,
            max_aa=50,
            start_codons={"ATG"},
        )
    )

    assert hits == []


def test_chunk_orfs_reverse_strand_frame_convention() -> None:
    seq = Seq("ATGAAAACCTAATTT")
    rc_hits = list(
        chunk_orfs(
            seq.reverse_complement(),
            "-",
            0,
            len(seq),
            min_aa=2,
            max_aa=50,
            start_codons={"ATG", "GTG", "TTG"},
        )
    )

    assert all(hit.strand == "-" for hit in rc_hits)
    assert all(hit.frame in {0, 1, 2} for hit in rc_hits)
