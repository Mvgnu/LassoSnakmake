import json
from pathlib import Path

import pandas as pd
import pytest

torch = pytest.importorskip("torch")
from workflow.scripts.embeddings.embed_candidates import build_embeddings


def test_embeddings_are_sorted_and_aligned(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    out_pt = tmp_path / "embeddings.pt"
    out_ids = tmp_path / "candidate_ids.txt"
    out_meta = tmp_path / "meta.json"

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "AAA",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 18,
                "source_locus_id": "o1",
            },
            {
                "candidate_id": "c2",
                "peptide_seq": "MKT",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 9,
                "nt_end_core": 18,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a2",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 27,
                "source_locus_id": "o2",
            },
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    def _fake_esm2_batch_embeddings(
        sequences: list[str],
        model_name: str,
        layer: int,
        device: str,
        max_residues: int = 1022,
        chunk_overhang: int = 0,
        fixed_batch_size: int = 100,
    ) -> tuple[object, str]:
        rows = len(sequences)
        tensor = torch.arange(rows * 4, dtype=torch.float32).reshape(rows, 4)
        return tensor, "mean_masked_residue"

    monkeypatch.setattr(
        "workflow.scripts.embeddings.embed_candidates._esm2_batch_embeddings",
        _fake_esm2_batch_embeddings,
    )

    build_embeddings(
        dataset_tsv,
        out_pt,
        out_ids,
        out_meta,
        seed=42,
        backend="esm2",
        model="facebook/esm2_t6_8M_UR50D",
        layer=-1,
        device="cpu",
    )

    ids = [line.strip() for line in out_ids.read_text(encoding="utf-8").splitlines() if line.strip()]
    tensor = torch.load(out_pt)
    meta = json.loads(out_meta.read_text(encoding="utf-8"))

    assert ids == ["c1", "c2"]
    assert int(tensor.shape[0]) == len(ids)
    assert int(tensor.shape[1]) == 4
    assert meta["backend"] == "esm2"
    assert meta["model"] == "facebook/esm2_t6_8M_UR50D"
    assert meta["layer"] == -1
    assert meta["num_candidates"] == 2


def test_embeddings_reject_invalid_dataset_contract(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    out_pt = tmp_path / "embeddings.pt"
    out_ids = tmp_path / "candidate_ids.txt"
    out_meta = tmp_path / "meta.json"

    pd.DataFrame([{"candidate_id": "c1", "peptide_seq": "AAA"}]).to_csv(dataset_tsv, sep="\t", index=False)

    with pytest.raises(ValueError):
        build_embeddings(
            dataset_tsv,
            out_pt,
            out_ids,
            out_meta,
            seed=42,
            backend="esm2",
            model="facebook/esm2_t6_8M_UR50D",
            layer=-1,
            device="cpu",
        )


def test_embeddings_reject_non_esm2_backend(tmp_path: Path) -> None:
    dataset_tsv = tmp_path / "dataset.tsv"
    out_pt = tmp_path / "embeddings.pt"
    out_ids = tmp_path / "candidate_ids.txt"
    out_meta = tmp_path / "meta.json"

    pd.DataFrame(
        [
            {
                "candidate_id": "c1",
                "peptide_seq": "AAA",
                "genome_id": "g1",
                "contig_id": "g1::c1",
                "strand": "+",
                "frame": 0,
                "nt_start_core": 0,
                "nt_end_core": 9,
                "nterm_extension_aa": 0,
                "cterm_extension_aa": 0,
                "anchor_id": "a1",
                "window_up_nt": 9,
                "window_down_nt": 9,
                "nt_start_window": 0,
                "nt_end_window": 18,
                "source_locus_id": "o1",
            }
        ]
    ).to_csv(dataset_tsv, sep="\t", index=False)

    with pytest.raises(ValueError, match="Only 'esm2' is supported"):
        build_embeddings(
            dataset_tsv,
            out_pt,
            out_ids,
            out_meta,
            seed=42,
            backend="aa_composition",
            model="facebook/esm2_t6_8M_UR50D",
            layer=-1,
            device="cpu",
        )
