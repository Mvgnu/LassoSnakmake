import pytest

torch = pytest.importorskip("torch")
from workflow.contracts.embeddings import LongEmbeddingConfig
from workflow.scripts.embeddings.esm_long_embedder import (
    ESM2LongEmbedder,
    pool_residue_embeddings,
)


def test_masked_mean_pool_excludes_special_tokens() -> None:
    hidden = torch.tensor([[[10.0], [1.0], [3.0], [20.0], [0.0]]], dtype=torch.float32)
    input_ids = torch.tensor([[0, 7, 9, 2, 1]], dtype=torch.long)
    attention = torch.tensor([[1, 1, 1, 1, 0]], dtype=torch.long)
    pooled = pool_residue_embeddings(
        hidden=hidden,
        input_ids=input_ids,
        attention_mask=attention,
        special_token_ids={0, 1, 2},
    )
    assert pooled.shape == (1, 1)
    # mean of residue tokens only -> (1 + 3) / 2 = 2
    assert abs(float(pooled[0, 0]) - 2.0) < 1e-6


def test_long_embedding_stitches_overlap_by_residue_consensus() -> None:
    embedder = object.__new__(ESM2LongEmbedder)
    embedder.cfg = LongEmbeddingConfig(
        model_name="facebook/esm2_t6_8M_UR50D",
        layer=-1,
        device="cpu",
        max_residues=4,
        chunk_overhang=2,
        fixed_batch_size=100,
    )

    def _fake_chunk_embed(chunks: list[str]):
        assert chunks == ["ABCD", "CDEF"]
        return [
            torch.tensor([[1.0], [2.0], [3.0], [4.0]], dtype=torch.float32),
            torch.tensor([[30.0], [40.0], [50.0], [60.0]], dtype=torch.float32),
        ]

    setattr(embedder, "_embed_chunk_residue_batch", _fake_chunk_embed)

    pooled = embedder._embed_long_sequence("ABCDEF")
    # Per-residue consensus:
    # [1, 2, (3+30)/2, (4+40)/2, 50, 60] -> mean = 25.25
    assert pooled.shape == (1,)
    assert abs(float(pooled[0]) - 25.25) < 1e-6
