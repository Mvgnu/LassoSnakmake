import pytest

torch = pytest.importorskip("torch")
from workflow.scripts.esm_long_embedder import pool_residue_embeddings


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
