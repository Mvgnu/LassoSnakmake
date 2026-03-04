import importlib.util

import pytest
import torch

from workflow.scripts.embeddings.embed_candidates import (
    _esm2_batch_embeddings,
    _pool_residue_embeddings,
)
from workflow.scripts.embeddings.esm_long_embedder import resolve_device


def test_pool_residue_embeddings_masks_special_tokens() -> None:
    hidden = torch.tensor(
        [
            [[1.0, 1.0], [3.0, 3.0], [5.0, 5.0], [9.0, 9.0], [0.0, 0.0]],
        ],
        dtype=torch.float32,
    )
    input_ids = torch.tensor(
        [
            [0, 10, 11, 2, 1],  # cls, residues, eos, pad
        ],
        dtype=torch.long,
    )
    attention_mask = torch.tensor(
        [
            [1, 1, 1, 1, 0],
        ],
        dtype=torch.long,
    )
    pooled = _pool_residue_embeddings(
        hidden=hidden,
        input_ids=input_ids,
        attention_mask=attention_mask,
        special_token_ids={0, 1, 2},
    )

    # First row excludes cls/eos/pad and averages residue token embeddings.
    assert torch.allclose(pooled[0], torch.tensor([4.0, 4.0]))


def test_pool_residue_embeddings_rejects_rows_without_residues() -> None:
    hidden = torch.tensor([[[2.0, 2.0], [4.0, 4.0], [0.0, 0.0]]], dtype=torch.float32)
    input_ids = torch.tensor([[0, 2, 1]], dtype=torch.long)  # cls/eos/pad only
    attention_mask = torch.tensor([[1, 1, 0]], dtype=torch.long)
    with pytest.raises(ValueError, match="no non-special residue tokens"):
        _pool_residue_embeddings(
            hidden=hidden,
            input_ids=input_ids,
            attention_mask=attention_mask,
            special_token_ids={0, 1, 2},
        )


def test_esm2_backend_does_not_silently_fallback_without_transformers() -> None:
    if importlib.util.find_spec("transformers") is None:
        with pytest.raises(RuntimeError):
            _esm2_batch_embeddings(
                sequences=["MKT"],
                model_name="facebook/esm2_t6_8M_UR50D",
                layer=-1,
                device="cpu",
            )
        return

    tensor, pooling = _esm2_batch_embeddings(
        sequences=["MKT"],
        model_name="facebook/esm2_t6_8M_UR50D",
        layer=-1,
        device="cpu",
    )
    assert pooling == "mean_masked_residue"
    assert tensor.ndim == 2
    assert int(tensor.shape[0]) == 1
    assert int(tensor.shape[1]) > 0


def test_resolve_device_rejects_unavailable_accelerator_requests() -> None:
    if not torch.cuda.is_available():
        with pytest.raises(ValueError, match="CUDA device requested"):
            resolve_device("cuda")

    if not (getattr(torch.backends, "mps", None) and torch.backends.mps.is_available()):
        with pytest.raises(ValueError, match="MPS device requested"):
            resolve_device("mps")
