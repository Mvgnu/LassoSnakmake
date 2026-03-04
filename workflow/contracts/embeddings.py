"""Embeddings contract validators."""

from dataclasses import dataclass


@dataclass(frozen=True)
class LongEmbeddingConfig:
    model_name: str
    layer: int
    device: str
    max_residues: int = 1022
    chunk_overhang: int = 0
    fixed_batch_size: int = 100

    def __post_init__(self) -> None:
        if int(self.max_residues) < 1:
            raise ValueError("embeddings.max_residues must be >= 1")
        if int(self.fixed_batch_size) < 1:
            raise ValueError("fixed_batch_size must be >= 1")
        if int(self.chunk_overhang) < 0:
            raise ValueError("embeddings.chunk_overhang must be >= 0")
        if int(self.chunk_overhang) >= int(self.max_residues):
            raise ValueError(
                "embeddings.chunk_overhang must be < embeddings.max_residues"
            )


def validate_embeddings_alignment(candidate_ids: list[str], tensor_rows: int) -> None:
    if int(tensor_rows) != len(candidate_ids):
        raise ValueError(
            f"embeddings rows mismatch: tensor_rows={int(tensor_rows)} candidate_ids={len(candidate_ids)}"
        )


def validate_embeddings_meta(meta: dict[str, object]) -> None:
    required = {
        "backend",
        "model",
        "layer",
        "device",
        "dtype",
        "pooling",
        "seed",
        "num_candidates",
        "embedding_dim",
    }
    missing = sorted(required - set(meta.keys()))
    if missing:
        raise ValueError(f"embeddings_meta missing required keys: {missing}")

    if not isinstance(meta["seed"], int):
        raise ValueError("embeddings_meta.seed must be int")
    if not isinstance(meta["layer"], int):
        raise ValueError("embeddings_meta.layer must be int")
    if not isinstance(meta["num_candidates"], int):
        raise ValueError("embeddings_meta.num_candidates must be int")
    if not isinstance(meta["embedding_dim"], int):
        raise ValueError("embeddings_meta.embedding_dim must be int")
