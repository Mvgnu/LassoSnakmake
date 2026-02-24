"""Embeddings contract validators."""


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
