from __future__ import annotations

from dataclasses import dataclass

import torch


def resolve_device(requested_device: str) -> str:
    requested = str(requested_device or "cpu")
    if requested == "auto":
        if torch.cuda.is_available():
            return "cuda"
        if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
            return "mps"
        return "cpu"
    if requested.startswith("cuda") and not torch.cuda.is_available():
        return "cpu"
    if requested == "mps" and not (getattr(torch.backends, "mps", None) and torch.backends.mps.is_available()):
        return "cpu"
    return requested


def pool_residue_embeddings(
    hidden: torch.Tensor,
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor,
    special_token_ids: set[int],
) -> torch.Tensor:
    """Mean-pool residue embeddings while excluding padding and special tokens."""
    valid = attention_mask.to(dtype=torch.bool)
    for token_id in sorted(special_token_ids):
        valid = valid & (input_ids != int(token_id))

    valid_float = valid.unsqueeze(-1).to(dtype=hidden.dtype)
    numer = (hidden * valid_float).sum(dim=1)
    denom = valid_float.sum(dim=1)
    pooled = numer / denom.clamp(min=1.0)

    # Fallback for rows with no non-special residues.
    fallback_rows = (denom.squeeze(-1) <= 0)
    if bool(fallback_rows.any()):
        mask_only = attention_mask.to(dtype=hidden.dtype).unsqueeze(-1)
        numer_fb = (hidden * mask_only).sum(dim=1)
        denom_fb = mask_only.sum(dim=1).clamp(min=1.0)
        pooled_fb = numer_fb / denom_fb
        pooled[fallback_rows] = pooled_fb[fallback_rows]
    return pooled


@dataclass(frozen=True)
class LongEmbeddingConfig:
    model_name: str
    layer: int
    device: str
    max_residues: int = 1022
    chunk_stride: int = 0
    max_batch_residues: int = 12000


class ESM2LongEmbedder:
    def __init__(self, cfg: LongEmbeddingConfig) -> None:
        try:
            from transformers import AutoTokenizer, EsmModel
        except Exception as exc:
            raise RuntimeError("ESM2 long embedding requires transformers to be installed") from exc

        self.cfg = cfg
        self.device = resolve_device(cfg.device)
        self.tokenizer = AutoTokenizer.from_pretrained(cfg.model_name)
        self.model = EsmModel.from_pretrained(cfg.model_name, add_pooling_layer=False)
        self.model.eval()
        self.model.to(self.device)

        special_ids: set[int] = set()
        for token_id in [self.tokenizer.cls_token_id, self.tokenizer.eos_token_id, self.tokenizer.pad_token_id]:
            if token_id is not None:
                special_ids.add(int(token_id))
        self.special_token_ids = special_ids

    def _embed_short_batch(self, sequences: list[str]) -> torch.Tensor:
        if not sequences:
            return torch.zeros((0, 0), dtype=torch.float32)
        encoded = self.tokenizer(
            sequences,
            return_tensors="pt",
            padding=True,
            truncation=False,
        )
        input_ids = encoded["input_ids"].to(self.device)
        attention_mask = encoded["attention_mask"].to(self.device)
        outputs = self.model(
            input_ids=input_ids,
            attention_mask=attention_mask,
            output_hidden_states=True,
        )
        hidden_states = outputs.hidden_states
        if hidden_states is None:
            raise RuntimeError("ESM2 forward pass returned no hidden_states")
        selected = hidden_states[int(self.cfg.layer)]
        pooled = pool_residue_embeddings(
            hidden=selected,
            input_ids=input_ids,
            attention_mask=attention_mask,
            special_token_ids=self.special_token_ids,
        )
        return pooled.cpu().to(dtype=torch.float32)

    def _chunk_stride(self) -> int:
        if int(self.cfg.chunk_stride) > 0:
            return int(self.cfg.chunk_stride)
        return max(1, int(self.cfg.max_residues) // 2)

    def _embed_long_sequence(self, sequence: str) -> torch.Tensor:
        clean = str(sequence or "").upper().replace(" ", "")
        if len(clean) <= int(self.cfg.max_residues):
            return self._embed_short_batch([clean])[0]

        stride = self._chunk_stride()
        chunk_embeds: list[torch.Tensor] = []
        start = 0
        while start < len(clean):
            chunk = clean[start : start + int(self.cfg.max_residues)]
            if not chunk:
                break
            chunk_embed = self._embed_short_batch([chunk])[0]
            chunk_embeds.append(chunk_embed)
            if start + int(self.cfg.max_residues) >= len(clean):
                break
            start += stride
        if not chunk_embeds:
            return torch.zeros((0,), dtype=torch.float32)
        return torch.stack(chunk_embeds, dim=0).mean(dim=0)

    def embed_batch(self, sequences: list[str], batch_size: int) -> torch.Tensor:
        cleaned = [str(seq or "").upper().replace(" ", "") for seq in sequences]
        if not cleaned:
            return torch.zeros((0, 0), dtype=torch.float32)

        output: list[torch.Tensor | None] = [None] * len(cleaned)
        max_len = int(self.cfg.max_residues)

        short_indices = [idx for idx, seq in enumerate(cleaned) if len(seq) <= max_len]
        long_indices = [idx for idx, seq in enumerate(cleaned) if len(seq) > max_len]

        with torch.inference_mode():
            for idx in long_indices:
                output[idx] = self._embed_long_sequence(cleaned[idx])

            short_indices_sorted = sorted(short_indices, key=lambda idx: len(cleaned[idx]))
            pending: list[int] = []
            pending_max = 0
            bs = max(1, int(batch_size))
            max_total = max(1, int(self.cfg.max_batch_residues))

            def flush_pending() -> None:
                nonlocal pending, pending_max
                if not pending:
                    return
                seqs = [cleaned[idx] for idx in pending]
                pooled = self._embed_short_batch(seqs)
                for row_idx, seq_idx in enumerate(pending):
                    output[seq_idx] = pooled[row_idx]
                pending = []
                pending_max = 0

            for idx in short_indices_sorted:
                seq_len = len(cleaned[idx]) + 2  # rough token overhead for BOS/EOS
                projected_max = max(pending_max, seq_len)
                projected_total = (len(pending) + 1) * projected_max
                if pending and (len(pending) >= bs or projected_total > max_total):
                    flush_pending()
                pending.append(idx)
                pending_max = max(pending_max, seq_len)
            flush_pending()

        vectors: list[torch.Tensor] = []
        for row in output:
            if row is None:
                raise RuntimeError("Embedding row assignment failed")
            vectors.append(row.to(dtype=torch.float32))
        return torch.stack(vectors, dim=0)
