from __future__ import annotations

import re

import torch
from workflow.contracts.embeddings import LongEmbeddingConfig


def resolve_device(requested_device: str) -> str:
    requested = str(requested_device).strip()
    if not requested:
        raise ValueError("embeddings.device must be non-empty")
    if requested == "auto":
        if torch.cuda.is_available():
            return "cuda"
        if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
            return "mps"
        return "cpu"
    if requested == "cpu":
        return "cpu"
    if requested.startswith("cuda"):
        if not torch.cuda.is_available():
            raise ValueError(
                f"CUDA device requested but CUDA is not available: {requested}"
            )
        return requested
    if requested == "mps":
        if not (
            getattr(torch.backends, "mps", None) and torch.backends.mps.is_available()
        ):
            raise ValueError("MPS device requested but MPS is not available")
        return "mps"
    raise ValueError(
        "Unsupported embeddings.device value "
        f"'{requested}'. Use one of: auto, cpu, cuda[:index], mps"
    )


def _normalize_sequence(sequence: str) -> str:
    value = str(sequence).strip().upper()
    if not value:
        raise ValueError("Encountered empty peptide sequence for ESM embedding")
    if re.search(r"\s", value):
        raise ValueError("Peptide sequences for ESM embedding must not contain whitespace")
    return value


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
    if bool((denom.squeeze(-1) <= 0).any()):
        raise ValueError(
            "Encountered sequence(s) with no non-special residue tokens; cannot pool."
        )
    return numer / denom


class ESM2LongEmbedder:
    def __init__(self, cfg: LongEmbeddingConfig) -> None:
        try:
            from transformers import AutoTokenizer, EsmModel
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "ESM2 long embedding requires transformers to be installed"
            ) from exc

        self.cfg = cfg
        self.device = resolve_device(cfg.device)
        self.tokenizer = AutoTokenizer.from_pretrained(cfg.model_name)
        self.model = EsmModel.from_pretrained(cfg.model_name, add_pooling_layer=False)
        self.model.eval()
        self.model.to(self.device)

        special_ids: set[int] = set()
        for token_id in [
            self.tokenizer.cls_token_id,
            self.tokenizer.eos_token_id,
            self.tokenizer.pad_token_id,
        ]:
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

    def _chunk_overhang(self) -> int:
        return int(self.cfg.chunk_overhang)

    def _embed_chunk_residue_batch(self, chunks: list[str]) -> list[torch.Tensor]:
        if not chunks:
            return []
        encoded = self.tokenizer(
            chunks,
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

        residue_embeddings: list[torch.Tensor] = []
        for row_idx, chunk in enumerate(chunks):
            valid = attention_mask[row_idx].to(dtype=torch.bool)
            for token_id in sorted(self.special_token_ids):
                valid = valid & (input_ids[row_idx] != int(token_id))
            row_residue = selected[row_idx][valid].cpu().to(dtype=torch.float32)
            if int(row_residue.shape[0]) != len(chunk):
                raise RuntimeError(
                    "Chunk residue embedding length mismatch: "
                    f"expected {len(chunk)} residues, got {int(row_residue.shape[0])}"
                )
            residue_embeddings.append(row_residue)
        return residue_embeddings

    def _embed_long_sequence(self, sequence: str) -> torch.Tensor:
        clean = _normalize_sequence(sequence)
        if len(clean) <= int(self.cfg.max_residues):
            return self._embed_short_batch([clean])[0]

        overhang = self._chunk_overhang()
        step = max(1, int(self.cfg.max_residues) - int(overhang))
        chunk_ranges: list[tuple[int, int]] = []
        chunks: list[str] = []
        for start in range(0, len(clean), step):
            end = min(len(clean), start + int(self.cfg.max_residues))
            chunk = clean[start:end]
            chunks.append(chunk)
            chunk_ranges.append((int(start), int(end)))
            if start + int(self.cfg.max_residues) >= len(clean):
                break
        if not chunks:
            raise RuntimeError(
                "Failed to split long sequence into embedding chunks"
            )
        residue_chunks = self._embed_chunk_residue_batch(chunks)
        dim = int(residue_chunks[0].shape[1])
        residue_sum = torch.zeros((len(clean), dim), dtype=torch.float32)
        residue_count = torch.zeros((len(clean), 1), dtype=torch.float32)

        for (start, end), residue_chunk in zip(
            chunk_ranges, residue_chunks, strict=True
        ):
            if int(residue_chunk.shape[0]) != (end - start):
                raise RuntimeError(
                    "Chunk range/residue embedding shape mismatch for long embedding stitch"
                )
            residue_sum[start:end] += residue_chunk
            residue_count[start:end] += 1.0

        if bool((residue_count <= 0.0).any()):
            raise RuntimeError(
                "Long embedding stitch produced uncovered residue positions"
            )

        residue_consensus = residue_sum / residue_count
        return residue_consensus.mean(dim=0)

    def embed_batch(self, sequences: list[str]) -> torch.Tensor:
        cleaned = [_normalize_sequence(seq) for seq in sequences]
        if not cleaned:
            return torch.zeros((0, 0), dtype=torch.float32)

        output: list[torch.Tensor] = []
        fixed_bs = max(1, int(self.cfg.fixed_batch_size))
        max_len = int(self.cfg.max_residues)

        with torch.inference_mode():
            for start in range(0, len(cleaned), fixed_bs):
                batch = cleaned[start : start + fixed_bs]
                short_positions = [
                    idx for idx, seq in enumerate(batch) if len(seq) <= max_len
                ]
                long_positions = [
                    idx for idx, seq in enumerate(batch) if len(seq) > max_len
                ]
                batch_output: list[torch.Tensor | None] = [None] * len(batch)

                if short_positions:
                    short_seqs = [batch[idx] for idx in short_positions]
                    pooled_short = self._embed_short_batch(short_seqs)
                    for row_idx, local_idx in enumerate(short_positions):
                        batch_output[local_idx] = pooled_short[row_idx]

                for local_idx in long_positions:
                    batch_output[local_idx] = self._embed_long_sequence(batch[local_idx])

                for row in batch_output:
                    if row is None:
                        raise RuntimeError("Embedding row assignment failed")
                    output.append(row.to(dtype=torch.float32))

        return torch.stack(output, dim=0)
