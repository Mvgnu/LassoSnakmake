"""
License: MIT
Author: Magnus Ohle
"""

import json
import random
import re
import sys
from pathlib import Path

import pandas as pd
import torch
from transformers import AutoTokenizer, EsmModel
from workflow.contracts.embeddings import (
    LongEmbeddingConfig,
    validate_embeddings_alignment,
    validate_embeddings_meta,
)
from workflow.contracts.tsv import validate_precursor_dataset_tsv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

POOLING_NAME = "mean_masked_residue"


def resolve_device(requested_device: str) -> str:
    if requested_device == "auto":
        if torch.cuda.is_available():
            return "cuda"
        if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
            return "mps"
        return "cpu"
    if requested_device == "cpu":
        return "cpu"
    if requested_device == "cuda":
        if not torch.cuda.is_available():
            raise ValueError(
                f"CUDA device requested but CUDA is not available: {requested_device}"
            )
        return requested_device
    if requested_device == "mps":
        if not (
            getattr(torch.backends, "mps", None) and torch.backends.mps.is_available()
        ):
            raise ValueError("MPS device requested but MPS is not available")
        return "mps"
    raise ValueError(
        "Unsupported embeddings.device value "
        f"'{requested_device}'. Use one of: auto, cpu, cuda[:index], mps"
    )


def _normalize_sequence(sequence: str) -> str:
    value = str(sequence).strip().upper()
    if not value:
        raise ValueError("Encountered empty peptide sequence for ESM embedding")
    if re.search(r"\s", value):
        raise ValueError(
            "Peptide sequences for ESM embedding must not contain whitespace"
        )
    return value


def pool_residue_embeddings(
    hidden: torch.Tensor,
    input_ids: torch.Tensor,
    attention_mask: torch.Tensor,
    special_token_ids: set[int],
) -> torch.Tensor:
    """Mean-pool residue embeddings while excluding padding and special tokens
    (padding BOS, EOS always contained, additional PAD due to batching needs to be pruned as well)."""
    valid = attention_mask.to(dtype=torch.bool)
    for token_id in sorted(special_token_ids):
        valid &= input_ids != token_id

    # unsqueeze to make it "1 more" dimensional to allow matrix multipl. later
    valid_float = valid.unsqueeze(-1).to(dtype=hidden.dtype)
    numer = (hidden * valid_float).sum(dim=1)
    denom = valid_float.sum(dim=1)
    if bool((denom.squeeze(-1) <= 0).any()):
        raise ValueError(
            "Encountered sequence(s) with no non-special residue tokens; cannot pool."
        )
    return numer / denom.clamp(min=1.0)


class ESM2LongEmbedder:
    def __init__(self, cfg: LongEmbeddingConfig) -> None:
        self.cfg = cfg
        self.device = resolve_device(cfg.device)
        self.tokenizer = AutoTokenizer.from_pretrained(
            cfg.model_name,
            local_files_only=True,
        )
        self.model = EsmModel.from_pretrained(
            cfg.model_name,
            add_pooling_layer=False,
            local_files_only=True,
        )
        self.model.eval()
        self.model.to(self.device)

        special_ids = {
            self.tokenizer.cls_token_id,
            self.tokenizer.eos_token_id,
            self.tokenizer.pad_token_id,
        }
        self.special_token_ids = {
            token_id for token_id in special_ids if token_id is not None
        }

    # This batching doesnt require a seperate overlap and avrging the overlap
    # In case of sequences exceeding the ESM tokenizer limit, additional
    # Overlap based batching is used to estimate the embedding of longer
    # peptides
    def _embed_short_batch(self, sequences: list[str]) -> torch.Tensor:
        if not sequences:
            return torch.zeros((0, 0), dtype=torch.float32)

        encoded = self.tokenizer(
            sequences,
            return_tensors="pt",
            padding=True,
            truncation=False,
        ).to(self.device)
        outputs = self.model(
            input_ids=encoded["input_ids"],
            attention_mask=encoded["attention_mask"],
            output_hidden_states=True,
        )
        hidden_states = outputs.hidden_states
        if hidden_states is None:
            raise RuntimeError("ESM2 forward pass returned no hidden_states")
        selected = hidden_states[self.cfg.layer]
        pooled = pool_residue_embeddings(
            hidden=selected,
            input_ids=encoded["input_ids"],
            attention_mask=encoded["attention_mask"],
            special_token_ids=self.special_token_ids,
        )
        # move pooled from device to cpu and convert to float32
        return pooled.cpu().to(dtype=torch.float32)

    # This is the experimental chunk, overlap, based embedding logic
    def _embed_chunk_residue_batch(self, chunks: list[str]) -> list[torch.Tensor]:
        if not chunks:
            return []

        encoded = self.tokenizer(
            chunks,
            return_tensors="pt",
            padding=True,
            truncation=False,
        ).to(self.device)
        outputs = self.model(
            input_ids=encoded["input_ids"],
            attention_mask=encoded["attention_mask"],
            output_hidden_states=True,
        )
        hidden_states = outputs.hidden_states
        if hidden_states is None:
            raise RuntimeError("ESM2 forward pass returned no hidden_states")
        selected = hidden_states[self.cfg.layer]

        residue_embeddings: list[torch.Tensor] = []
        # enumerate per peptide (row_idx) chunks
        for row_idx, chunk in enumerate(chunks):
            valid = encoded["attention_mask"][row_idx].to(dtype=torch.bool)
            for token_id in sorted(self.special_token_ids):
                valid &= encoded["input_ids"][row_idx] != token_id
            row_residue = selected[row_idx][valid].cpu().to(dtype=torch.float32)
            # fail if something goes wrong, yeah probably never happens.
            if row_residue.shape[0] != len(chunk):
                raise RuntimeError(
                    f"Chunk mismatch: expected {len(chunk)} residues, got {row_residue.shape[0]}"
                )
            # make a list of residue embeddings of all chunks per peptide
            residue_embeddings.append(row_residue)

        return residue_embeddings

    def _embed_long_sequence(self, sequence: str) -> torch.Tensor:
        clean = _normalize_sequence(sequence)
        # if normalised sequences is shorter than tokenizer limits use the short embedder
        if len(clean) <= self.cfg.max_residues:
            return self._embed_short_batch([clean])[0]

        # after the "slice" start the next "slice" with a defined overhang ensuring the residues
        # at the "cut" (being start/end of the peptide then) are not fully independetly informing the embedding
        step = max(1, self.cfg.max_residues - self.cfg.chunk_overhang)
        chunks: list[str] = []
        chunk_ranges: list[tuple[int, int]] = []
        # loop over chunks and slice with overhang, then emit a list of all chunks and break after all chunks have been
        # collected
        for start in range(0, len(clean), step):
            end = min(len(clean), start + self.cfg.max_residues)
            chunks.append(clean[start:end])
            chunk_ranges.append((start, end))
            if end >= len(clean):
                break

        # self explanatory
        residue_chunks = self._embed_chunk_residue_batch(chunks)
        dim = residue_chunks[0].shape[1]
        residue_sum = torch.zeros((len(clean), dim), dtype=torch.float32)
        residue_count = torch.zeros((len(clean), 1), dtype=torch.float32)

        # if a residue appears in two overlapping chunks,
        # its vectors are summed twice and count becomes 2
        for (start, end), residue_chunk in zip(
            chunk_ranges, residue_chunks, strict=True
        ):
            # (yes probably never happens who cares)
            if residue_chunk.shape[0] != (end - start):
                raise RuntimeError(
                    "Chunk range/residue embedding shape mismatch for long embedding stitch"
                )
            residue_sum[start:end] += residue_chunk
            residue_count[start:end] += 1.0

        # :3
        if bool((residue_count <= 0.0).any()):
            raise RuntimeError(
                "Long embedding stitch produced uncovered residue positions"
            )

        # one consensus embedding per original residue position
        residue_consensus = residue_sum / residue_count
        # now get the full peptide embedding and we cooked (or didnt but it sounds interesting)
        return residue_consensus.mean(dim=0)

    def embed_batch(self, sequences: list[str]) -> torch.Tensor:
        cleaned = [_normalize_sequence(sequence) for sequence in sequences]
        # if normalizing somehow doesnt normalize, ah yes,
        # its actually so dumb imma keep it 🌚
        if not cleaned:
            return torch.zeros((0, 0), dtype=torch.float32)

        output: list[torch.Tensor] = []
        fixed_batch_size = self.cfg.fixed_batch_size
        max_len = self.cfg.max_residues

        with torch.inference_mode():
            # Løp över da batches of sequences
            for start in range(0, len(cleaned), fixed_batch_size):
                batch = cleaned[start : start + fixed_batch_size]
                # Create a list with the same length as batch, initially filled with None
                # later we replace this with the tensor embedding
                batch_output: list[torch.Tensor | None] = [None] * len(batch)

                # The rest of this should be self explanatory...
                short_positions = [
                    idx
                    for idx, sequence in enumerate(batch)
                    if len(sequence) <= max_len
                ]
                long_positions = [
                    idx for idx, sequence in enumerate(batch) if len(sequence) > max_len
                ]

                if short_positions:
                    short_sequences = [batch[idx] for idx in short_positions]
                    pooled_short = self._embed_short_batch(short_sequences)
                    for row_idx, local_idx in enumerate(short_positions):
                        # thats the replacement for None step :)
                        batch_output[local_idx] = pooled_short[row_idx]

                for local_idx in long_positions:
                    batch_output[local_idx] = self._embed_long_sequence(
                        batch[local_idx]
                    )

                for row in batch_output:
                    if row is None:
                        raise RuntimeError("Embedding row assignment failed")
                    # float 32 that embedding and append to output which we return...
                    output.append(row.to(dtype=torch.float32))
        # here
        return torch.stack(output, dim=0)


# I should probably not have this as a seperate function
# but im too lazy to fix, so yeah imma have it as a seperate function
def embed_esm2_sequences(
    sequences: list[str],
    cfg: LongEmbeddingConfig,
) -> tuple[torch.Tensor, str]:
    embedder = ESM2LongEmbedder(cfg)
    return embedder.embed_batch(sequences), POOLING_NAME


# ts has layers
def _esm2_batch_embeddings(
    sequences: list[str],
    model_name: str,
    layer: int,
    device: str,
    max_residues: int = 1022,
    chunk_overhang: int = 0,
    fixed_batch_size: int = 100,
) -> tuple[torch.Tensor, str]:
    return embed_esm2_sequences(
        sequences=sequences,
        cfg=LongEmbeddingConfig(
            model_name=model_name,
            layer=layer,
            device=device,
            max_residues=max_residues,
            chunk_overhang=chunk_overhang,
            fixed_batch_size=fixed_batch_size,
        ),
    )


# now we talkin
def build_embeddings(
    dataset_tsv: Path,
    output_pt: Path,
    output_ids: Path,
    output_meta: Path,
    seed: int,
    backend: str,
    model: str,
    layer: int,
    device: str,
    max_residues: int = 1022,
    chunk_overhang: int = 0,
) -> None:
    # seed for reproducibility passed in
    random.seed(seed)
    torch.manual_seed(seed)
    # yup
    torch.use_deterministic_algorithms(True, warn_only=True)

    df = pd.read_csv(dataset_tsv, sep="\t")
    # validate based on the contract
    validate_precursor_dataset_tsv(df)
    if not df.empty:
        df = df.sort_values(["candidate_id"], kind="mergesort")

    # list of ids n sequences...
    candidate_ids = df["candidate_id"].astype(str).tolist()
    sequences = df["peptide_seq"].astype(str).tolist()

    # le model
    backend_name = backend.lower()
    if backend_name != "esm2":
        raise ValueError(
            f"Unsupported embeddings.backend='{backend}'. Only 'esm2' is supported."
        )

    # no need to be explained
    tensor, pooling_name = _esm2_batch_embeddings(
        sequences=sequences,
        model_name=model,
        layer=layer,
        device=device,
        max_residues=max_residues,
        chunk_overhang=chunk_overhang,
    )
    # more defensiveness
    validate_embeddings_alignment(candidate_ids, tensor.shape[0])

    for path in (output_pt, output_ids, output_meta):
        path.parent.mkdir(parents=True, exist_ok=True)

    torch.save(tensor, output_pt)
    output_ids.write_text(
        "\n".join(candidate_ids) + ("\n" if candidate_ids else ""),
        encoding="utf-8",
    )

    # finally we got our actual output
    meta = {
        "backend": backend,
        "model": model,
        "layer": layer,
        "device": resolve_device(device),
        "dtype": "float32",
        "pooling": pooling_name,
        "seed": seed,
        "num_candidates": len(candidate_ids),
        "embedding_dim": tensor.shape[1] if tensor.ndim == 2 else 0,
    }
    # contract validation
    validate_embeddings_meta(meta)
    output_meta.write_text(json.dumps(meta, indent=2, sort_keys=True), encoding="utf-8")


def _required_param(name: str) -> object:
    params = snakemake.params
    if isinstance(params, dict):
        if name not in params:
            raise KeyError(f"Missing required Snakemake param: {name}")
        return params[name]
    if hasattr(params, name):
        return getattr(params, name)
    raise KeyError(f"Missing required Snakemake param: {name}")


if "snakemake" in globals():
    if snakemake.log:
        sys.stderr = sys.stdout = open(snakemake.log[0], "w", encoding="utf-8")

    build_embeddings(
        dataset_tsv=Path(snakemake.input.tsv),
        output_pt=Path(snakemake.output.embeddings_pt),
        output_ids=Path(snakemake.output.embeddings_ids),
        output_meta=Path(snakemake.output.meta_json),
        seed=int(_required_param("seed")),
        backend=str(_required_param("backend")),
        model=str(_required_param("model")),
        layer=int(_required_param("layer")),
        device=str(_required_param("device")),
        max_residues=int(_required_param("max_residues")),
        chunk_overhang=int(_required_param("chunk_overhang")),
    )
