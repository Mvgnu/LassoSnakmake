---
name: "embeddings"
description: "Compute ESM2 embeddings for candidate peptides with deterministic ordering and metadata"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/rules/embeddings.smk"
    - "workflow/scripts/embeddings/embed_candidates.py"
  target:
    - "workflow/rules/embeddings.smk"
    - "workflow/scripts/embeddings/embed_candidates.py"
exports:
  - "output/embeddings/candidate_embeddings.pt"
  - "output/embeddings/candidate_ids.txt"
  - "output/embeddings/embeddings_meta.json"
consumes:
  - "dataset.output/candidates/precursor_dataset.faa"
  - "dataset.output/candidates/precursor_dataset.tsv"
  - "python deps: torch + transformers + huggingface_hub"
verification:
  - "snakemake -n output/embeddings/candidate_embeddings.pt"
status: "active"
---

# Embeddings Domain (v2)

## Invariants
- Candidate ordering is deterministic:
  - candidate_ids.txt is sorted by candidate_id
  - embeddings tensor row i corresponds to candidate_ids[i]
- Long-sequence embedder config is contract-validated before runtime:
  - `max_residues >= 1`
  - `fixed_batch_size >= 1`
  - `0 <= chunk_overhang < max_residues`
- Model configuration is recorded in embeddings_meta.json:
  - model name, layer, pooling, device, dtype, seed
- Backend behavior:
  - `backend=esm2` uses a single public embedding entrypoint from `workflow/scripts/embeddings/embed_candidates.py` with:
    - masked mean pooling over residues (BOS/EOS/PAD excluded)
    - long-sequence chunking with residue-consensus overlap stitching:
      - overlapping residue positions are averaged first across chunks
      - sequence embedding is then mean-pooled over the stitched residue track
    - fixed embedding batch execution (`100` sequences per forward batch)
  - `workflow/scripts/embeddings/embed_candidates.py` owns both dataset ordering / contract IO and ESM2 model execution.
  - any non-`esm2` backend value is rejected (no composition/fallback embeddings).
  - `backend=esm2` fails fast if `transformers` is unavailable (no silent fallback).
- Config surface:
  - `embeddings.max_residues`
  - `embeddings.chunk_overhang`
  - `embeddings.device` is strict:
    - `auto` selects the first available accelerator (`cuda`/`mps`) else `cpu`
    - explicit unavailable accelerator requests fail fast (no silent fallback to cpu)
  - `embeddings.chunk_overhang=0` means no overlap; positive values are used exactly as configured.
- Determinism mode:
  - enforce eval mode + fixed seeds
  - accept float tolerance in QC (not byte equality across GPUs)

## Test Strategy
- On fixtures: check M == len(candidate_ids) and N matches expected embedding dim.
- Unit tests verify masked pooling excludes special tokens and fails on no-residue inputs.
