---
name: "embeddings"
description: "Compute ESM2 embeddings for candidate peptides with deterministic ordering and metadata"
paths:
  current:
    - "workflow/rules/embeddings.smk"
    - "workflow/scripts/embed_candidates.py"
    - "workflow/scripts/esm_long_embedder.py"
  target:
    - "workflow/rules/embeddings.smk"
    - "workflow/scripts/embed_candidates.py"
    - "workflow/scripts/esm_long_embedder.py"
exports:
  - "output/embeddings/candidate_embeddings.pt"
  - "output/embeddings/candidate_ids.txt"
  - "output/embeddings/embeddings_meta.json"
consumes:
  - "dataset.output/candidates/precursor_dataset.faa"
  - "dataset.output/candidates/precursor_dataset.tsv"
  - "python deps: torch (+ transformers when backend=esm2)"
verification:
  - "snakemake -n output/embeddings/candidate_embeddings.pt"
status: "active"
---

# Embeddings Domain (v2)

## Invariants
- Candidate ordering is deterministic:
  - candidate_ids.txt is sorted by candidate_id
  - embeddings tensor row i corresponds to candidate_ids[i]
- Model configuration is recorded in embeddings_meta.json:
  - model name, layer, pooling, device, dtype, seed
- Backend behavior:
  - `backend=aa_composition` emits deterministic 20-d composition vectors.
  - `backend=esm2` uses local utility `workflow/scripts/esm_long_embedder.py` with:
    - masked mean pooling over residues (BOS/EOS/PAD excluded)
    - long-sequence chunking (`max_residues`, `chunk_stride`)
    - batch memory guard (`max_batch_residues`)
  - `backend=esm2` fails fast if `transformers` is unavailable (no silent fallback).
- Config surface:
  - `embeddings.max_residues`
  - `embeddings.chunk_stride`
  - `embeddings.max_batch_residues`
- Determinism mode:
  - enforce eval mode + fixed seeds
  - accept float tolerance in QC (not byte equality across GPUs)

## Test Strategy
- On fixtures: check M == len(candidate_ids) and N matches expected embedding dim.
- Unit tests verify masked pooling excludes special tokens and that batch-size is honored in the ESM path.
