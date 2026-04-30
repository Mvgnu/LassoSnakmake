---
name: "pipeline_core"
description: "Config gating, environment capture, module inclusion, run manifest/provenance"
author: "Magnus Ohle"
paths:
  current:
    - "workflow/Snakefile"
    - "workflow/rules/pipeline_core.smk"
    - "workflow/envs/core.yaml"
    - "workflow/envs/embeddings.yaml"
    - "workflow/envs/genotyping.yaml"
    - "workflow/scripts/core/validate_config.py"
    - "workflow/scripts/core/write_manifest.py"
    - "config.yaml"
  target:
    - "workflow/Snakefile"
    - "workflow/rules/pipeline_core.smk"
    - "workflow/envs/core.yaml"
    - "workflow/envs/embeddings.yaml"
    - "workflow/envs/genotyping.yaml"
    - "workflow/scripts/core/validate_config.py"
    - "workflow/scripts/core/write_manifest.py"
    - "workflow/config.schema.yaml"
exports:
  - "output/provenance/run_manifest.json"
  - "output/provenance/config.normalized.yaml"
consumes:
  - "config.yaml"
  - "git metadata (optional)"
verification:
  - "snakemake -n output/provenance/run_manifest.json"
  - "python workflow/scripts/core/validate_config.py --config config.yaml --schema workflow/config.schema.yaml"
status: "active"
---

# Pipeline Core Domain

## Scope
- Own the top-level Snakefile include strategy and config gating.
- Validate config against a schema before executing heavy rules.
- Emit a run manifest that proves reproducibility (inputs/config/tool versions).

## Invariants
- If a domain is disabled, its rule files must not be included (or must resolve to no-op stubs with explicit semantics).
- The pipeline must always emit `output/provenance/run_manifest.json` even on partial runs.
- Config is normalized (defaults applied, types validated) before downstream domains read it.
- Domain rules should include `run_manifest.json` as an input dependency so partial target invocations still materialize provenance.
- Domain rules should bind reproducible conda environments (`conda:`) so the full DAG is runnable with `snakemake --use-conda`.
- When `embeddings.enabled=true`, manifest software version capture must fail fast if required HF stack dependencies
  (`torch`, `transformers`, `huggingface_hub`) are unavailable.

## Output Contract
`run_manifest.json` must include:
- pipeline git commit (if available)
- config sha256 + a copy of normalized config (`config_normalized`)
- input file checksums (sha256)
- enabled domain gates
- software versions (required: python + snakemake; optional: torch/transformers/huggingface_hub when embeddings are enabled)
- timestamps and run_id

## Test Strategy
- Unit: config schema validation with a minimal config.
- Integration: `snakemake -n` produces manifest target without importing disabled domains.
