PYTHON ?= .venv/bin/python
SMK ?= $(PYTHON) -m snakemake
PYTEST ?= PYTHONPATH=. .venv/bin/pytest
BASEDPYRIGHT ?= $(PYTHON) -m basedpyright

.PHONY: help dryrun smoke-dryrun smoke-run test test-smoke typecheck

help:
	@echo "Common commands:"
	@echo "  make dryrun       - Snakemake dry-run with workflow/config.yaml"
	@echo "  make smoke-dryrun - Snakemake dry-run with tests/config.smoke.yaml"
	@echo "  make smoke-run    - Execute smoke QC target"
	@echo "  make test         - Run full pytest suite"
	@echo "  make test-smoke   - Run key gating/config/conservation tests"
	@echo "  make typecheck    - Run basedpyright"

dryrun:
	$(SMK) -n -- all

smoke-dryrun:
	$(SMK) -n --configfile tests/config.smoke.yaml -- all

smoke-run:
	$(SMK) --cores 1 --configfile tests/config.smoke.yaml -- tests/tmp/smoke_output/qc/qc_report.json

test:
	$(PYTEST) -q

test-smoke:
	$(PYTEST) -q \
		tests/test_pipeline_core_config.py \
		tests/test_domain_gating_dag.py \
		tests/test_conservation_spec.py \
		tests/test_conservation_frameaware_spec.py

typecheck:
	$(BASEDPYRIGHT)
