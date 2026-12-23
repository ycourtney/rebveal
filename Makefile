# rebveal: smoke tests and the test suite.
#
#   make smoke                              Tier 0: is this install correct? No aligner run, no data, 2-5 min
#   make smoke-tier1 HOST_FA=chr14.fa.gz    Tier 1: real STAR, the packaged pipeline end to end, a few min
#   make test                               pytest only
#
# Everything runs from a bare checkout; PYTHONPATH points at src/, no install needed.
# Optional for smoke-tier1: FRAME=nc007605|rescue|both  WORK_DIR=/scratch/dir  THREADS=8

PYTHON ?= python3
export PYTHONPATH := $(CURDIR)/src

.PHONY: smoke smoke-tier0 smoke-quick smoke-adapter-dry smoke-tier1-dry smoke-tier1 test help

help:
	@sed -n '3,8p' $(MAKEFILE_LIST)

smoke: smoke-tier0

smoke-tier0:
	@bash examples/smoke/tier0.sh

# Tier 0 without the pytest step, for when the suite has already run.
smoke-quick:
	@bash examples/smoke/tier0.sh --quick

# The molecule-table adapter chain with no aligner. Also runs inside `make smoke`.
smoke-adapter-dry:
	@bash examples/smoke/adapter_dry_run.sh $(if $(WORK_DIR),--work-dir "$(WORK_DIR)")

# Old name for smoke-adapter-dry.
smoke-tier1-dry: smoke-adapter-dry

smoke-tier1:
	@if [ -z "$(HOST_FA)" ]; then \
		echo "usage: make smoke-tier1 HOST_FA=/path/to/chr14.fa.gz"; \
		echo "  curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr14.fa.gz"; \
		exit 2; \
	fi
	@bash examples/smoke/tier1_run.sh --host-fa "$(HOST_FA)" \
		$(if $(FRAME),--frame "$(FRAME)") \
		$(if $(WORK_DIR),--work-dir "$(WORK_DIR)") $(if $(THREADS),--threads "$(THREADS)")

test:
	@$(PYTHON) -m pytest tests -q
