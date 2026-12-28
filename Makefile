# rebveal: smoke tests and the test suite.
#
#   make smoke                              Tier 0: is this install correct? No aligner run, no data, 2-5 min
#   make smoke-tier1 HOST_FA=chr14.fa.gz    Tier 1: real STAR, the packaged pipeline end to end, a few min
#   make smoke-tier1-wheel HOST_FA=...      Tier 1 on the built wheel, installed in a new environment (needs network for pip)
#   make test                               pytest only
#   make benchmark RUN_DIR=... OUT_DIR=...  rebuild the spike-in ladder (docs/validation_results.md)
#
# Everything runs from a bare checkout; PYTHONPATH points at src/, no install needed.
# Optional for smoke-tier1: FRAME=nc007605|rescue|both  WORK_DIR=/scratch/dir  THREADS=8

PYTHON ?= python3
export PYTHONPATH := $(CURDIR)/src

.PHONY: smoke smoke-tier0 smoke-quick smoke-adapter-dry smoke-tier1-dry smoke-tier1 smoke-tier1-wheel test help

help:
	@sed -n '3,10p' $(MAKEFILE_LIST)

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

# Tier 1 against the wheel a user would install, not the source tree. Optional: WHEEL=path.whl
smoke-tier1-wheel:
	@if [ -z "$(HOST_FA)" ]; then \
		echo "usage: make smoke-tier1-wheel HOST_FA=/path/to/chr14.fa.gz [WHEEL=dist/rebveal-X.Y.Z-py3-none-any.whl]"; \
		exit 2; \
	fi
	@bash examples/smoke/tier1_wheel.sh --host-fa "$(HOST_FA)" \
		$(if $(WHEEL),--wheel "$(WHEEL)") $(if $(FRAME),--frame "$(FRAME)") \
		$(if $(WORK_DIR),--work-dir "$(WORK_DIR)") $(if $(THREADS),--threads "$(THREADS)")

test:
	@$(PYTHON) -m pytest tests -q

# The spike-in ladder of docs/validation_results.md, rebuilt from your own runs.
# RUN_DIR holds one subdirectory per library with the files `rebveal call` reads.
# DEPTHS is optional and adds droplets carrying no viral molecule, which is what
# gives the ambient null a denominator.
benchmark:
	@if [ -z "$(RUN_DIR)" ] || [ -z "$(OUT_DIR)" ]; then \
		echo "usage: make benchmark RUN_DIR=/path/to/per-library-runs OUT_DIR=/path/to/out [DEPTHS=/path/to/depths] [NONB_FRAC=0.5]"; \
		exit 2; \
	fi
	@$(PYTHON) tools/merge_ladder_donors.py --run-dir "$(RUN_DIR)" \
		$(if $(DEPTHS),--depths "$(DEPTHS)") --out-dir "$(OUT_DIR)/donors"
	@$(PYTHON) tools/make_spikein_ladder.py \
		--pickle "$(OUT_DIR)/donors/donors.pkl" \
		--metadata "$(OUT_DIR)/donors/donor_metadata.csv" \
		--ncount "$(OUT_DIR)/donors/donor_ncount.csv" \
		--out-dir "$(OUT_DIR)/ladder" \
		--nonb-frac $(if $(NONB_FRAC),$(NONB_FRAC),0.5)
	@echo
	@echo "Ladder built. Now run the caller on $(OUT_DIR)/ladder and score it"
	@echo "against its truth.csv, following docs/validation_criteria.md."
