#!/usr/bin/env bash
# Tier 0 smoke test: is this install correct? No aligner is run, no data is needed, 2-5 min.
#
# Six things, in order of how much they tell you:
#   1. pytest                     - the package's own contract
#   2. rebveal selftest           - packaged references resolve and match the gene panels
#   3. examples/bam_demo          - the universal builder against a BAM whose contig is
#                                   derived from _build_pickle's own constant, so a reference
#                                   migration can never silently zero it again
#   4. examples/mini chain        - build-counts -> annotate-cells -> call, end to end
#   5. adapter round trip         - molecule table -> v2 pickle -> rebveal loader
#   6. adapter dry run            - a fixed 460-read plan through the molecule-table adapter
#                                   chain, minus the aligner
#
# None of this runs an aligner. The real alignment is Tier 1 (tier1_run.sh).
#
# Usage:
#   examples/smoke/tier0.sh [--quick]     # --quick skips pytest
#
# No step needs STAR or samtools. With either one missing, pytest skips the tests that need
# the real binary (about 25) and runs the rest.
#
# Works from a bare checkout: PYTHONPATH is set to src/, no install required.

set -euo pipefail

SMOKE_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "${SMOKE_DIR}/../.." && pwd)
export PYTHONPATH="${REPO_ROOT}/src${PYTHONPATH:+:${PYTHONPATH}}"

QUICK=0
[ "${1:-}" = "--quick" ] && QUICK=1

WORK=$(mktemp -d)
trap 'rm -rf "${WORK}"' EXIT

RC=0
step() { printf '\n=== %s ===\n' "$1"; }
fail() { echo "  FAILED: $1" >&2; RC=1; }

echo "=== rebveal Tier 0 smoke test ==="
echo "repo:   ${REPO_ROOT}"
echo "python: $(python3 --version)"
python3 -c "import rebveal; print('rebveal:', rebveal.__file__)"

# --------------------------------------------------------------------------- #
if [ "${QUICK}" -eq 0 ]; then
  step "1/6 pytest"
  if python3 -m pytest "${REPO_ROOT}/tests" -q --no-header > "${WORK}/pytest.log" 2>&1; then
    tail -1 "${WORK}/pytest.log" | sed 's/^/  /'
  else
    tail -45 "${WORK}/pytest.log"
    fail "pytest"
    echo "  The other five steps run on their own with: make smoke-quick" >&2
  fi
else
  step "1/6 pytest (skipped: --quick)"
fi

# --------------------------------------------------------------------------- #
step "2/6 rebveal selftest"
python3 -m rebveal.cli selftest > "${WORK}/selftest.log" 2>&1 \
  && grep -q "selftest PASSED" "${WORK}/selftest.log" \
  && echo "  $(grep -c '\[PASS\]' "${WORK}/selftest.log") checks passed" \
  || { tail -30 "${WORK}/selftest.log"; fail "rebveal selftest"; }

# --------------------------------------------------------------------------- #
step "3/6 BAM builder demo (universal builder on a synthetic BAM)"
bash "${REPO_ROOT}/examples/bam_demo/run_demo.sh" > "${WORK}/bam_demo.log" 2>&1 \
  && grep -q "DEMO PASSED" "${WORK}/bam_demo.log" \
  && echo "  demo passed (5 reads -> 4 barcodes / 5 UMIs, float threshold keys)" \
  || { tail -20 "${WORK}/bam_demo.log"; fail "BAM builder demo"; }

# --------------------------------------------------------------------------- #
step "4/6 mini cohort: build-counts -> annotate-cells -> call"
MINI="${REPO_ROOT}/examples/mini"
if [ ! -s "${MINI}/solo/matrix.mtx" ]; then
  echo "  regenerating fixtures (examples/make_mini.py)"
  python3 "${REPO_ROOT}/examples/make_mini.py"
fi
# Results go to a temp dir that is removed on exit, so a smoke run leaves the checkout
# untouched. Set REBVEAL_SMOKE_OUT=/some/dir to keep them there instead.
if [ -n "${REBVEAL_SMOKE_OUT:-}" ]; then
  mkdir -p "${REBVEAL_SMOKE_OUT}"
  RESULTS=$(cd "${REBVEAL_SMOKE_OUT}" && pwd)
  rm -f "${RESULTS}/summary.json"    # a stale one must not pass for this run's
  echo "  keeping results in ${RESULTS}"
else
  RESULTS="${WORK}/mini_results"
  mkdir -p "${RESULTS}"
fi
# mini.yaml says `output_dir: "results"`, relative to the config. Run from a copy that
# names the results dir by absolute path.
sed "s|^output_dir:.*|output_dir: \"${RESULTS}\"|" "${MINI}/mini.yaml" > "${WORK}/mini.yaml"
grep -q "^output_dir: \"${RESULTS}\"$" "${WORK}/mini.yaml" \
  || fail "could not point mini.yaml at ${RESULTS}"
CLI="python3 -m rebveal.cli"
{
  ${CLI} build-counts --solo-dir "${MINI}/solo" --sample-id S1 \
      --out "${RESULTS}/rebveal_cell_genes.pkl"
  ${CLI} annotate-cells "S1,${MINI}/filtered" --cohort rebveal --out-dir "${RESULTS}"
  ${CLI} call --config "${WORK}/mini.yaml"
} > "${WORK}/mini.log" 2>&1 || { tail -25 "${WORK}/mini.log"; fail "mini chain"; }
if [ -s "${RESULTS}/summary.json" ]; then
  python3 - "${RESULTS}/summary.json" <<'PY'
import json, sys
s = json.load(open(sys.argv[1]))
keys = ("n_b_cells", "n_calls", "call_rate", "n_composition_medium_B", "n_composition_high_B")
shown = {k: s[k] for k in keys if k in s}
assert shown, f"summary.json has none of {keys}; keys are {sorted(s)[:10]}..."
print("  summary.json:", shown)
PY
else
  fail "mini chain produced no summary.json"
fi

# --------------------------------------------------------------------------- #
step "5/6 molecule-table adapter round trip"
python3 "${SMOKE_DIR}/adapter_roundtrip.py" --work-dir "${WORK}/roundtrip" || fail "adapter round trip"

# --------------------------------------------------------------------------- #
step "6/6 adapter dry run (molecule-table chain, no aligner)"
bash "${SMOKE_DIR}/adapter_dry_run.sh" --work-dir "${WORK}/dry" > "${WORK}/dry.log" 2>&1 \
  && grep -q "ADAPTER DRY RUN PASSED" "${WORK}/dry.log" \
  && echo "  460 reads -> exact gene composition, EBER masked, floor applied" \
  || { tail -30 "${WORK}/dry.log"; fail "adapter dry run"; }

echo
if [ "${RC}" -eq 0 ]; then
  echo "=== TIER 0 PASSED ==="
  echo "This proves the install. It does not prove an alignment: nothing above ran STAR."
  echo "Next: make smoke-tier1 HOST_FA=chr14.fa.gz   (STAR + samtools, a few minutes)"
  echo "      runs rebveal build-index and rebveal run on a generated library and checks the calls."
else
  echo "=== TIER 0 FAILED ==="
fi
exit "${RC}"
