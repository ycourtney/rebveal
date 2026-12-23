#!/usr/bin/env bash
# End-to-end rebveal universal-builder demo on a tiny synthetic BAM.
#
# Generates a 12-read synthetic BAM on the EBV contig the builder counts, runs
# rebveal._build_pickle on it, and verifies the pickle contains the
# 5 expected "good" barcodes and no noise. Runs in ~5 seconds from a
# clean checkout; no cluster access or real data required.
#
# Usage:
#   cd examples/bam_demo
#   ./run_demo.sh

set -euo pipefail

DEMO_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "${DEMO_DIR}/../.." && pwd)

echo "=== rebveal demo ==="
echo "Demo dir: ${DEMO_DIR}"
echo "Repo:     ${REPO_ROOT}"
echo

echo "Step 1: generate synthetic BAM"
python3 "${DEMO_DIR}/make_synthetic_demo.py"
echo

echo "Step 2: build pickle with the universal builder"
PYTHONPATH="${REPO_ROOT}/src" python3 -m rebveal._build_pickle \
    --bam "${DEMO_DIR}/demo.bam" \
    --sample-id demo_sample \
    --out "${DEMO_DIR}/demo.pkl" \
    --log-level INFO
echo

echo "Step 3: verify pickle contents"
DEMO_PKL="${DEMO_DIR}/demo.pkl" PYTHONPATH="${REPO_ROOT}/src" python3 <<'PY'
import os
import pickle
from pathlib import Path

pkl_path = Path(os.environ["DEMO_PKL"])
with open(pkl_path, "rb") as f:
    pkl = pickle.load(f)

print(f"Samples in pickle: {sorted(pkl.keys())}")
assert list(pkl.keys()) == ["demo_sample"], f"unexpected samples: {list(pkl.keys())}"

sample = pkl["demo_sample"]
print(f"Thresholds present: {sorted(sample.keys())}")
assert sorted(sample.keys()) == [0.1, 0.2, 0.3, 0.4, 0.5], (
    f"wrong bins: {sorted(sample.keys())}"
)

# v2 pickle: innermost value is {umi: read_count} dict.
# UMI count per (barcode, gene) = len(inner); read count = sum(inner.values()).
def umis_in(bc_map):
    return sum(len(inner) for g in bc_map.values() for inner in g.values())

print()
print("Per-bin contents:")
for t in sorted(sample.keys()):
    bc_map = sample[t]
    n_bc = len(bc_map)
    n_umi = umis_in(bc_map)
    print(f"  t={t}: {n_bc} barcodes / {n_umi} total UMIs")

# The 5 good reads land on 4 distinct barcodes (one barcode has 2 reads
# targeting different genes). Cumulative binning means every good read
# qualifies for all 5 bins (match_frac = 91/91 = 1.0).
for t in (0.1, 0.5):
    bcs = set(sample[t].keys())
    assert len(bcs) == 4, f"t={t}: expected 4 unique barcodes, got {len(bcs)}"
    total_umi = umis_in(sample[t])
    assert total_umi == 5, f"t={t}: expected 5 total UMIs, got {total_umi}"

print()
print("=== DEMO PASSED ===")
print("The builder correctly:")
print("  - Accepted the 5 good 91M reads (4 barcodes, 5 UMIs)")
print("  - Rejected the 3 short-M reads (max_M < 50)")
print("  - Rejected the 2 hyper-splice reads (n_splice > 2)")
print("  - Skipped the 2 secondary alignments")
print("  - Populated cumulative match_frac bins at 0.1 through 0.5")
PY
