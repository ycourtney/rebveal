#!/usr/bin/env bash
# Adapter dry run: the molecule-table adapter chain, with no aligner involved.
#
# Writes a fixed 460-read plan straight into a BAM (dryrun_make_bam.py), extracts molecules
# from it (dryrun_extract_molecules.py), adapts them to the rebveal pickle contract
# (examples/slurm/rescue_to_rebveal.py) and asserts an exact composition (dryrun_assert.py).
#
# It covers the EBER and low-complexity masks, alignment-strand -> transcript-strand
# conversion, GTF gene assignment, both rescue contigs, the >=2-read floor and the pickle
# contract. It covers NOTHING about the aligner: read placement is written, not discovered.
# The real alignment is tier1_run.sh.
#
# Usage:
#   examples/smoke/adapter_dry_run.sh [--work-dir DIR]
#
# Needs no STAR and no host FASTA. Runs inside `make smoke`.

set -euo pipefail

SMOKE_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "${SMOKE_DIR}/../.." && pwd)
RESCUE="${REPO_ROOT}/src/rebveal/reference/rescue"
export PYTHONPATH="${REPO_ROOT}/src${PYTHONPATH:+:${PYTHONPATH}}"

WORK_DIR=""
while [ $# -gt 0 ]; do
  case "$1" in
    --work-dir)  WORK_DIR="$2"; shift 2 ;;
    -h|--help)   sed -n '2,17p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
if [ -z "${WORK_DIR}" ]; then
  WORK_DIR=$(mktemp -d)
  trap 'rm -rf "${WORK_DIR}"' EXIT
fi

READS="${WORK_DIR}/reads"; ALIGN="${WORK_DIR}/align"; MOL="${WORK_DIR}/molecules"
mkdir -p "${READS}" "${ALIGN}"

echo "=== Adapter dry run (no aligner) ==="
python3 - "${SMOKE_DIR}" "${READS}/expected.json" <<'PY'
import json, pathlib, sys
sys.path.insert(0, sys.argv[1])
import dryrun_reads as plan
pathlib.Path(sys.argv[2]).write_text(json.dumps(plan.EXPECTED, indent=2, sort_keys=True))
PY
python3 "${SMOKE_DIR}/dryrun_make_bam.py" --align-dir "${ALIGN}"
python3 "${SMOKE_DIR}/dryrun_extract_molecules.py" \
    --bam "${ALIGN}/Aligned.sortedByCoord.out.bam" --sample SMOKE --out-dir "${MOL}" \
    --contig V01555.2 --contig EBV_DEL --contig V01555_TRJUNC \
    --mask-bed "${RESCUE}/ebv_lowcomplexity_all.bed"
for MINREADS in 1 2; do
  python3 "${REPO_ROOT}/examples/slurm/rescue_to_rebveal.py" \
      --molecule-dir "${MOL}" --out "${WORK_DIR}/smoke_minreads${MINREADS}.pkl" \
      --gtf "${RESCUE}/ebv_rescue.gtf" --min-reads "${MINREADS}"
done
python3 "${SMOKE_DIR}/dryrun_assert.py" --work-dir "${WORK_DIR}" --dry-run
