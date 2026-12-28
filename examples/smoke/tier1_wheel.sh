#!/usr/bin/env bash
# rebveal Tier 1 smoke test against the INSTALLED WHEEL.
#
# `tier1_run.sh` runs the source tree: it puts <repo>/src first on PYTHONPATH.
# That proves the code works and says nothing about the wheel a user installs.
# A data file left out of the wheel passes there and fails for them.
#
# This script closes that gap:
#   1. builds a wheel from this tree (or takes one with --wheel)
#   2. installs it, with its dependencies, into a new virtual environment
#   3. copies examples/smoke/ to a staging directory that has no source tree,
#      and checks that `import rebveal` there resolves inside the new environment
#   4. runs tier1_run.sh from the staging copy: real STAR, build-index, run, exact asserts
#
# Usage:
#   examples/smoke/tier1_wheel.sh --host-fa chr14.fa[.gz]
#                                 [--wheel rebveal-X.Y.Z-py3-none-any.whl]
#                                 [--frame nc007605|rescue|both] [--work-dir DIR]
#                                 [--threads N] [--python python3] [--venv DIR]
#
# --venv DIR skips steps 1 and 2 and uses an environment that already has the wheel
# installed (for a machine with no network).
#
# Needs STAR and samtools on PATH, and network access for pip (the build backend and
# rebveal's dependencies). Run it on the public export to test what will be published:
#
#   tools/release/make_public_tree.sh /tmp/public_tree
#   bash /tmp/public_tree/examples/smoke/tier1_wheel.sh --host-fa chr14.fa.gz

set -euo pipefail

SMOKE_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "${SMOKE_DIR}/../.." && pwd)

HOST_FA=""
WHEEL=""
HAVE_VENV=""
PY="python3"
WORK_DIR="${TMPDIR:-/tmp}/rebveal-smoke-tier1-wheel"
PASS_THROUGH=()

while [ $# -gt 0 ]; do
  case "$1" in
    --host-fa)   HOST_FA="$2"; shift 2 ;;
    --wheel)     WHEEL="$2"; shift 2 ;;
    --python)    PY="$2"; shift 2 ;;
    --venv)      HAVE_VENV="$2"; shift 2 ;;
    --work-dir)  WORK_DIR="$2"; shift 2 ;;
    --frame|--threads) PASS_THROUGH+=("$1" "$2"); shift 2 ;;
    -h|--help)   sed -n '2,28p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

[ -n "${HOST_FA}" ] || { echo "--host-fa is required (hg38 chr14, see tier1_run.sh --help)" >&2; exit 2; }
[ -s "${HOST_FA}" ] || { echo "no such host FASTA: ${HOST_FA}" >&2; exit 2; }
HOST_FA=$(cd "$(dirname "${HOST_FA}")" && pwd)/$(basename "${HOST_FA}")

# `make` exports PYTHONPATH=<repo>/src. Left set, every step below would import
# the source tree and this script would test nothing new.
unset PYTHONPATH

mkdir -p "${WORK_DIR}"
WORK_DIR=$(cd "${WORK_DIR}" && pwd -P)
VENV="${WORK_DIR}/venv"
STAGE="${WORK_DIR}/stage"

echo "=== rebveal Tier 1 smoke test, installed wheel ==="

if [ -n "${HAVE_VENV}" ]; then
  [ -x "${HAVE_VENV}/bin/python" ] || { echo "no python in --venv ${HAVE_VENV}" >&2; exit 2; }
  VENV=$(cd "${HAVE_VENV}" && pwd -P)
  echo "1/4 and 2/4 skipped: using the environment ${VENV}"
elif [ -z "${WHEEL}" ]; then
  echo "1/4 build the wheel from ${REPO_ROOT}"
  rm -rf "${WORK_DIR}/dist" "${WORK_DIR}/build-venv"
  "${PY}" -m venv "${WORK_DIR}/build-venv"
  "${WORK_DIR}/build-venv/bin/python" -m pip install --quiet --upgrade pip build
  "${WORK_DIR}/build-venv/bin/python" -m build --wheel --outdir "${WORK_DIR}/dist" "${REPO_ROOT}" \
    > "${WORK_DIR}/build.log" 2>&1 || { tail -n 40 "${WORK_DIR}/build.log" >&2; exit 1; }
  WHEEL=$(ls "${WORK_DIR}"/dist/rebveal-*.whl)
else
  echo "1/4 using the wheel ${WHEEL}"
  [ -s "${WHEEL}" ] || { echo "no such wheel: ${WHEEL}" >&2; exit 2; }
  WHEEL=$(cd "$(dirname "${WHEEL}")" && pwd)/$(basename "${WHEEL}")
fi

if [ -z "${HAVE_VENV}" ]; then
  echo "2/4 install $(basename "${WHEEL}") into a new environment"
  rm -rf "${VENV}"
  "${PY}" -m venv "${VENV}"
  "${VENV}/bin/python" -m pip install --quiet --upgrade pip
  "${VENV}/bin/python" -m pip install --quiet "${WHEEL}"
fi

echo "3/4 stage the smoke scripts away from the source tree"
rm -rf "${STAGE}"
mkdir -p "${STAGE}/examples" "${STAGE}/src/rebveal"
cp -R "${SMOKE_DIR}" "${STAGE}/examples/smoke"
# tier1_fixture.py reads the reference FASTAs from <repo>/src/rebveal/reference.
# Point that one path at the INSTALLED package's reference files. The staging
# src/rebveal/ holds nothing else and has no __init__.py, so Python still
# imports the installed package.
INSTALLED_PKG=$(cd / && "${VENV}/bin/python" -c 'import os, rebveal; print(os.path.dirname(os.path.realpath(rebveal.__file__)))')
[ -d "${INSTALLED_PKG}/reference" ] || { echo "the wheel carries no reference/ directory" >&2; exit 1; }
ln -s "${INSTALLED_PKG}/reference" "${STAGE}/src/rebveal/reference"

RESOLVED=$(cd "${STAGE}" && PYTHONPATH="${STAGE}/src" "${VENV}/bin/python" -c 'import os, rebveal; print(os.path.dirname(os.path.realpath(rebveal.__file__)))')
case "${RESOLVED}" in
  "${VENV}"/*) echo "    import rebveal -> ${RESOLVED}" ;;
  *) echo "import rebveal resolved to ${RESOLVED}, outside ${VENV}: this would not test the wheel" >&2; exit 1 ;;
esac
case "${RESOLVED}" in
  "${REPO_ROOT}"/src/*) echo "import rebveal resolved to the source tree" >&2; exit 1 ;;
esac
"${VENV}/bin/rebveal" --version
"${VENV}/bin/rebveal" selftest

echo "4/4 tier1_run.sh from the staging copy"
PATH="${VENV}/bin:${PATH}" bash "${STAGE}/examples/smoke/tier1_run.sh" \
  --host-fa "${HOST_FA}" --work-dir "${WORK_DIR}/run" ${PASS_THROUGH[@]+"${PASS_THROUGH[@]}"}

echo "=== Tier 1 passed on the installed package at ${RESOLVED} ==="
