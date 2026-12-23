#!/usr/bin/env bash
# Tier 1 smoke test: the packaged pipeline, end to end, on a real STAR alignment.
#
# For each shipped reference frame this runs exactly what a user runs:
#
#   1. tier1_fixture.py      generate a tiny 10x 5' library with a known answer
#   2. rebveal build-index   combined hg38 chr14 + EBV STAR index (cached)
#   3. rebveal run           extract -> align -> splice-scan -> build -> annotate -> call
#   4. tier1_assert.py       hard-assert the index, the alignment, the counts and the calls
#
# Frames:
#   nc007605   NC_007605.1, what `rebveal build-index --fasta NC_007605.fna` gives you
#   rescue     V01555.2 + EBV_DEL + V01555_TRJUNC, the contigs of the `rebveal fetch-index` index
#
# chr14 is the host decoy on purpose: it carries IGH, and IGH reads are what mismap onto EBV
# when the index has no host sequence. "0 host reads on any EBV contig" is asserted.
#
# Usage:
#   examples/smoke/tier1_run.sh --host-fa /path/to/chr14.fa[.gz]
#                               [--frame nc007605|rescue|both] [--work-dir DIR] [--threads N]
#
#   curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr14.fa.gz
#
# Needs STAR and samtools on PATH. A few minutes, nearly all of it the two index builds, which
# are cached in <work-dir>/<frame>/index. The work dir defaults to
# ${TMPDIR:-/tmp}/rebveal-smoke-tier1 and holds about 2 GB once both indexes exist.

set -euo pipefail

SMOKE_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "${SMOKE_DIR}/../.." && pwd)
export PYTHONPATH="${REPO_ROOT}/src${PYTHONPATH:+:${PYTHONPATH}}"
REBVEAL="python3 -m rebveal.cli"

HOST_FA=""
FRAME="both"
WORK_DIR="${TMPDIR:-/tmp}/rebveal-smoke-tier1"
THREADS=$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 2 )
READ_LEN=91         # tier1_fixture.py's READ_LEN; --sjdb-overhang is READ_LEN - 1

while [ $# -gt 0 ]; do
  case "$1" in
    --host-fa)   HOST_FA="$2"; shift 2 ;;
    --frame)     FRAME="$2"; shift 2 ;;
    --work-dir)  WORK_DIR="$2"; shift 2 ;;
    --threads)   THREADS="$2"; shift 2 ;;
    --no-star)   shift; exec bash "${SMOKE_DIR}/adapter_dry_run.sh" "$@" ;;
    -h|--help)   sed -n '2,27p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

case "${FRAME}" in
  both)            FRAMES="nc007605 rescue" ;;
  nc007605|rescue) FRAMES="${FRAME}" ;;
  *) echo "--frame must be nc007605, rescue or both (got ${FRAME})" >&2; exit 2 ;;
esac

if [ -z "${HOST_FA}" ]; then
  cat >&2 <<'MSG'
--host-fa is required: hg38 chr14, the same kind of FASTA a real index is built from.

    curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr14.fa.gz

Nothing is committed to the repo: the reads are generated from the reference FASTAs that ship
in the package plus this file.
MSG
  exit 2
fi
[ -s "${HOST_FA}" ] || { echo "no such host FASTA: ${HOST_FA}" >&2; exit 2; }
for tool in STAR samtools; do
  command -v "${tool}" >/dev/null || { echo "${tool} is not on PATH" >&2; exit 2; }
done

# Print the end of a log, clearly labelled, when a stage fails. `set -e` alone would exit
# here with nothing on screen but a status code.
show_log() {
  if [ -s "$1" ]; then
    echo "----- last ${2:-40} lines of $1 -----" >&2
    tail -n "${2:-40}" "$1" >&2
  else
    echo "----- $1 was not written -----" >&2
  fi
}

mkdir -p "${WORK_DIR}"
WORK_DIR=$(cd "${WORK_DIR}" && pwd)

echo "=== rebveal Tier 1 smoke test ==="
echo "repo:     ${REPO_ROOT}"
echo "work:     ${WORK_DIR}"
echo "host:     ${HOST_FA}"
echo "rebveal:  $(${REBVEAL} --version)"
echo "STAR:     $(STAR --version)"
echo "samtools: $(samtools --version | head -1)"
echo "frames:   ${FRAMES}"

# `rebveal build-index` reads the host FASTA as plain text.
case "${HOST_FA}" in
  *.gz)
    HOST_PLAIN="${WORK_DIR}/chr14.fa"
    [ -s "${HOST_PLAIN}" ] || { gzip -dc "${HOST_FA}" > "${HOST_PLAIN}.tmp" && mv "${HOST_PLAIN}.tmp" "${HOST_PLAIN}"; }
    ;;
  *) HOST_PLAIN=$(cd "$(dirname "${HOST_FA}")" && pwd)/$(basename "${HOST_FA}") ;;
esac

RC=0
for F in ${FRAMES}; do
  W="${WORK_DIR}/${F}"
  FIXTURE="${W}/fixture"; INDEX="${W}/index"; RESULTS="${W}/results"
  mkdir -p "${W}"
  echo
  echo "################ frame: ${F} ################"

  echo "[${F}] 1/4 fixture: reads, whitelist, Cell Ranger-style matrix"
  rm -rf "${FIXTURE}"
  python3 "${SMOKE_DIR}/tier1_fixture.py" --frame "${F}" --host-fa "${HOST_PLAIN}" \
      --out-dir "${FIXTURE}"

  echo "[${F}] 2/4 rebveal build-index (cached at ${INDEX})"
  # The cache is keyed on the EBV reference, so an index built from a different package
  # version's FASTA is rebuilt instead of being trusted.
  REF_SUM=$(cksum < "${FIXTURE}/ebv_reference.fa")
  if [ -s "${INDEX}/SA" ] && [ "$(cat "${INDEX}/.ebv_reference.cksum" 2>/dev/null)" = "${REF_SUM}" ]; then
    echo "  reusing"
  else
    rm -rf "${INDEX}"
    # STAR writes genomeGenerate's Log.out into the current directory.
    if ! (cd "${W}" && ${REBVEAL} build-index \
            --fasta "${FIXTURE}/ebv_reference.fa" --host-fasta "${HOST_PLAIN}" \
            --out "${INDEX}" --sjdb-overhang $((READ_LEN - 1)) --threads "${THREADS}" \
            > "${W}/build_index.log" 2>&1); then
      echo "[${F}] rebveal build-index FAILED" >&2
      show_log "${W}/build_index.log"
      show_log "${W}/Log.out"
      show_log "${INDEX}/Log.out"
      RC=1; continue
    fi
    echo "${REF_SUM}" > "${INDEX}/.ebv_reference.cksum"
    tail -n 1 "${W}/build_index.log" | sed 's/^/  /'
  fi

  echo "[${F}] 3/4 rebveal run --config study.yaml"
  cat > "${W}/study.yaml" <<YAML
# Written by examples/smoke/tier1_run.sh. The same keys a real study.yaml carries.
output_dir: ${RESULTS}
star_index: ${INDEX}
whitelist: ${FIXTURE}/whitelist.txt
library_prep: none          # standard 10x, no primer enrichment
umi_len: 12
star_threads: ${THREADS}
samples:
  - name: SMOKE
    r1: ${FIXTURE}/fastq/SMOKE_S1_L001_R1_001.fastq.gz
    r2: ${FIXTURE}/fastq/SMOKE_S1_L001_R2_001.fastq.gz
    cellranger_dir: ${FIXTURE}/outs
YAML
  rm -rf "${RESULTS}"
  if ! ${REBVEAL} run --config "${W}/study.yaml" > "${W}/run.log" 2>&1; then
    echo "[${F}] rebveal run FAILED" >&2
    show_log "${W}/run.log" 60
    show_log "${RESULTS}/SMOKE/star/Log.out"
    RC=1; continue
  fi
  grep -E 'Number of input reads|Uniquely mapped reads number' \
      "${RESULTS}/SMOKE/star/Log.final.out" | sed 's/^ */  /'

  echo "[${F}] 4/4 assertions"
  if ! python3 "${SMOKE_DIR}/tier1_assert.py" --fixture "${FIXTURE}" --index "${INDEX}" \
        --results "${RESULTS}"; then
    echo "[${F}] assertions FAILED; the run itself exited 0. Its log:" >&2
    show_log "${W}/run.log" 60
    show_log "${RESULTS}/SMOKE/star/Log.out" 25
    RC=1
  fi
done

echo
if [ "${RC}" -eq 0 ]; then
  echo "=== TIER 1 PASSED (${FRAMES}) ==="
  echo "Outputs are kept in ${WORK_DIR}/<frame>/results; ebv_positive_cells.csv is the answer file."
else
  echo "=== TIER 1 FAILED ==="
fi
exit "${RC}"
