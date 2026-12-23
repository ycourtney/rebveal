#!/bin/bash
#SBATCH --job-name=rebveal
#SBATCH --array=0-11%4
#SBATCH --cpus-per-task=16
#SBATCH --mem=192G
#SBATCH --time=36:00:00
#SBATCH --output=rebveal_%A_%a.out
#
# One array task per sample, all driven by ONE cohort config. Set --array to
# 0-(N-1) for the N samples listed in study_cohort.yaml; an index past the end
# is a hard error, so a mismatch fails loudly instead of skipping samples.
#
# The %4 throttle is not cosmetic: each task writes 400+ GB of coordinate-sort
# bins under $TMPDIR. Twelve at once will fill a node's local scratch.
#
# Sizing, measured on ~1e9 read-pair 5' v3 libraries at 16 threads:
#     extract  ~4.5 h        mapping  ~3 h
#     Solo     ~1 h          BAM SORT 10-20 h   <-- dominates, and surprises
# That is 18.5 to 28.5 h per sample, so 36 h is not padding. A 12 h wall dies
# mid-sort after ~8 h of good work.
#
# --mem=192G: the sort buffer is real memory on top of the ~30 GB resident
# genome. rebveal sizes --limitBAMsortRAM to 45% of whatever you request here
# (24 GB minimum), so asking for more helps. For libraries of this size
# 128 G works and 64 G is tight. About 32 G is the floor for any library:
# STAR needs that much to load a GRCh38 index at all.
#
# Smaller libraries need less memory, scratch and time. Nothing smaller was
# benchmarked. Override on the command line: sbatch --mem=128G --time=24:00:00

# ---------------------------------------------------------------------------
# SITE CONFIGURATION -- environment variables, no edits needed:
#
#   STUDY=/data/ebv/study_cohort.yaml REBVEAL_ACTIVATE=/data/envs/rebveal/bin/activate \
#     sbatch --array=0-11%4 --account=myacct --partition=general run_cohort.sbatch
#
#   STUDY             cohort config. Default: study_cohort.yaml in the submit dir.
#   REBVEAL_ACTIVATE  (optional) a venv `activate` script to source.
#   REBVEAL_CONDA_ENV (optional) a conda env name or prefix to `conda activate`.
#   REBVEAL_MODULES   (optional) environment modules to load, e.g.
#                     "STAR/2.7.11b samtools/1.19". Names are site-specific and
#                     case-sensitive.
#   TASK_ID           (optional) 0-based sample index when not under `sbatch --array`.
#
# Set none of the three optional environment knobs if `rebveal`, STAR and
# samtools are already on PATH when the job starts (e.g. you submitted from an
# activated conda env and your site exports the environment).
#
# Account and partition are scheduler options: pass --account/--partition to
# sbatch, or export SBATCH_ACCOUNT/SBATCH_PARTITION.
# ---------------------------------------------------------------------------

set -eo pipefail        # never -u: conda/venv activation trips on unset vars

die(){ echo "FATAL: $*" >&2; exit 1; }

STUDY=${STUDY:-study_cohort.yaml}
IDX=${SLURM_ARRAY_TASK_ID:-${TASK_ID:-}}
[[ -n "$IDX" ]] || die "no task index. Submit with 'sbatch --array=0-(N-1)', or set TASK_ID=<0-based sample index>."

# PIN VERSIONS when you use modules. A bare `samtools` can resolve to a build
# whose shared libraries are missing on the node you happen to land on -- seen
# as
#   samtools: error while loading shared libraries: libcrypto.so.10
# at exit 127, AFTER STAR had already finished. rebveal's preflight executes
# both tools rather than just checking PATH, so that surfaces in seconds, but
# pinning avoids it entirely.
if [[ -n "${REBVEAL_MODULES:-}" ]]; then
    # shellcheck disable=SC2086
    module load $REBVEAL_MODULES || die "module load failed: $REBVEAL_MODULES"
fi
if [[ -n "${REBVEAL_ACTIVATE:-}" ]]; then
    [[ -f "$REBVEAL_ACTIVATE" ]] || die "REBVEAL_ACTIVATE is not a file: $REBVEAL_ACTIVATE"
    # shellcheck disable=SC1090
    source "$REBVEAL_ACTIVATE"
fi
if [[ -n "${REBVEAL_CONDA_ENV:-}" ]]; then
    command -v conda >/dev/null 2>&1 || die "REBVEAL_CONDA_ENV is set but conda is not on PATH."
    eval "$(conda shell.bash hook)"
    conda activate "$REBVEAL_CONDA_ENV" || die "conda activate failed: $REBVEAL_CONDA_ENV"
fi
for tool in rebveal STAR samtools; do
    command -v "$tool" >/dev/null 2>&1 \
        || die "$tool is not on PATH. Set REBVEAL_ACTIVATE, REBVEAL_CONDA_ENV or REBVEAL_MODULES (see the top of this script)."
done

# Cheap checks first. Everything below this line costs hours.
[[ -f "$STUDY" ]] || die "no study config at $STUDY. Set STUDY=/path/to/your.yaml."
rebveal --version
rebveal selftest

# --sample-index writes to <output_dir>/<sample name>/, which is what makes
# concurrent tasks safe: rebveal_ncount.csv and rebveal_metadata.csv are shared
# files each sample APPENDS to, so tasks must not share an output directory.
#
# Idempotent: skips any stage whose output already exists, so a task that dies
# in the sort resumes at the sort rather than repeating a 4.5 h extract.
# Use --force only to deliberately redo everything.
rebveal run --config "$STUDY" --sample-index "$IDX"

echo "=== array task $IDX done $(date) ==="
