# SLURM examples

Templates for running a cohort as a SLURM array, one sample per task.

| File | Use |
|---|---|
| **`study_cohort.yaml`** | annotated cohort config. Start here |
| **`run_cohort.sbatch`** | array job that runs one sample of that config per task |
| `rebveal_preflight.sh` | optional: a shell function that fails a job when the installed rebveal isn't the version you ask for |
| `ebv_run_star_rescue.sh`, `ebv_percell.sh`, `rescue_to_rebveal.py` | legacy. An older molecule-table chain that predates `rebveal run`. See [the last section](#legacy-the-molecule-table-chain) |

## Steps

```bash
cp examples/slurm/study_cohort.yaml study.yaml
cp examples/slurm/run_cohort.sbatch .
```

1. Edit `study.yaml`: the paths, the samples, and `library_prep` (the template ships
   `library_prep: none`, for standard 10x libraries).
2. Submit. `run_cohort.sbatch` needs no editing; everything site-specific comes from
   environment variables and the `sbatch` command line:

```bash
STUDY=study.yaml REBVEAL_CONDA_ENV=rebveal \
  sbatch --array=0-11%4 --account=myacct --partition=general run_cohort.sbatch
```

| Variable | Meaning |
|---|---|
| `STUDY` | the cohort config. Default: `study_cohort.yaml` in the submit directory |
| `REBVEAL_CONDA_ENV` | a conda environment name or prefix to `conda activate` |
| `REBVEAL_ACTIVATE` | a venv `activate` script to source |
| `REBVEAL_MODULES` | environment modules to load, for example `"STAR/2.7.11b samtools/1.19"`. Names are site-specific |
| `TASK_ID` | 0-based sample index, for running the script outside `sbatch --array` |

Set none of the 3 environment variables if `rebveal`, `STAR` and `samtools` are already on
`PATH` when the job starts. The script stops at once if any of the 3 tools is missing.

- `--array=0-(N-1)` for N samples. `%4` runs at most 4 tasks at a time.
- Account and partition are scheduler options: pass `--account` and `--partition`, or
  export `SBATCH_ACCOUNT` and `SBATCH_PARTITION`.
- The `#SBATCH` lines in the script ask for 16 cores, 192 GB and 36 hours, sized for
  libraries of about 1e9 read pairs. Override them on the command line
  (`--mem=128G --time=24:00:00`) for smaller libraries.

The script runs `rebveal --version` and `rebveal selftest` first, so a broken environment
fails in seconds.

Every config key is explained in [docs/pipeline.md](../../docs/pipeline.md).

## Why an array

`rebveal run --config study.yaml` needs no scheduler, and it processes `samples` one after
another. One library of about 1e9 read pairs takes 18.5 to 28.5 h (see
[Resources](#resources)), so 12 of them in one job would take 9 to 14 days. Each such
sample wants 16 cores and 128 GB or more of memory, so running them in parallel inside one
job doesn't help. The array gives each sample its own job:

```bash
rebveal run --config "$STUDY" --sample-index "$SLURM_ARRAY_TASK_ID"
```

- `--sample-index` is 0-based. An index past the end of `samples:` is an error, so a wrong
  `--array` range fails instead of skipping samples.
- Each task writes to `<output_dir>/<sample name>/`. Tasks never share files.
- Splitting changes no call. FDR correction is applied within each sample either way.

## Resources

Measured on 10x 5' v3 libraries of about 1e9 read pairs at 16 threads:

| Stage | Wall time |
|---|---|
| extract | about 4.5 h |
| mapping | about 3 h |
| STARsolo counting | about 1 h |
| coordinate sort | 10 to 20 h |

That's 18.5 to 28.5 h per sample, and the template asks for 36 h. The sort dominates.
A 12-hour limit dies mid-sort.

- **Memory.** STAR needs about 32 GB to load a GRCh38 index at all (the loaded genome is
  about 30 GB); that's the floor for any library. rebveal caps the sort at 45% of the
  job's memory (24 GB minimum). For libraries of this size 64 GB is tight, 128 GB works,
  and the template asks for 192 GB.
- **Threads and sort memory** are read from the job's own allocation. `--cpus-per-task`
  and `--mem` are the only knobs you need.
- **Scratch.** Each task writes 400+ GB of temporary sort files under `$TMPDIR` for a
  library that size. That's the reason for the `%4` throttle. Make sure `$TMPDIR` points
  at node-local scratch with room.

Smaller libraries need less of everything. Nothing smaller was benchmarked, so we can't
say how much less.

## Resuming

A task that hits its time limit can be resubmitted as is. Finished stages are skipped, so
it resumes where it stopped. Use `--force` only to redo everything, for example after
changing the index or the chemistry settings.

## Pinning the version in a job

```bash
source examples/slurm/rebveal_preflight.sh
rebveal_require_version 1.17.4      # fails the job unless exactly this version is installed
```

`REBVEAL_SKIP_VERSION_CHECK=1` bypasses the check. After a run, `rebveal verify <results>`
reports the version that produced it.

## Collecting results

There's no cohort-level merge command. Each sample directory holds its own
`ebv_positive_cells.csv`, `summary.json` and `rebveal_diagnostics.json`:

```python
import glob
import pandas as pd

calls = pd.concat(pd.read_csv(f, comment="#")
                  for f in glob.glob("/path/to/results/mycohort/*/ebv_positive_cells.csv"))
```

## Legacy: the molecule-table chain

`ebv_run_star_rescue.sh`, `ebv_percell.sh` and `rescue_to_rebveal.py` are an older route to
the same count file. They predate `rebveal run`, and **you don't need them**. Use
`run_cohort.sbatch` for calls.

They stay in the repository because the smoke tests exercise `rescue_to_rebveal.py` as a
format adapter, and because the chain is useful if you already hold `ebv_only.bam` files
from another STARsolo run.

| Script | What it does |
|---|---|
| `ebv_run_star_rescue.sh` | array job: STARsolo against a combined host + EBV index, keeping `ebv_only.bam` and the small EBV outputs |
| `ebv_percell.sh` | array job: one row per barcode, UMI and contig from each `ebv_only.bam`, with read support |
| `rescue_to_rebveal.py` | converts those molecule tables into the count file `rebveal call` reads |

All 3 take their paths from environment variables or arguments; the header of each script
lists them. The 2 job scripts share a manifest, `REBVEAL_MANIFEST`: tab-separated, no
header, one sample per line, and array task N runs line N (1-based, unlike
`run_cohort.sbatch`).

```
<sample> <TAB> <cDNA (R2) FASTQs> <TAB> <barcode (R1) FASTQs>
```

Several lanes go in one field, comma-separated, in the same order in both columns.

```bash
REBVEAL_MANIFEST=manifest.tsv REBVEAL_STAR_INDEX=/path/to/refs/GRCh38-EBV1complete \
REBVEAL_WHITELIST=/path/to/3M-5pgex-jan-2023.txt REBVEAL_OUT=/path/to/results \
  sbatch --array=1-12 --account=myacct --partition=general ebv_run_star_rescue.sh

REBVEAL_MANIFEST=manifest.tsv REBVEAL_OUT=/path/to/results \
  sbatch --array=1-12 --account=myacct --partition=general ebv_percell.sh

python examples/slurm/rescue_to_rebveal.py \
  --molecule-dir /path/to/results/molecules --out /path/to/results/rebveal_cell_genes.pkl
```

Limits of this chain: gene assignment uses each molecule's leftmost position and strand,
so it's less exact than the CIGAR-aware counting in `rebveal run`, and it has no handling
for reads that multimap between the ends of V01555.2 and `V01555_TRJUNC`.
