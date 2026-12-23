# Benchmarks

**No reproducible real-data accuracy benchmark ships in this repository yet.** This page
says what the checks here establish, and gives the runtime and memory measurements we have.

## What the repository can show

| Check | What it establishes | How to run |
|---|---|---|
| Test suite (about 1,800 tests) | counting rules, reference resolution, config handling, statistics on synthetic data | `python -m pytest tests -q` |
| `rebveal selftest` | the install's reference files and gene panels are complete and consistent | `rebveal selftest` |
| Smoke tier 0 | the build, annotate and call stages run end to end on synthetic inputs | `make smoke` |
| Smoke tier 1 | `rebveal build-index` and `rebveal run` on a real STAR alignment of generated reads against a chr14 + EBV index, with exact assertions on the counts and calls | `make smoke-tier1 HOST_FA=chr14.fa.gz` |

These validate the software. None of them measures sensitivity or specificity on patient data.

Each run also measures its own false-positive behaviour: the caller counts how many non-B
cells its threshold flags and prints the result in the header of `ebv_positive_cells.csv`.
That is a per-run check, and it's only as good as the run's cell-type labels.

A public cohort you can run yourself is listed in
[`cohorts/younis/`](../cohorts/younis/README.md).

## Runtime and memory

No systematic benchmark. The measurements below are from deep 10x 5' v3 libraries (about
1e9 read pairs) at 16 threads on one Linux cluster, against the GRCh38 + EBV index:

| Stage | Wall time |
|---|---|
| extract | about 4.5 h |
| STAR mapping | about 3 h |
| STARsolo counting | about 1 h |
| coordinate sort | 10 to 20 h |

That's 18.5 to 28.5 h per sample. The sort dominates.

| Resource | Measured or required |
|---|---|
| Memory | about 32 GB to load a GRCh38 index at all (the loaded genome is about 30 GB): the floor for any library. On top of that the sort buffer, capped at 45% of the job's memory (24 GB minimum). For libraries of this size 64 GB is tight, 128 GB works, and the SLURM template asks for 192 GB |
| Scratch (`$TMPDIR`) | 400+ GB of temporary sort files per library of that size |
| Index on disk | 29 GB unpacked; about 60 GB free while `rebveal fetch-index` runs |

Smaller libraries need less of everything. Nothing smaller was benchmarked, so we can't
say how much less.

Install checks:

| Check | Time |
|---|---|
| `rebveal selftest` | a few seconds |
| `make smoke-quick` | a few seconds |
| `make smoke` | 2 to 5 minutes, most of it the test suite |
| `make smoke-tier1` | a few minutes for both frames; under 1 minute once the 2 small indexes are cached |
