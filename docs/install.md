# Installation

Every supported way to install rebveal, and the external tools it needs. For the shortest
path, follow [getting_started.md](getting_started.md) instead.

## Requirements

- Python 3.9 to 3.12. CI runs all 4 on Linux.
- For alignment: [STAR](https://github.com/alexdobin/STAR) 2.7.11b or newer and
  [samtools](http://www.htslib.org/) 1.17 or newer on `PATH`. pip can't install them.
  An older version of either gets a warning at the start of a run and isn't refused.
- Optional: `pigz`, for faster FASTQ handling in the extract stage.
- [Cell Ranger](https://www.10xgenomics.com/support/software/cell-ranger) output for each
  sample. rebveal never runs Cell Ranger. It reads the filtered matrix Cell Ranger wrote.

## Platforms

Alignment is supported on Linux x86-64. Run real data there: a GRCh38 index needs more
memory than a laptop has.

On macOS the install, `rebveal selftest`, `make smoke` and `rebveal call` all work.

On Apple Silicon the native Homebrew STAR (arm64 `rna-star` 2.7.11b) fails at alignment.
`rebveal build-index` finishes, then `rebveal run` or `rebveal align` stops while STAR
loads the genome:

```
Transcriptome.cpp:18:Transcriptome: exiting because of *INPUT FILE* error: could not open input file /geneInfo.tab
Error: STARsolo alignment failed (exit 109). Command: STAR --genomeDir ...
Hint: the Homebrew arm64 STAR build cannot load annotated indexes; use an x86_64 STAR, see docs/install.md
```

The first line is in STAR's `Log.out`; rebveal prints the other two. The file is there,
in the index directory; the path in the message has lost its directory. The preflight
doesn't catch this, because the binary starts and reports its version normally.

The fix is an x86_64 STAR, which runs under Rosetta. conda can install one next to
whatever environment you already have:

```bash
softwareupdate --install-rosetta --agree-to-license     # once, if Rosetta isn't installed yet
CONDA_SUBDIR=osx-64 conda create -y -p ./star-x64 -c conda-forge -c bioconda star=2.7.11b
export PATH="$PWD/star-x64/bin:$PATH"                   # put it ahead of the Homebrew STAR
STAR --version                                          # 2.7.11b
```

That's enough for the small alignment smoke test
([`examples/smoke/README.md`](../examples/smoke/README.md#macos)). Real data still belongs
on Linux.

## Before the repository is public

Every command below assumes a public repository. If `git clone` or `pip install` answers
`404` or "repository not found", it isn't public yet: you need a collaborator invite, and
the SSH form of the URL (`git@github.com:ycourtney/rebveal.git`) with a key registered on
your GitHub account.

## Route 1: conda, from a clone (recommended)

`environment.yml` provides Python, STAR, samtools and the Python dependencies, then
installs rebveal from the current directory in editable mode.

```bash
git clone https://github.com/ycourtney/rebveal.git
cd rebveal
conda env create -f environment.yml                    # run from the repository root
conda activate rebveal
rebveal --version                                      # rebveal, version 1.17.4 (or newer)
```

The environment uses conda-forge and bioconda only.

## Route 2: pip, from a clone

Use this when STAR and samtools come from somewhere else, such as cluster modules.

```bash
git clone https://github.com/ycourtney/rebveal.git
cd rebveal
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"                                # [dev] adds pytest for the tests and smoke test
rebveal --version
```

## Route 3: pip, without a clone

Enough to run the pipeline. You won't have the `Makefile`, the examples, or the SLURM templates.

```bash
pip install rebveal                                        # latest release, from PyPI
pip install "git+https://github.com/ycourtney/rebveal.git"  # or the current main branch
```

## Route 4: exact reproduction with uv

`uv.lock` pins the full dependency graph the test suite was last run against.

```bash
uv sync --frozen          # installs exactly what uv.lock pins; fails if the lock is stale
uv run pytest tests/
```

The lock targets Python 3.11 and newer.

## External tools

With conda (if you didn't use `environment.yml`):

```bash
conda install -c conda-forge -c bioconda star samtools pigz
```

With environment modules, load specific versions and check that they run on a compute node:

```bash
module load STAR/2.7.11b samtools/1.19     # example names; yours will differ
STAR --version && samtools --version | head -1
```

A module can put a tool on `PATH` while a shared library it needs is missing on some
nodes. `rebveal run` executes both tools in its preflight for this reason.

## On an HPC cluster

**Check your Python first.** Many clusters default `python3` to a version older than 3.9.
Installing under it tends to fail on a dependency with a misleading message:

```
ERROR: Could not find a version that satisfies the requirement scikit-learn>=1.1
```

That means the interpreter is too old. Load a newer Python, or use the conda environment.

**Build the environment on the OS image the jobs run on.** If login nodes and compute nodes
(or two partitions) run different OS releases, a compiled package such as numpy can install
cleanly on one and fail to import on the other. The symptom is a preflight error:

```
Python module 'numpy' is installed but cannot be imported on this node (...)
```

Rebuild the environment from an interactive job on a matching compute node. If your site
offers a job constraint for the OS image, use the same one for the build and for the run.

## Verify

```bash
rebveal selftest                 # a few seconds, no data; exits non-zero on any failure
```

`selftest` checks that this install can call cells: every packaged reference file is
present, every panel gene resolves against every packaged reference build, each build's
contigs resolve back to that build, the primer panels parse, and the splice catalogs are
well formed. The `v2`, `v2.2` and `latency16` primer panels aren't part of the public
package, so `selftest` lists them as `not installed (optional)` and still passes. They're
needed only for `library_prep: v2`, `v2.2` or `latency16`, and are available from the
author on request ([how to install them](pipeline.md#primer-panel-files)). None of those
failures is visible from a run that exits 0, which is why they have their own command.

From a clone:

```bash
make smoke                       # 2 to 5 minutes: the test suite, selftest, 4 synthetic end-to-end checks
make smoke-quick                 # the same without the test suite, a few seconds
python -m pytest tests -q        # the test suite alone, about 1,800 tests
```

`make smoke` needs pytest (`pip install -e ".[dev]"`). It runs without `STAR` or `samtools`;
about 25 tests skip when they're missing. `make smoke-tier1 HOST_FA=chr14.fa.gz` is the tier
that runs STAR:
it builds a small index and runs `rebveal run` end to end. See
[`examples/smoke/README.md`](../examples/smoke/README.md).

## Upgrading

```bash
cd rebveal && git pull           # editable installs pick up the new code
rebveal --version
rebveal selftest
```

Results can change between versions. Read [`CHANGELOG.md`](../CHANGELOG.md) before
re-running a study on a new version, and keep one version within one analysis.
