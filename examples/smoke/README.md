# Smoke tests: is this install correct, and does it call cells?

Two tiers. Run Tier 0 as soon as you have the repository. Run Tier 1 before you trust a number.

```bash
make smoke                               # Tier 0: no aligner, no data, 2 to 5 min
make smoke-tier1 HOST_FA=chr14.fa.gz     # Tier 1: real STAR, a few minutes
```

Without `make`:

```bash
examples/smoke/tier0.sh
examples/smoke/tier1_run.sh --host-fa /path/to/chr14.fa.gz
```

To test the wheel a user would install:

```bash
make smoke-tier1-wheel HOST_FA=chr14.fa.gz   # builds the wheel, installs it in a new environment, runs Tier 1
```

It needs network access for pip. `examples/smoke/tier1_wheel.sh --help` lists the options.

The first two work from a bare checkout. `PYTHONPATH=src` is set for you, so the scripts test the
code in this directory whether or not you've run `pip install`.

| | Tier 0 | Tier 1 |
|---|---|---|
| needs | Python and the package's dependencies | `STAR`, `samtools`, hg38 chr14 |
| runs an aligner | no | yes |
| runs `rebveal build-index` | no | yes |
| runs `rebveal run` end to end | no | yes, on both shipped reference frames |
| time | 2 to 5 min (pytest is most of it) | 2 to 5 min, then under 1 min with the index cached |

---

## Tier 0: wiring (no STAR, no data)

| step | what it proves |
|---|---|
| `pytest` | the package's own contract |
| `rebveal selftest` | every packaged reference file is present, resolves from its own contigs, and carries the genes the latency and lytic panels score |
| `examples/bam_demo` | the BAM builder reads a BAM and emits a v2 pickle with **float** threshold keys |
| `examples/mini` | `build-counts` → `annotate-cells` → `call` run in sequence and agree on file paths |
| adapter round trip | a molecule table becomes a pickle `rebveal._pickle_compat` can load, with BART kept apart from the lytic gene on the opposite strand |
| adapter dry run | a fixed 460-read plan through the molecule-table adapter chain, exact counts, **no aligner** |

`make smoke-quick` runs the other 5 steps without pytest, in a few seconds.

Tier 0 needs neither `STAR` nor `samtools`. Without them, pytest skips the tests that need
a real binary (about 25) and runs the rest.

The `examples/mini` step writes its results to a temporary directory that is removed when
the script exits, so Tier 0 leaves `examples/mini/results/` alone. To keep them, set
`REBVEAL_SMOKE_OUT=/some/dir`.

Tier 0 never runs STAR, so a pass says the install is sound and says nothing about
alignment. That's Tier 1's job.

## Tier 1: the packaged pipeline on a real alignment

Tier 1 needs `STAR` and `samtools` on `PATH` and one file you supply, **hg38 chr14**:

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr14.fa.gz
make smoke-tier1 HOST_FA=chr14.fa.gz
```

For each reference frame it runs the commands you'd run on real data:

1. `tier1_fixture.py` writes a tiny 10x 5' library with a known answer: FASTQs, a barcode
   whitelist and a Cell Ranger-style `outs/filtered_feature_bc_matrix/`.
2. `rebveal build-index --fasta <EBV> --host-fasta chr14.fa` builds the combined index.
3. `rebveal run --config study.yaml` does extract → align → splice-scan → build →
   annotate → call.
4. `tier1_assert.py` checks the index, the alignment, the counts and the calls against
   the planted truth. Exact equality, no tolerances.

No sequencing data ships with rebveal. The reads are cut from the EBV FASTAs already in the
package plus your chr14, with no random numbers, so every machine generates the same
library.

### The two frames

| `--frame` | EBV contigs | who gets it |
|---|---|---|
| `nc007605` | `NC_007605.1` | `rebveal build-index --fasta NC_007605.fna` |
| `rescue` | `V01555.2`, `EBV_DEL`, `V01555_TRJUNC` | the index `rebveal fetch-index` downloads |

Both run by default. Options, as `make` variables or script flags:

| `make` variable | Script flag | Meaning |
|---|---|---|
| `HOST_FA=chr14.fa.gz` | `--host-fa` | hg38 chr14, gzipped or plain. Required |
| `FRAME=nc007605` or `FRAME=rescue` | `--frame` | run one frame |
| `WORK_DIR=/scratch/dir` | `--work-dir` | where the fixture, indexes and results go |
| `THREADS=8` | `--threads` | STAR threads |

### The library

205 cells, 25 of them B cells by marker genes, 180 T-like background.

| cells | planted | what has to come out |
|---|---|---|
| `POS1`, `POS2` | a latency program: EBNA1, EBNA3A, LMP1, LMP2A, BART (4 reads per molecule) | called `high` in `ebv_positive_cells.csv`, with exactly the planted molecules per gene |
| `WEAK` | 1 EBNA1 molecule, 1 read | counted, listed as `evidence_only`, never called |
| `EBERC` | 1 EBER1 molecule, 2 reads, a clean UMI | listed as `eber_candidate`: under the 2-molecule floor, so never tested and never called |
| `EBERTSO` | 1 EBER1 molecule, 2 reads, a UMI holding 10 bases of the template-switch oligo | listed as `evidence_only`: the UMI screen rejects its molecule |
| 20 negative B cells | no EBV | absent from the answer file |
| 180 background cells | no EBV | absent, and `t_cell_fp` is 0 |
| every cell | 2 host molecules cut from IGH | **0 reads on any EBV contig** |

Each read class is there for a reason:

- **IGH host reads.** chr14 carries IGH, and IGH reads are what mismap onto EBV when an
  index has no host sequence. A quiet chromosome would pass on a broken pipeline.
- **BART reads** sit antisense to the lytic genes BALF3/4/5. Counting them for BALF3 turns
  a latent cell into a lytic one, so the assertion is BART exact and BALF3/4/5 zero.
- **Junction-crossing BART reads** have to align as a splice (31 bp + 60 bp across a
  1 kb intron) and show up as canonical in `splice/splice_scanner.csv`.
- **LMP1 and LMP2A** in the `rescue` frame lie in the ends of V01555.2 that
  `V01555_TRJUNC` duplicates, so STAR reports them as multimappers. They still have to be
  counted once, under the right gene.
- **`EBV_DEL` and terminal-repeat fusion reads** (`rescue` only) have to land on their own
  contigs and be counted as `EBV_DEL_region` and `LMP2_TRfusion`.

### Two things the fixture has to respect

Both are properties of the builder.

**The library carries more than 200 uniquely mapped reads on strand-unambiguous exons.**
Below 200 the builder can't measure strandedness, leaves its strand filter off, and credits
a BART read to BALF3 as well. That's the designed behaviour for a library too thin to
judge. `tests/test_smoke_tier1.py` pins the fixture above that line.

**Junction reads are split 31/60.** The builder drops any read whose longest aligned block
is under 50 bp, so an even 45/46 split aligns perfectly and is never counted.

### When it fails

The driver prints which stage failed, then the tail of that stage's log and of STAR's
`Log.out`. Everything is kept in the work directory (default
`${TMPDIR:-/tmp}/rebveal-smoke-tier1`, about 2 GB with both indexes):

```
<work-dir>/<frame>/fixture/          the generated library and expected.json
<work-dir>/<frame>/index/            the STAR index (cached; delete to rebuild)
<work-dir>/<frame>/study.yaml        the config that was run
<work-dir>/<frame>/run.log           everything rebveal run printed
<work-dir>/<frame>/results/          a complete rebveal output directory
```

`results/ebv_positive_cells.csv` is a real answer file. It's a good first look at what the
tool writes.

### macOS

Alignment of real data is supported on Linux. For this small test, Apple Silicon needs one
workaround. With Homebrew's arm64 `rna-star` 2.7.11b the index builds, then the
alignment stops while STAR loads the genome, and Tier 1 fails with:

```
Transcriptome.cpp:18:Transcriptome: exiting because of *INPUT FILE* error: could not open input file /geneInfo.tab
Error: STARsolo alignment failed (exit 109). Command: STAR --genomeDir ...
Hint: the Homebrew arm64 STAR build cannot load annotated indexes; use an x86_64 STAR, see docs/install.md
=== TIER 1 FAILED ===
```

The x86_64 conda build runs under Rosetta:

```bash
CONDA_SUBDIR=osx-64 conda create -y -p ./star-x64 -c conda-forge -c bioconda star=2.7.11b
PATH="$PWD/star-x64/bin:$PATH" make smoke-tier1 HOST_FA=chr14.fa.gz
```

Linux needs nothing special. CI runs Tier 1 on Ubuntu with the distribution's `rna-star`.

## Files

| file | role |
|---|---|
| `tier0.sh` | Tier 0 driver |
| `tier1_run.sh` | Tier 1 driver: fixture → `rebveal build-index` → `rebveal run` → assertions, per frame |
| `tier1_fixture.py` | writes the library, whitelist, host matrix and `expected.json` |
| `tier1_assert.py` | the hard assertions for a Tier 1 run |
| `adapter_roundtrip.py` | Tier 0: four molecules through `examples/slurm/rescue_to_rebveal.py` |
| `adapter_dry_run.sh` | Tier 0: the adapter chain on a 460-read plan, no aligner |
| `dryrun_reads.py`, `dryrun_make_bam.py`, `dryrun_extract_molecules.py`, `dryrun_assert.py` | the dry run's read plan, BAM writer, molecule extract and assertions |

### What the adapter dry run is, and what it can't tell you

`examples/slurm/rescue_to_rebveal.py` converts a per-molecule table (from
`examples/slurm/ebv_percell.sh`) into rebveal's count pickle. The dry run writes a planned
set of alignments straight into a BAM and pushes them through that chain. It covers the
EBER and low-complexity masks, strand conversion, gene assignment, the 2-read floor and
the pickle contract.

Read placement there is written by the test, so it says nothing about an aligner. A real
STAR run places some of that plan differently: reads in the two ends of V01555.2 multimap
onto `V01555_TRJUNC`. `rebveal run` handles that (Tier 1 asserts it). The molecule-table
chain has no such handling, so treat it as a format adapter and use `rebveal run` for
calls.

## Tests

`tests/test_smoke_tier0.py`, `tests/test_smoke_adapter_dry_run.py` and the unit half of
`tests/test_smoke_tier1.py` run under plain `pytest`. The end-to-end half of
`test_smoke_tier1.py` runs when `STAR`, `samtools` and `REBVEAL_SMOKE_HOST_FA` are all
present, and skips with a reason otherwise.

CI (`.github/workflows/test.yml`) runs `make smoke` and `make smoke-tier1` on every push
and pull request.
