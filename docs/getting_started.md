# Getting started

One path from a fresh machine to EBV+ calls on your own 10x data. Follow it top to bottom.
Terms that may be new (EBVseq, emulsion, ambient, matrix-counted and so on) are defined in
the [glossary](#glossary) at the end.

The commands here were checked against rebveal 1.17.4. Behaviour that changed in 1.18.0 is marked where it applies.

## 1. What you need

### Platform

| Step | Linux x86-64 | macOS |
|---|---|---|
| Install, `rebveal selftest`, `make smoke`, `rebveal call` | yes | yes |
| Alignment (`rebveal run`, `rebveal align`, `build-index`) | yes | see below |

Run real data on Linux. Alignment is supported there and nowhere else: a GRCh38 index
needs more memory than a laptop has.

On Apple Silicon the native Homebrew STAR (arm64 `rna-star` 2.7.11b) fails at alignment.
The index builds, then the alignment stops while loading the genome:

```
Transcriptome.cpp:18:Transcriptome: exiting because of *INPUT FILE* error: could not open input file /geneInfo.tab
Error: STARsolo alignment failed (exit 109). Command: STAR --genomeDir ...
Hint: the Homebrew arm64 STAR build cannot load annotated indexes; use an x86_64 STAR, see docs/install.md
```

The first line is in STAR's `Log.out`; rebveal prints the other two. The preflight can't
catch this, because that STAR starts and reports its version normally. An x86_64 conda
STAR under Rosetta works, which is enough for the small alignment smoke test. The recipe
is in [install.md](install.md#platforms).

### Hardware

| What | Need | Source of the number |
|---|---|---|
| Index download | 27 GB (7 parts), 29 GB unpacked. **About 60 GB free at the peak**, 29 GB afterwards | Zenodo record 21926075; `rebveal fetch-index --help` |
| Memory per sample | 32 GB is the floor for any library. For a library of about 1e9 read pairs: 64 GB is tight, 128 GB works, and the SLURM template asks for 192 GB | `examples/slurm/run_cohort.sbatch` |
| Cores per sample | 16 in the template | same |
| Scratch (`$TMPDIR`) per sample | 400+ GB of sort bins for a library of about 1e9 read pairs | same |
| Wall time per sample | 18.5 to 28.5 h for a library of about 1e9 read pairs at 16 threads. The template asks for 36 h | same |
| Output disk per sample | about the size of the input FASTQs | the extracted reads, see below |
| Building your own index instead | about 32 GB RAM and an hour | notes in `rebveal._fetch_index` |

Where the memory goes: STAR needs about 32 GB to load a GRCh38 index at all (the loaded
genome is about 30 GB). That's the floor, however small the library. The rest is the BAM
sort buffer, which rebveal caps at 45% of whatever the job was given (24 GB minimum).

Every measured figure above comes from one kind of library: 10x 5' v3, about 1e9 read
pairs, 16 threads, on one Linux cluster. The stages took about 4.5 h (extract), 3 h
(mapping), 1 h (counting) and 10 to 20 h (coordinate sort).

A smaller library needs less memory, less scratch and less time. Nothing smaller was
benchmarked, so we can't tell you how much less.

Each sample's output directory keeps a second copy of its reads: the extracted FASTQs
`<name>_R1.fq.gz` and `<name>_cdna.fq.gz`, recompressed, about the size of the input. Step 8
says where they are and when you can delete them.

### Software

- Python 3.9 to 3.12 (CI runs all 4 on Linux)
- [STAR](https://github.com/alexdobin/STAR) 2.7.11b or newer
- [samtools](http://www.htslib.org/) 1.17 or newer. Older versions of either get a warning at the start of a run and aren't refused
- `pigz` (optional, speeds up the extract stage)
- [Cell Ranger](https://www.10xgenomics.com/support/software/cell-ranger): you run it yourself, rebveal never calls it

### Inputs, per sample

1. **Raw R1 and R2 FASTQs**, the same files you gave Cell Ranger. One R1 file and one R2
   file per sample. A Cell Ranger BAM can't replace them.
2. **Cell Ranger `outs/`** from `cellranger count` or `cellranger multi` on those FASTQs.
   rebveal reads one thing from it: the filtered matrix (`filtered_feature_bc_matrix/`),
   which says which barcodes are cells and how deeply each was sequenced. It never opens
   `possorted_genome_bam.bam`, so you can delete Cell Ranger's BAMs as far as rebveal is
   concerned.
3. **The 10x barcode whitelist** for your chemistry (one file for the whole study).

If a sample was sequenced on several lanes, concatenate them first. gzip files join safely
with `cat`; keep R1 and R2 in the same order:

```bash
cat S1_L001_R1_001.fastq.gz S1_L002_R1_001.fastq.gz > S1_R1.fastq.gz
cat S1_L001_R2_001.fastq.gz S1_L002_R2_001.fastq.gz > S1_R2.fastq.gz
```

### The whitelist

It ships inside Cell Ranger:

```bash
ls /path/to/cellranger-X.Y.Z/lib/python/cellranger/barcodes/
```

| Chemistry | UMI | File (as named by 10x) |
|---|---|---|
| 5' v2 | 10 nt | `737K-august-2016.txt` |
| 5' v3 (GEM-X) | 12 nt | `3M-5pgex-jan-2023.txt.gz` |
| 3' v2 | 10 nt | `737K-august-2016.txt` |
| 3' v3 / v3.1 | 12 nt | `3M-february-2018.txt.gz` |

File names vary a little between Cell Ranger versions (some add a `_TRU` suffix), so check
the directory listing. rebveal doesn't know these names. It hands whatever path you give to
STAR as `--soloCBwhitelist`.

STAR reads the whitelist as plain text. Unpack a `.gz` copy somewhere you can write:

```bash
gunzip -c .../barcodes/3M-5pgex-jan-2023.txt.gz > /data/refs/3M-5pgex-jan-2023.txt
```

A whitelist from the wrong chemistry gives a run that finishes with almost no barcodes matched.

## 2. Install

```bash
git clone https://github.com/ycourtney/rebveal.git    # or: git clone git@github.com:ycourtney/rebveal.git
cd rebveal
conda env create -f environment.yml                   # Python, STAR, samtools, and rebveal itself
conda activate rebveal
pip install -e ".[dev]"                               # adds pytest, which the smoke test needs
rebveal --version                                     # rebveal, version 1.17.4 (or newer)
```

If the clone answers 404 or "repository not found", the repository isn't public yet and
you need a collaborator invite. See [install.md](install.md).

No conda? Any Python 3.9+ environment works, as long as `STAR` and `samtools` are on `PATH`
(for example from your cluster's modules). Details, `uv`, and install-without-clone are in
[install.md](install.md).

**On a cluster, build the environment on the same OS image the jobs run on.** A numpy
compiled on one image can fail to import on another. rebveal's preflight catches this
before alignment starts, and the fix is to rebuild the environment on a matching node.

## 3. Verify

```bash
rebveal selftest     # a few seconds, no data
make smoke           # 2 to 5 minutes, runs no aligner, no data
```

`selftest` checks that every packaged reference file is present and that the gene panels
resolve against each reference build. It ends with `selftest PASSED` and exits non-zero otherwise.

`make smoke` has 6 steps: the test suite (over 2,100 tests, most of the runtime),
`rebveal selftest`, and 4 synthetic end-to-end checks. It ends with `=== TIER 0 PASSED ===`.
No step needs `STAR` or `samtools`; without them, about 25 tests skip. `make smoke-quick`
runs the other 5 steps without the test suite, in a few seconds.

Then the check that runs STAR. It builds a small chr14 + EBV index with
`rebveal build-index`, runs `rebveal run` on a generated 10x library with a known answer,
and compares the calls, for both packaged reference frames (a few minutes, about 2 GB of
scratch):

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr14.fa.gz
make smoke-tier1 HOST_FA=chr14.fa.gz
```

Options: `FRAME=nc007605` or `FRAME=rescue` to run one frame, `WORK_DIR=/scratch/dir`,
`THREADS=8`. Details are in [`examples/smoke/README.md`](../examples/smoke/README.md).

## 4. Get the index

rebveal aligns against a **combined human + EBV** STAR index. Use one EBV coordinate frame
per index, and keep one index for a whole study.

### Download it (recommended)

```bash
rebveal fetch-index --out /data/refs
```

This downloads `GRCh38-EBV1complete` from Zenodo
([10.5281/zenodo.21926075](https://doi.org/10.5281/zenodo.21926075)), checks every part
against Zenodo's own md5, unpacks it, and verifies every unpacked file against the manifest
inside the archive. Progress is printed as it goes.

Disk: the download needs about 60 GB free at the peak (27 GB of downloaded parts plus the
29 GB index). The parts are deleted once the index has verified, which leaves 29 GB.
`--keep-archive` keeps them.

The command checks free space under `--out` before it downloads anything. It stops if
there's less than the bytes still to download plus the unpacked index (estimated at 1.1
times the archive, so about 57 GB on a fresh start). `--skip-space-check` turns that stop
into a warning. Use it only when you know the index fits.

It's safe to re-run after an interruption. Verified parts are skipped, a half-downloaded
part resumes where it stopped, and a finished index is left alone. A connection that keeps
dropping ends with `download incomplete (X GB of Y GB)`; the bytes already transferred are
kept, so run the same command again.

The last lines print the index path. That path is what goes in `star_index:` (or
`rebveal align --star-index`).

What you get, at `/data/refs/GRCh38-EBV1complete`:

- GRCh38 with UCSC `chr` names
- EBV in the **V01555.2** frame (B95-8, type 1), plus two extra contigs: `EBV_DEL` (the
  11,831 bp that B95-8 lacks, which carries much of the BART locus) and `V01555_TRJUNC`
  (the terminal-repeat junction of the circular episome)
- built with `--sjdbOverhang 149`, which suits reads of 150 nt or shorter

### Build it yourself

Do this when you need the **NC_007605** frame, a different host build, or reads longer than
150 nt. `library_prep: twist` requires an NC_007605 index, so it needs this route.

```bash
# run this with the rebveal environment active, so python3 is the one that has rebveal
EBV_FA=$(python3 -c "import rebveal, pathlib; print(pathlib.Path(rebveal.__file__).parent / 'reference/NC_007605.fna')")

rebveal build-index \
  --fasta         "$EBV_FA" \
  --host-fasta    /path/to/GRCh38/genome.fa \
  --host-gtf      /path/to/GRCh38/genes.gtf \
  --sjdb-overhang 149 \
  --threads       16 \
  --out           /data/refs/GRCh38_NC007605
```

Always pass `--host-fasta`. Without it STAR builds an EBV-only index, human reads get
forced onto the viral genome, and EBV calls inflate. The traps are listed in
[build_index.md](build_index.md).

## 5. Write `study.yaml`

The common case: standard 10x 5' gene expression libraries, no EBV enrichment.

Before you write it, check what kind of library you have. A B-cell-sorted library, a
library with a capture primer spiked in, a 28 bp R1 and 3' chemistry each change what the
calls mean, and rebveal can't detect all of them. The list is short:
[Know your library](interpreting_results.md#know-your-library).

```yaml
# Where results go. `rebveal run --sample NAME` writes to <output_dir>/<NAME>/.
output_dir: /data/ebv/results/my_study

# Combined human + EBV STAR index (step 4).
star_index: /data/refs/GRCh38-EBV1complete

# 10x barcode whitelist for this chemistry, plain text (step 1).
whitelist: /data/refs/3M-5pgex-jan-2023.txt

# REQUIRED, no default. How the library was made:
#   none       standard 10x, no EBV enrichment
#   v1         primer-enriched, the published 23-primer EBVseq pool
#   v2 | v2.2 | latency16   primer-enriched, later EBVseq pools. These need panel
#              files that aren't in the public package (see "Variation:
#              primer-enriched (EBVseq) libraries" below)
#   twist      hybridisation capture (provisional)
library_prep: none

# EBER1/EBER2 handling. Default: include for library_prep none, exclude for every
# enriched prep. Read "EBER" in docs/interpreting_results.md before overriding.
# eber_policy: exclude

# With eber_policy include, B cells holding EBER below the 2-molecule calling floor
# are marked call == eber_candidate in the answer file. They're unconfirmed and never
# counted as EBV+. Default true; false writes them as evidence_only.
# pipeline:
#   eber_candidates: true

samples:
  - name: S1                                   # also names the output subdirectory
    r1: /data/fastq/S1_R1.fastq.gz             # raw sequencer FASTQs
    r2: /data/fastq/S1_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1/outs   # the directory that holds filtered_feature_bc_matrix/
  - name: S2
    r1: /data/fastq/S2_R1.fastq.gz
    r2: /data/fastq/S2_R2.fastq.gz
    cellranger_dir: /data/cellranger/S2/outs

# Optional: your own cell types, see "Your own cell-type labels" below.
# metadata: /data/ebv/celltypes.csv

pipeline:
  fdr_t3: 0.01     # FDR cutoff for a call (default 0.01)
```

Notes on the keys:

- `cellranger_dir` is the `outs/` directory itself, the one that holds
  `filtered_feature_bc_matrix/`. Nothing else in it is read. For `cellranger multi`, give
  the run's `outs/` and name the sample exactly as it appears under `per_sample_outs/`.
- UMI length is read from R1 per sample when R1 is long enough to show the chemistry.
  A short R1 (26 or 28 nt) can't show it, and rebveal then assumes 12. **For a v2 chemistry
  (10 nt UMI) sequenced with a short R1, set `umi_len: 10`** on the sample or at the top level.
- Threads and sort memory size themselves from the job's allocation. You don't need to set them.

### Variation: 10x 3' libraries

Supported since 1.17.2 through `solo_strand`. The default, `auto`, reads the chemistry from
R1 and picks `Forward` for 3' and `Reverse` for 5'.

`auto` can only see the chemistry when R1 is longer than 28 nt. **A 3' library with a 28 nt
R1 must be set by hand**, or every read is counted against the opposite strand and nothing errors:

```yaml
solo_strand: Forward        # whole study, or per sample: - {name: S1, solo_strand: Forward, ...}
```

Use the 3' whitelist too. After the build, rebveal warns if a library's EBV reads sit on the
strand the other setting expects.

3' support is tested on synthetic reads. One real 3' library has run end to end and it
carried no EBV reads, so 3' calls haven't been checked against a known positive.

### Variation: primer-enriched (EBVseq) libraries

`library_prep: none`, `v1` and `twist` work out of the box. `v2`, `v2.2` and `latency16`
need primer-panel files that aren't distributed with the public package. They're available
from the author on request. Once you have them, tell rebveal where they are in 1 of 2 ways:

```bash
export REBVEAL_PANEL_DIR=/data/refs/ebvseq_panels      # for every run in this shell
```

```yaml
panel_dir: /data/refs/ebvseq_panels                    # or per study, in study.yaml
```

The directory uses the packaged layout:

```text
/data/refs/ebvseq_panels/
├── v2.yaml                    # panels in V01555.2 coordinates
├── latency16.yaml
└── nc007605/
    ├── v2.yaml                # panels in NC_007605 coordinates
    └── v2.2_physical.yaml     # the file behind the name `v2.2`
```

`rebveal selftest` lists each of these panels as checked, or as
`not installed (optional)`. Without the files, a config that names one of those preps
stops at load, before any alignment (the message is in the troubleshooting table).

`library_prep` is a top-level key, so **one config is one prep**. A standard library and an
enriched library can't share a `study.yaml`, even when they come from the same cells. The
per-sample keys `donor:` and `library:` only label an entry. They don't change how it's
counted.

That leaves 3 supported arrangements.

**A. You have both libraries from the same emulsion.** Write 2 configs and run each. Give
the sample the same `name` in both.

`study_gex.yaml`, the standard library:

```yaml
output_dir: /data/ebv/results/gex
star_index: /data/refs/GRCh38-EBV1complete
whitelist: /data/refs/3M-5pgex-jan-2023.txt
library_prep: none
samples:
  - name: S1
    r1: /data/fastq/S1_GEX_R1.fastq.gz
    r2: /data/fastq/S1_GEX_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1_GEX/outs
```

> **`library_prep: none` here is right only if that library's cDNA never saw the primers.**
> It is right for hyb capture, where the capture is taken from the finished library, so the
> standard library is unprimed. It is wrong for a primer-spiked EBVseq build, where the
> spike happens before the size split and both fractions carry primer product. There, the
> standard library declares the pool that was in the tube plus `library: gex`, as in C
> below. Declaring `none` for a spiked library defaults `eber_policy` to `include` on a
> library that carries the EBER amplicon, which calls cells on an artifact.

`study_enriched.yaml`, the enriched library:

```yaml
output_dir: /data/ebv/results/enriched
star_index: /data/refs/GRCh38-EBV1complete
whitelist: /data/refs/3M-5pgex-jan-2023.txt
library_prep: v2.2          # v1 | v2 | v2.2 | latency16, whichever pool was in the tube
panel_dir: /data/refs/ebvseq_panels   # v2, v2.2 and latency16 only; not needed for v1
gex_absent_ack: true        # "the standard library isn't in this file, and I know"
samples:
  - name: S1
    r1: /data/fastq/S1_EBV_R1.fastq.gz
    r2: /data/fastq/S1_EBV_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1_EBV/outs
    paired_cellranger_dir: /data/cellranger/S1_GEX/outs   # the standard library, same emulsion
```

```bash
rebveal run --config study_gex.yaml      --sample S1
rebveal run --config study_enriched.yaml --sample S1
```

- `paired_cellranger_dir` is what makes the enriched run trustworthy. An enriched library
  has too little host RNA for Cell Ranger to call its cells well, so rebveal takes the cell
  list from the standard library's run instead.
- A `metadata:` table is checked against that same paired cell list, so labels exported
  from the standard library's object work for the enriched config as they are.
- You get 2 result sets. Report them separately, and don't compare their rates: see
  [interpreting_results.md](interpreting_results.md#enriched-and-standard-libraries-arent-rate-comparable).
- `rebveal merge --arm gex=/data/ebv/results/gex --arm eber=/data/ebv/results/enriched --out-dir /data/ebv/results/merged`
  pools the molecules of the 2 runs per sample (it matches samples by `name`, and the arm
  names it accepts are `gex`, `eber` and `twist_cdna`). The merge is newer than the rest
  of the pipeline and this walkthrough stops before it. See `rebveal merge --help`.

**B. Only the enriched library exists.** One config, with the acknowledgement and no pair:

```yaml
output_dir: /data/ebv/results/enriched_only
star_index: /data/refs/GRCh38-EBV1complete
whitelist: /data/refs/3M-5pgex-jan-2023.txt
library_prep: v2.2
gex_absent_ack: true
samples:
  - name: S1
    r1: /data/fastq/S1_EBV_R1.fastq.gz
    r2: /data/fastq/S1_EBV_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1_EBV/outs
```

**C. Only the primer-spiked standard library exists.** A spike added before the size split
leaves you a whole-transcriptome library whose cDNA carries primer product. It is your GEX
channel, so there is no acknowledgement and nothing to pair. `library_prep` names the pool
that was in the tube, and `library: gex` tells the check what the channel is:

```yaml
output_dir: /data/ebv/results/gex_spiked
star_index: /data/refs/GRCh38-EBV1complete
whitelist: /data/refs/3M-5pgex-jan-2023.txt
library_prep: v2.2          # the primers WERE in the cDNA
panel_dir: /data/refs/ebvseq_panels
samples:
  - name: S1
    r1: /data/fastq/S1_GEX_R1.fastq.gz
    r2: /data/fastq/S1_GEX_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1_GEX/outs
    library: gex            # this entry is the standard channel
```

- Without `library: gex` this config stops, because `library_prep` outranks the file name:
  a sample called `S1_GEX` still resolves to an enrichment kind. That is the check doing its
  job, and the one-line fix is the label.
- `library: gex` is a label for that check alone. It changes no panel, no counting
  substrate and no EBER policy. **Never put it on a genuinely enriched library** to get past
  the check: that is the silent failure the check exists to catch.
- `eber_policy` stays at `exclude`, as it does for every primer prep. The spiked standard
  library carries the EBER amplicon too, so its EBER reads are not per-cell evidence.
- When you later build the enriched fraction, move to A and pool with `rebveal merge`.

**What `gex_absent_ack: true` is, and what it costs.** Without it, a config that holds
only enriched libraries stops and tells you the standard libraries are missing. Setting it
is right in exactly 2 cases: the standard library is run in its own config (A), or it
doesn't exist (B). It is **not** the fix for C, where the standard library is present and
only needs labelling. It changes no number. The costs come from what's missing:

- In both cases the enriched run alone misses EBV molecules that only the standard
  library holds, so its calls are a lower bound.
- In case B there's no paired cell list. The denominator is then the enriched library's
  own cell calls, which undercount the cells in the emulsion. The rate per 10,000 B cells
  comes out too high, and real cells that weren't called feed the ambient model as if
  they were empty droplets. The preflight warns, `rebveal_diagnostics.json` marks the
  denominator `reliable: false`, and you should report that rate as an upper bound.

### Variation: your own cell-type labels

rebveal always runs a quick marker-based B / non-B pass. For anything you'll publish, pass
your own annotation (Azimuth, celltypist, SingleR, manual):

```yaml
metadata: /data/ebv/celltypes.csv
```

```csv
cell,celltype
S1_AAACCTGAGAAACCAT,B naive
S1_AAACCTGAGAAACGAG,CD4 T
S1_AAACCTGAGAAACGCC,Plasmablast
```

- Accepted cell ID forms:
  - `SAMPLE_BARCODE` or `SAMPLE_BARCODE-1` in a `cell` column
  - separate `sample` and `barcode` columns, with or without the `-1` suffix
  - bare `BARCODE` or `BARCODE-1`, only when the config lists exactly 1 sample. Running
    one sample of a larger config with `--sample` or `--sample-index` doesn't count
- No `cell` column? The IDs are then read from an unnamed first column, which is what R's
  `write.csv(obj@meta.data)` and pandas `to_csv()` write for row names. The log says so.
- `SAMPLE` must equal a sample `name` from `study.yaml`. One table can cover the whole
  cohort: a one-sample task ignores the other samples' rows.
- A file saved by Excel as "CSV UTF-8" (with a byte-order mark) is read correctly.
- Give either a label column (`celltype` or `broad_celltype`) or an explicit `is_b_cell`
  column of `TRUE`/`FALSE`. Standard labels are recognised (Azimuth PBMC names work).
  Cluster numbers are refused with an error that lists them.
- Keep one row per cell. A cell that appears twice with conflicting labels stops the run.
- Every cell you list is a cell. Barcodes you leave out are treated as empty droplets and
  feed the ambient model. So list all cells, B and non-B.

**Every row you list counts, including rows that aren't in this sample.** rebveal compares
each sample's rows with the barcodes Cell Ranger called for it (the paired standard
library's cells when the sample sets `paired_cellranger_dir`). Rows it can't find there are
never dropped: they stay cells of the sample, and the ones labelled B go into the B-cell
denominator. So a table that carries barcodes from another library, or cells you filtered
back in, changes the rate. What happens depends on how many rows match:

| Rows of the sample found among its Cell Ranger cells | What rebveal does |
|---|---|
| 90% or more | runs, says nothing |
| 50% to 90% | runs, logs a warning, and writes a `# CAVEAT:` line in `ebv_positive_cells.csv` saying the B-cell denominator may be too large |
| under 50% | stops before alignment. `pipeline: {metadata_allow_unmatched: true}` lets it run, with the same caveat |
| none | always stops: the IDs are spelt differently from the barcodes. The error prints examples from both sides |

The run also stops when a sample has no rows at all in the table, or when the table
labels no B cell.

### Variation: setting cells aside with `exclude`

Add an `exclude` column to that CSV. A row with `TRUE` (or `1`) is kept out of the B-cell
set, out of the non-B negative set, and out of the empty-droplet pool. Use it for doublets
or cells you can't place.

```csv
cell,celltype,exclude
S1_AAACCTGAGAAACCAT,B naive,FALSE
S1_AAACCTGAGAAAGTGG,B naive,TRUE
```

Excluded cells are never called and are counted in `summary.json` as `n_excluded_cells`.

## 6. Run one sample

```bash
rebveal run --config study.yaml --sample S1
```

rebveal first checks the config, the tools, the Python modules and every input path, and
lists all problems at once. Config keys that will have no effect (a misspelt key, a key at
the wrong level) get a warning with a suggestion. Then it runs extract, align, splice scan, build, annotate and
call. Results land in `<output_dir>/S1/`.

Without `--sample`, every sample in the file runs one after another in a single process.
That's fine for 2 small samples and too slow for a cohort.

`rebveal run` prints its own progress on stderr, each line prefixed `[rebveal run]`
(warnings as `[rebveal run] WARNING:`).

**Re-running is safe.** A stage whose output already exists and is intact is skipped, so a
job that died in the sort resumes at the sort. Each skipped stage says so:

```
[rebveal run] S1: extract: reusing existing output (use --force to redo)
[rebveal run] S1: align: reusing existing output (use --force to redo)
[rebveal run] splice-scan: reusing existing output (use --force to redo)
```

The flip side: after changing the index, whitelist, `solo_strand` or `umi_len`, old
alignment outputs are reused unless you pass `--force` or choose a new `output_dir`. If a
changed setting seems to have no effect, look for those lines.

## 7. Run a cohort as a SLURM array

Keep the whole cohort in one `study.yaml` and let the array pick one sample per task.
Templates are in [`examples/slurm/`](../examples/slurm/README.md).

```bash
cp examples/slurm/run_cohort.sbatch .
STUDY=study.yaml REBVEAL_CONDA_ENV=rebveal \
  sbatch --array=0-11%4 --account=myacct --partition=general run_cohort.sbatch
```

`--array` is `0-(N-1)` for N samples. The script needs no editing: the environment comes
from `REBVEAL_CONDA_ENV`, `REBVEAL_ACTIVATE` or `REBVEAL_MODULES`, and account and
partition go on the `sbatch` command line.

The line that does the work:

```bash
rebveal run --config "$STUDY" --sample-index "$SLURM_ARRAY_TASK_ID"
```

- `--sample-index` is 0-based. An index past the end of `samples:` is an error.
- Each task writes to its own `<output_dir>/<sample name>/`, so tasks never share files.
- Splitting changes no call: FDR correction is already per sample.
- Throttle the array (`%4` in the template). Each task writes hundreds of GB of temporary
  sort files under `$TMPDIR`.

To collect the per-sample answer files into one table afterwards:

```python
import glob, pandas as pd
calls = pd.concat(pd.read_csv(f, comment="#")
                  for f in glob.glob("/data/ebv/results/my_study/*/ebv_positive_cells.csv"))
```

## 8. Read the outputs

`rebveal run --sample S1` writes everything for that sample under `<output_dir>/S1/`:

```
<output_dir>/S1/
├── ebv_positive_cells.csv
├── summary.json
├── ...                        the other result files in the table below
├── splice/splice_scanner.csv
└── S1/                        the sample's working directory
    ├── S1_R1.fq.gz            extracted barcode + UMI reads
    ├── S1_cdna.fq.gz          extracted cDNA reads
    └── star/                  ebv_only.bam, the STARsolo matrix, STAR logs
```

So the working files of sample `S1` are at `<output_dir>/S1/S1/`. Run without `--sample`
and the result files land in `<output_dir>/` itself, with one working directory
`<output_dir>/<name>/` per sample.

Every file a run writes:

| File | What it is |
|---|---|
| **`ebv_positive_cells.csv`** | the answer file, start here |
| `summary.json` | counts, thresholds, settings and versions for the run |
| `rebveal_diagnostics.json` | denominator, detection power and warnings per sample |
| `positive_cells.csv` | full statistical detail for each called cell (the `call == "high"` rows of the answer file) |
| `latency_composition_high.csv`, `latency_composition_medium.csv` | a sensitivity screen that is separate from the calls. One row per cell, B and non-B, with at least 3 EBV UMIs and 2 or more distinct low-artifact latency genes (`high`) or exactly 1 (`medium`). **A row here is a call only if the cell is also in `positive_cells.csv`** |
| `latency_composition_per_sample.tsv` | that screen summed per sample: cells per tier among B and non-B cells, the `medium` count expected among B cells by chance (from the non-B rate), and what's left after subtracting it. Compare the B count with the non-B count before reading anything into the `medium` file |
| `rebveal_cell_genes.pkl` + `.reference.json` | per-cell EBV counts, and a record of the reference that produced them |
| `rebveal_metadata.csv`, `rebveal_ncount.csv` | the cell labels and host depths the caller used |
| `call_config.yaml` | the exact settings handed to the caller |
| `splice/splice_scanner.csv` | spliced EBV reads per cell |
| `v10_calibration.png` | histograms of the caller's p-values, a check that the test is calibrated. The `v10` in the name is historical (an internal version number of the statistical model) and says nothing about your run |
| `<name>/<name>_R1.fq.gz`, `<name>/<name>_cdna.fq.gz` | the extracted reads: barcode + UMI, and cDNA. See the note below |
| `<name>/star/ebv_only.bam` + `.bai` | the reads that aligned to EBV. STAR's full BAM is deleted once this subset exists |
| `<name>/star/Solo.out/` | STARsolo's count matrices (`GeneFull_ExonOverIntron/raw/` is the one rebveal reads) and barcode statistics |
| `<name>/star/Log.final.out`, `Log.out`, `Log.progress.out`, `SJ.out.tab`, `_STARgenome/` | STAR's own logs, junction table and run-time junction files |

**The extracted FASTQs are a second copy of your reads.** `<name>_cdna.fq.gz` holds every
cDNA read and `<name>_R1.fq.gz` every barcode and UMI, so together they're about as big
as the input FASTQs. For a cohort that doubles the read storage.

Only the align stage reads them. Once `<name>/star/ebv_only.bam` exists you can delete
both files and lose nothing a result depends on. One cost: if you later rerun `rebveal run`
on that output directory, the extract stage sees them missing and writes them again
(about 4.5 h for a library of 1e9 read pairs) before it skips the finished alignment.

### `ebv_positive_cells.csv`

Lines starting with `#` are a header. Read it. It states the headline count, the rate per
10,000 B cells, an evidence ladder (cells at 1, 2, 3, 5 and 10 or more EBV UMIs), this
run's own false-positive measurement on non-B cells, and every caveat that applies.

Then one row per candidate B cell (every B cell that carries any EBV molecule):

| Column | Meaning |
|---|---|
| `cell_id`, `sample`, `barcode` | which cell |
| `call` | `high`, `filtered`, `eber_candidate` or `evidence_only`. Only `high` is an EBV+ call. `eber_candidate` is an untested B cell holding EBER below the calling floor: unconfirmed and never counted. See [interpreting_results.md](interpreting_results.md#eber-candidates) |
| `latency_program` | rule-based label for called cells |
| `why` | the evidence behind the row, in words |
| `n_ebv_umi` | distinct EBV molecules (UMIs) in the cell, on any gene |
| `n_latency_umi` | distinct molecules on the latency gene panel. A molecule in exons shared by 2 genes (LMP2A and LMP2B) counts once, so this never exceeds `n_ebv_umi`. Filled for `call == "high"` and `call == "eber_candidate"` rows |
| `n_latency_loci` | how many latency loci have at least 1 molecule. The BART-region names (BART, RPMS1, A73, BARF0) are 1 locus, the EBNA-LP spellings are 1 locus, LMP2A and LMP2B are 2, and EBER1/EBER2 aren't counted |
| `fdr`, `tier` | the result of the calling test (blank when the cell wasn't called on it). `tier` is `T3` (passed the statistical test) or `splice` (carries a latency-diagnostic splice junction) |

The same definitions are printed in the file's own header.

**`call == "high"` is the set of EBV+ cells.** The other values are there so you can see
what was left out and why. Load it with `pd.read_csv(path, comment="#")`.

`positive_cells.csv` has a column named `confidence` that also takes the value `high`. It
means something else. A cell with `call == "high"` and `confidence == "medium"` is still an
EBV+ call. The rule is in
[interpreting_results.md](interpreting_results.md#call-and-confidence-are-different-columns).

### `summary.json`

Check these first:

- `n_b_cells`, `n_nonb_cells`, `n_empty_droplets`: the denominators, and how many barcodes fed the ambient model
- `per_sample_calls`, `per_sample_b_cells`
- `eber_policy`, `eber_policy_source` (`default`, `config` or `cli`), `eber_genes_dropped`
- `threshold_calibrated`: whether a match threshold was selected. `true` here doesn't mean a
  false-positive rate was measured.
- `ambient_null_measured`: `true` only when at least 1 non-B cell was tested at the chosen
  threshold and the dispersion was estimated from data. `ambient_null` holds the counts it
  rested on (`n_nonb_cells`, `n_nonb_tested`, `n_empty_droplets`, `dispersion_source`) and
  the `reasons` when it's `false`. A B-cell-pure library reports `false`, and the answer
  file then carries an `AMBIENT NULL ASSUMED, NOT MEASURED` warning under its counts.
- `calibration_nonb_tested`: how many non-B cells carried enough viral signal to be tested
- `read_floor`: `min_reads_per_umi`, `min_latency_umi`, `read_support_unit` (`fragment` is
  1 per read pair, `alignment` is a build before 1.18.0, `unknown` means no sidecar,
  `not_applicable` means matrix counts) and `count_substrate` (`bam`, `matrix`, or
  `unknown` when the library has no EBV molecule to tell from). The answer file states the
  same floor in a `# read floor:` line.
- `precision_filter`: whether the composition filter ran, and how many cells it removed
- `provenance`: rebveal version, git commit, seed and command line

`rebveal verify <output_dir>/<sample>` prints the version, reference and read floor behind a
result set, and exits non-zero for one that can't say. `--min-version 1.17.4` also fails anything
older.

### `rebveal_diagnostics.json`

- `samples.<name>.denominator`: how many cells, and where the cell list came from
- `samples.<name>.detection_floor`: whether this library could have detected EBV+ cells at all
- `warnings`: every number in the run that needs a caveat, in one list

Field-by-field guide: [diagnostics.md](diagnostics.md).

## 9. Before you interpret a number

Read [interpreting_results.md](interpreting_results.md). It's short. The 4 that matter most:

1. A sample with zero calls is **undetermined**, with an upper bound. Don't report it as EBV-negative.
2. Count molecules (UMIs). Read counts aren't evidence.
3. Decide `eber_policy` on purpose and state it in your methods.
4. Compare rates only between libraries made the same way and aligned to the same reference frame.

## 10. Troubleshooting

Each row is a failure rebveal detects, with the text you'll see.

| You see | Cause | Fix |
|---|---|---|
| `config must declare library_prep:` | the key is required and has no default | add `library_prep:` (step 5) |
| ``library_prep: 'v2.2' cannot run on this install. Primer panel 'v2.2' (file v2.2_physical.yaml) is not installed. It is not distributed with the public rebveal package; it is available from the author on request. ...`` | `library_prep: v2`, `v2.2` or `latency16` (or `build-pickle --panel` with one of those names) without the panel files | get the panel files from the author, then set `REBVEAL_PANEL_DIR=/path/to/panels` or add `panel_dir: /path/to/panels` to `study.yaml`. `none`, `v1` and `twist` need no extra files |
| `N donor(s) have an enriched library but no standard gene-expression (GEX) library in this config` | every entry resolved to an enrichment kind, because `library_prep` outranks the file name | if a listed library IS your gene expression library and reads as enriched only because its cDNA was primer-spiked, give that sample `library: gex` and leave `library_prep` alone (C in step 5). Otherwise run the standard libraries in their own config, and here set `gex_absent_ack: true` plus `paired_cellranger_dir` on each sample (A). No standard library at all: `gex_absent_ack: true` alone (B) |
| `preflight found N problem(s)` listing `has no filtered_feature_bc_matrix/ ...` | `cellranger_dir` points one level too high or too low | point it at the `outs/` directory itself |
| `is a cellranger multi run with N samples and none matches sample_name` | sample name differs from the one under `per_sample_outs/` | rename the sample, or point at that sample's `count/` directory |
| `STAR is not on PATH` / `is present (...) but fails to run` | module not loaded, or broken on this node | load or pin a working version |
| `Transcriptome.cpp:18:Transcriptome: exiting because of *INPUT FILE* error: could not open input file /geneInfo.tab`, then `STARsolo alignment failed (exit 109)` | on Apple Silicon: the native Homebrew STAR (arm64 `rna-star` 2.7.11b). The index built fine; the alignment dies loading it, and the preflight can't see it coming | use an x86_64 conda STAR under Rosetta ([recipe](../examples/smoke/README.md#macos)), or run on Linux. On Linux the same message usually means the index carries no annotation (it was built without a GTF): rebuild it with `rebveal build-index` |
| `Python module 'numpy' is installed but cannot be imported on this node` | the environment was built on a different OS image than the run node | rebuild the environment on a node that matches the compute nodes |
| `ERROR: Could not find a version that satisfies the requirement scikit-learn>=1.1` during install | Python is older than 3.9 (common for a cluster's default `python3`) | load a newer Python or use the conda environment |
| `fetch-index failed: ... download incomplete (X GB of Y GB); the connection kept closing early` | the connection dropped 5 times in a row | run the same command again; the bytes already transferred are kept |
| `fetch-index failed: ... md5 mismatch after download` | a part arrived corrupted. It has been deleted | run the same command again; only that part is downloaded again |
| `fetch-index failed: ... cannot be verified ...` | the Zenodo record or the archive carries no checksum for a file, so rebveal refuses it | run again later without `--record`; if it persists, open an issue |
| `fetch-index failed: ... has X GB free but about Y GB is needed` | not enough disk under `--out` | free up space (about 60 GB at the peak) or choose another `--out`. `--skip-space-check` overrides the stop |
| `Warning: index sjdbOverhang = X but cDNA reads are Y bp` | the index was built for shorter reads | fine to ignore for a first look; rebuild with `build-index --sjdb-overhang <read length - 1>` if splice sensitivity matters. A longer overhang than needed costs nothing |
| STAR `fatal error 102` or a `limitBAMsortRAM` message | the sort needs more memory | raise `--mem`, or set `bam_sorting_bins: 200` in `study.yaml` |
| ``star_index: `library_prep: twist` needs a STAR index whose EBV contig is NC_007605`` (preflight) | `library_prep: twist` with the downloaded V01555.2 index | build an NC_007605 index (step 4) |
| `star_index: ... has no PROVENANCE.json: index download did not finish` (preflight) | `fetch-index` was interrupted, so the index on disk may be truncated | run `rebveal fetch-index --out <dir>` again; it resumes |
| `ZERO primary reads survived the EBV contig filter` | the index's EBV contig isn't one rebveal knows, or the GTF is from another build | use a packaged frame, or set `gtf:` and `pipeline.ebv_contigs:` for your own |
| `[zero-EBV] S1: 0 reads on the EBV contig; STAR mapped ...` (warning) | the library aligned and no read hit EBV | nothing to fix. The sample is undetermined at this depth |
| `ZeroFromFailedAlignmentError` | STAR mapped nothing at all | check the FASTQs and the index, delete `<sample>/star/`, rerun |
| `eber_policy is set twice and the values differ` | `eber_policy` at the top level and `pipeline.eber_policy` disagree | keep one; the top level is where `rebveal run` reads it |
| `eber_policy is not set, and with library_prep: none it would default to 'include', but N sample(s) are not standard gene-expression libraries` | a sample declares `library: eber` (or `twist`, `ebvseq`, `enriched: true`) in a standard-prep config | set `eber_policy: exclude` or `include` at the top level |
| `... can't be used with a read-support floor` | the count file predates 1.18.0 or has no sidecar, and the run uses `min_reads_per_umi` above 1 or the `eber_candidate` tier | rebuild it with `rebveal run`, or see [read_support.md](read_support.md#count-files-built-before-1180) for the attestation when the BAM is gone |
| `was counted by rebveal before 1.18.0 ... nothing to recount from` | `rebveal run` found an old count file with no `ebv_only.bam` and no FASTQs | restore either, or call from the count file with `--read-support-attested single_record_per_pair` if the library has a 28 bp R1 |
| `pipeline.eber_candidates must be true or false` | the switch got another value | write `true` or `false` |
| `eber_policy is 'exclude' but EBER looks GENUINE per-cell signal` | `eber_policy: exclude` contradicts this library | set `eber_policy: include`, or `eber_policy_ack: true` to keep excluding on purpose. Rerun; finished stages are skipped |
| `aligned with --soloStrand Reverse, but its EBV reads measure sense` | a 3' library was aligned as 5' | set `solo_strand: Forward` and rerun with `--force` |
| `` `metadata:` file ... has no cell-type column `` or `label(s) rebveal does not recognise as a cell type` | the metadata CSV has no usable label column | add `is_b_cell` (`TRUE`/`FALSE`), or use standard cell-type names |
| `metadata table: no cell ID column (header: ...)` | no `cell` column, no `sample` + `barcode` pair, and no unnamed first column | name the ID column `cell` |
| `ambiguous cell IDs. Different IDs name the same (sample, barcode)` | 2 metadata rows collapse onto one cell once the `-1` suffix is removed, usually several libraries under one sample name | give each library its own sample `name` and prefix its cells with it |
| `N cell(s) appear on more than one row with different labels` | a cell is listed twice, B on one row and non-B on another | keep one row per cell |
| `0 of M cell IDs for sample 'S1' match ...` | the metadata IDs are spelt differently from this sample's barcodes | use an accepted ID form (step 5). The error prints examples from both sides |
| `N of M cell IDs for sample 'S1' match ... The other K would still be counted as cells of this sample` | fewer than half of the sample's rows are among its Cell Ranger cells: the table carries another library's barcodes, or the sample is enriched and its cells come from the paired run | give every ID its own sample prefix, or set `paired_cellranger_dir`. To run anyway: `pipeline: {metadata_allow_unmatched: true}`, and read the denominator caveat it writes |
| `no rows for sample 'S2' (rows name: S1)` | the table never names that sample. Also what you get for bare barcodes in a config with more than 1 sample | add the sample's cells, prefixed with its `name` |
| `the metadata table labels 0 B cells` | no row is a B cell: `is_b_cell` isn't `TRUE`/`FALSE`, or the labels name no B or plasma cell | fix the column; check the IDs carry this config's sample names |
| `pipeline.min_reads_per_umi: N cannot be applied with ...` | a read-support floor above 1 on a matrix-counted library (`v1`, `v2`, `v2.2`), which has no per-UMI read counts | set `min_reads_per_umi: 1`, or count from the BAM with `count_substrate: bam` |
| `config key '...' is ignored` or `is not a key rebveal reads` (warning) | a misspelt key, a key at the wrong level, or one that has no effect | fix the spelling or move the key; the message says where it's read |
| `STAR ... is older than the 2.7.11b rebveal is tested with` (warning; same for samtools 1.17) | an old aligner | it may work. Upgrade if you can |
| `sample index N is out of range` | the `--array` range doesn't match `samples:` | set the range to `0-(N-1)` |
| A changed setting has no effect, and the log says `reusing existing output (use --force to redo)` | stale stage outputs were reused | rerun with `--force`, or use a new `output_dir` |

Still stuck? Open an issue with the command, the full error text, and `rebveal --version`.

## Glossary

Terms the docs, the config and rebveal's own messages use.

| Term | Meaning |
|---|---|
| ambient | RNA floating free in the cell suspension, mostly from cells that broke open. Every droplet captures some, so a cell can carry EBV molecules it never made. rebveal's test asks whether a cell has more EBV than ambient explains |
| empty droplet | a barcode that has reads and isn't a cell: it's missing from Cell Ranger's filtered matrix (or from your `metadata:` table when you give one). Whatever EBV it carries is ambient by definition, so empty droplets are what the ambient model is fitted on |
| emulsion | one loading of one lane of a 10x chip: one set of droplets. Two libraries from the "same emulsion" were made from the same droplets, so a barcode means the same cell in both |
| GEM well, the `-1` suffix | Cell Ranger's name for one emulsion. It appends the GEM well number to every barcode, which is the `-1` in `AAACCTGAGAAACCAT-1`. STARsolo writes the bare barcode. rebveal treats the two forms as the same cell |
| TSO | template-switch oligo, the 13 nt constant sequence that 10x 5' chemistry adds to the 5' end of every cDNA. In a 5' library R1 reads barcode, UMI, TSO, then cDNA. rebveal looks for it in R1 to recognise 5' chemistry |
| EBVseq | a primer-enriched library: a second library amplified from the same 10x cDNA with a pool of EBV-specific primers, so EBV transcripts are sequenced far more deeply than in the standard library (Younis et al. 2025). `library_prep` names the pool: `v1`, `v2`, `v2.2` or `latency16` |
| `latency16` | one EBVseq pool: 16 oligos aimed at latency genes, 5 of them on EBER1/EBER2. Its panel file isn't in the public package |
| standard library, GEX | the ordinary 10x gene expression library, with no EBV enrichment. `library_prep: none` |
| BAM-counted | EBV molecules are counted by rebveal from the aligned reads in `ebv_only.bam`, which keeps the number of reads behind each UMI. The default for `none`, `latency16` and `twist` |
| matrix-counted | EBV molecules are taken from STARsolo's count matrix, which has already collapsed reads to UMIs and keeps no reads-per-UMI. The default for `v1`, `v2` and `v2.2`. `count_substrate:` switches either way |
| reference frame | which EBV sequence, and so which coordinates, an index uses: V01555.2 or NC_007605.1 |
| rescue frame | the frame `fetch-index` gives you: V01555.2 plus 2 extra contigs, `EBV_DEL` (the 11,831 bp that B95-8 lacks) and `V01555_TRJUNC` (the terminal-repeat junction). Named for the transcripts it rescues, which plain V01555.2 can't place |
| `T3`, `splice` (the `tier` column) | the 2 routes to a call. `T3`: the cell passed the statistical test against ambient. `splice`: the cell carries a latency-diagnostic splice junction. The name `T3` is historical (it was the third tier of an older scheme) |
| donor | the person or specimen the cells came from. Optional per-sample key `donor:` |
| library | one sequencing library, which is one entry under `samples:`. The per-sample key `library:` says what kind it is: `gex`, `eber`, `twist` or `ebvseq` |
| channel, arm | rebveal's messages say "GEX channel" or "enrichment channel" for a library kind, and `rebveal merge --arm` calls each kind's result set for a donor an arm. Both mean: one of the libraries made from the same cells |

