# rebveal

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25584187.svg)](https://doi.org/10.5281/zenodo.25584187)
[![PyPI](https://img.shields.io/pypi/v/rebveal.svg)](https://pypi.org/project/rebveal/)

**r**obust **EBV** **e**nrichment **a**nd **l**atency calling in single-cell RNA-seq

rebveal finds EBV-infected B cells in 10x Genomics scRNA-seq data. Every droplet picks up
some ambient viral RNA, so a simple "1 or more EBV UMIs" rule overcalls badly. rebveal
realigns the raw reads to a combined human + EBV reference and estimates each sample's
ambient EBV signal: how much from its non-B cells, which genes from the EBV-carrying
barcodes that aren't cells. It tests every B cell holding 2 or more latency molecules against
that null and reports each call with a latency-program label and the evidence behind it.

Calls that come from the test are held to a Benjamini-Hochberg FDR of 0.01 within the
sample. Two limits on that: a cell with a latency-diagnostic splice junction is called
without the test, and when a sample has too few non-B cells the null is partly assumed.
The answer file says so when it happens
([Know your library](https://github.com/ycourtney/rebveal/blob/main/docs/interpreting_results.md#know-your-library)).

New here? Go to **[docs/getting_started.md](https://github.com/ycourtney/rebveal/blob/main/docs/getting_started.md)**. It takes you from
install to calls on your own data in one linear path.

## Status

Version 1.18.0, beta. A research tool under active development: numbers can move between
versions, so record the version with every result.

| | Supported |
|---|---|
| Linux x86-64 | everything, including alignment |
| macOS | install, `selftest`, `make smoke`, calling. Alignment of real data isn't supported ([details](https://github.com/ycourtney/rebveal/blob/main/docs/install.md#platforms)) |
| 10x 5' gene expression (v2, v3) | yes, the default |
| 10x 3' gene expression | yes since 1.17.2, tested on synthetic reads only |
| Primer-enriched EBVseq libraries | `v1` out of the box. `v2`, `v2.2` and `latency16` need panel files that aren't in this package ([how to get them](https://github.com/ycourtney/rebveal/blob/main/docs/pipeline.md#primer-panel-files)) |
| Hybridisation capture (`twist`) | provisional |
| Python | 3.9 to 3.12 |

## Install

```bash
git clone https://github.com/ycourtney/rebveal.git && cd rebveal
conda env create -f environment.yml && conda activate rebveal   # Python, STAR, samtools, rebveal
rebveal selftest                                                # no data needed
```

Other routes (pip without a clone, `uv`) are in [docs/install.md](https://github.com/ycourtney/rebveal/blob/main/docs/install.md). rebveal needs `STAR` and `samtools` on `PATH` for alignment.

## Quickstart

```bash
# 1. One-time: download the combined GRCh38 + EBV STAR index (27 GB download, about 60 GB free at the peak)
rebveal fetch-index --out /data/refs

# 2. Describe your samples
cat > study.yaml <<'EOF'
output_dir: results/my_study
star_index: /data/refs/GRCh38-EBV1complete
whitelist: /data/refs/3M-5pgex-jan-2023.txt   # 10x barcode whitelist, plain text
library_prep: none                               # required: none | v1 | v2 | v2.2 | latency16 | twist
samples:
  - name: S1
    r1: /data/fastq/S1_R1.fastq.gz               # raw sequencer FASTQs
    r2: /data/fastq/S1_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1/outs     # holds filtered_feature_bc_matrix/
EOF

# 3. Run (Linux; 16 cores and 128 GB or more for a library of about 1e9 read pairs, see below)
rebveal run --config study.yaml --sample S1

# 4. Read the answer
less results/my_study/S1/ebv_positive_cells.csv
```

Each step, the variations (3' chemistry, enriched libraries, your own cell types) and a
SLURM array for cohorts are explained in [docs/getting_started.md](https://github.com/ycourtney/rebveal/blob/main/docs/getting_started.md).

Resources, measured on 10x 5' v3 libraries of about 1e9 read pairs at 16 threads: 18.5 to
28.5 h per sample, 128 GB of memory works and 64 GB is tight (the SLURM template asks for
192 GB), and 400+ GB of scratch. About 32 GB is the floor for any library, because STAR
needs that much to load a GRCh38 index. Smaller libraries need less; nothing smaller was
benchmarked.

## Inputs

Per sample:

| Input | Notes |
|---|---|
| Raw R1 and R2 FASTQs | the files you gave Cell Ranger. A Cell Ranger BAM can't replace them |
| Cell Ranger `outs/` | from `cellranger count` or `cellranger multi`. rebveal reads only the filtered matrix (`filtered_feature_bc_matrix/`), for the cell list and host depth. It never opens Cell Ranger's BAM, so that can be deleted |

Per study:

| Input | Notes |
|---|---|
| Combined human + EBV STAR index | `rebveal fetch-index`, or `rebveal build-index --host-fasta ...` |
| 10x barcode whitelist | ships inside Cell Ranger under `lib/python/cellranger/barcodes/`. Must match the chemistry |
| `library_prep` | how the library was made. Required, no default. `none`, `v1` and `twist` work out of the box |
| Cell-type labels (optional) | a CSV of your own annotation. Without it rebveal uses a quick marker-based B / non-B pass |

## What `rebveal run` does

`fetch-index` or `build-index` is a one-time step. Then, per sample, `run` chains 5 stages:

1. **extract**: split raw R1/R2 into a barcode read and cDNA reads (all reads, nothing pre-filtered)
2. **align**: STARsolo against the combined index, then keep the EBV-mapped reads (`ebv_only.bam`).
   A splice scan of that BAM follows, and its output feeds the caller
3. **build**: count EBV molecules per cell and gene
4. **annotate**: host depth and B / non-B labels from the Cell Ranger matrix (your `metadata:` overrides the labels)
5. **call**: ambient model, per-cell test, FDR, latency labels, output files

Finished stages are skipped on a rerun. `--force` redoes everything. Each stage is also a
standalone command; see [docs/pipeline.md](https://github.com/ycourtney/rebveal/blob/main/docs/pipeline.md).

## Outputs

```
results/my_study/S1/
├── ebv_positive_cells.csv     # the answer file: start here
├── summary.json               # counts, thresholds, settings, versions
├── rebveal_diagnostics.json   # denominator, detection power, warnings
├── positive_cells.csv         # full statistical detail per called cell
├── rebveal_cell_genes.pkl     # per-cell EBV counts (+ .reference.json provenance)
├── latency_composition_*.csv  # a second, simpler scoring pass; doesn't decide calls
├── splice/splice_scanner.csv  # spliced EBV reads per cell
├── v10_calibration.png        # p-value histograms (the name is historical)
└── S1/                        # the sample's working directory
    ├── S1_R1.fq.gz            # extracted barcode + UMI reads
    ├── S1_cdna.fq.gz          # extracted cDNA reads
    └── star/                  # ebv_only.bam, STAR logs, STARsolo matrix
```

The two extracted FASTQs are a second copy of your reads, about as big as the input. Only
the align stage reads them, so they can be deleted once `S1/star/ebv_only.bam` exists.
Every file is described in
[docs/getting_started.md](https://github.com/ycourtney/rebveal/blob/main/docs/getting_started.md#8-read-the-outputs).

`ebv_positive_cells.csv` opens with a commented header: the headline count, the rate per
10,000 B cells, an evidence ladder, this run's own false-positive check, and every caveat
that applies. Below it, one row per candidate cell with a `call` column (`high`, `filtered`,
`eber_candidate` or `evidence_only`). `call == "high"` is the set of called cells. An
`eber_candidate` is an untested B cell holding EBER below the calling floor: unconfirmed,
and never counted. (The `confidence` column
of `positive_cells.csv` is a different thing: a `medium` there is still a call.)

`rebveal verify results/my_study/S1` reports which rebveal version and reference produced a
result set.

Loading calls into Seurat or scanpy: [docs/integration.md](https://github.com/ycourtney/rebveal/blob/main/docs/integration.md).

## Before you trust a number

The short version. The full version is [docs/interpreting_results.md](https://github.com/ycourtney/rebveal/blob/main/docs/interpreting_results.md).

- **A zero is undetermined.** A sample with no calls has an upper bound. Don't report it as EBV-negative.
- **Always align to a combined human + EBV index.** With an EBV-only index, human reads
  land on the viral genome and inflate calls.
- **Count molecules.** UMIs are the evidence. Read counts measure amplification.
- **`eber_policy` defaults by library.** Standard libraries (`library_prep: none`) include
  EBER1/EBER2; enriched libraries exclude them. Set it yourself to override.
- **Calls are a lower bound.** A B cell needs 2 or more latency UMIs to be tested.
- **Latency labels are rule-based** and reflect what was captured in a sparse cell.
- **The built-in cell typing is a default.** Bring your own labels for anything you publish.
- **Don't compare across reference frames, or between enriched and standard libraries.**
- **No reproducible real-data benchmark ships in this repository yet.** The test suite
  validates the software, on synthetic data.
- **Type 1 EBV only.** The packaged references carry no type 2 sequence.

## Citation

If you use rebveal, cite the software and the version you used (`rebveal --version`
prints it, and `rebveal verify <results dir>` reports the version that produced a result
set).

> Courtney, Y. C. (2026). rebveal: robust EBV enrichment and latency calling in
> single-cell RNA-seq (version 1.18.0) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.25584187

```bibtex
@software{courtney_rebveal_2026,
  author  = {Courtney, Ya'el C.},
  title   = {rebveal: robust EBV enrichment and latency calling in single-cell RNA-seq},
  version = {1.18.0},
  year    = {2026},
  url     = {https://github.com/ycourtney/rebveal},
  doi     = {10.5281/zenodo.25584187}
}
```

GitHub's "Cite this repository" button gives the same citation, built from
[`CITATION.cff`](https://github.com/ycourtney/rebveal/blob/main/CITATION.cff). The DOI
[10.5281/zenodo.25584187](https://doi.org/10.5281/zenodo.25584187) covers every release; each release also has
its own DOI on that Zenodo page, for when you need to pin the exact version.

If you aligned to the index that `rebveal fetch-index` downloads, cite it as well, in
your reference list (a DOI mentioned only in the methods text is usually not counted):

> Courtney, Y. C. (2026). GRCh38-EBV1complete: a human + complete type 1 Epstein-Barr
> virus STAR index [Data set]. Zenodo. https://doi.org/10.5281/zenodo.21926074

That DOI covers every release of the index. The release `fetch-index` downloads today is
[10.5281/zenodo.21926075](https://doi.org/10.5281/zenodo.21926075).

## License

MIT. See [`LICENSE`](https://github.com/ycourtney/rebveal/blob/main/LICENSE).

## Documentation

| Page | What it covers |
|---|---|
| [docs/getting_started.md](https://github.com/ycourtney/rebveal/blob/main/docs/getting_started.md) | the full walkthrough, with a troubleshooting table |
| [docs/interpreting_results.md](https://github.com/ycourtney/rebveal/blob/main/docs/interpreting_results.md) | what a call means and its limits |
| [docs/install.md](https://github.com/ycourtney/rebveal/blob/main/docs/install.md) | every install route, platforms, external tools |
| [docs/pipeline.md](https://github.com/ycourtney/rebveal/blob/main/docs/pipeline.md) | each stage as a standalone command, and every `study.yaml` key |
| [docs/build_index.md](https://github.com/ycourtney/rebveal/blob/main/docs/build_index.md) | reference frames, building your own index, checking an index |
| [docs/diagnostics.md](https://github.com/ycourtney/rebveal/blob/main/docs/diagnostics.md) | reading `rebveal_diagnostics.json` |
| [docs/annotation.md](https://github.com/ycourtney/rebveal/blob/main/docs/annotation.md) | the bundled EBV annotations and gene names |
| [docs/read_support.md](https://github.com/ycourtney/rebveal/blob/main/docs/read_support.md) | reads per UMI and the `min_reads_per_umi` floor |
| [docs/integration.md](https://github.com/ycourtney/rebveal/blob/main/docs/integration.md) | Seurat and scanpy |
| [docs/benchmarks.md](https://github.com/ycourtney/rebveal/blob/main/docs/benchmarks.md) | what the tests establish, and measured runtime and memory |
| [docs/provenance/](https://github.com/ycourtney/rebveal/blob/main/docs/provenance/README.md) | build notes for the NC_007605 reference files |
| [examples/](https://github.com/ycourtney/rebveal/blob/main/examples/README.md) | synthetic examples and the smoke tests |
| [examples/slurm/](https://github.com/ycourtney/rebveal/blob/main/examples/slurm/README.md) | cohort job templates |
| [CHANGELOG.md](https://github.com/ycourtney/rebveal/blob/main/CHANGELOG.md) | what changed in each version |

Questions and bug reports: open an issue with the command, the full error text, and
`rebveal --version`. Contributing: [CONTRIBUTING.md](https://github.com/ycourtney/rebveal/blob/main/CONTRIBUTING.md). Security reports:
[SECURITY.md](https://github.com/ycourtney/rebveal/blob/main/SECURITY.md).
