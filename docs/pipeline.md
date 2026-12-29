# Pipeline reference

What `rebveal run` does stage by stage, every `study.yaml` key, and how to run a stage on
its own. For a first run, use [getting_started.md](getting_started.md).

## Overview

```
raw R1 + R2 FASTQ                      Cell Ranger outs/ (you run Cell Ranger)
      │                                          │
      ▼                                          │
1. extract     barcode FASTQ + cDNA FASTQ        │
      ▼                                          │
2. align       STARsolo on the combined human + EBV index
      │        → Solo.out matrix + ebv_only.bam  │
      ▼                                          │
   splice scan → splice/splice_scanner.csv       │
      ▼                                          │
3. build       → rebveal_cell_genes.pkl          │
      │                                          ▼
      │                         4. annotate → rebveal_ncount.csv, rebveal_metadata.csv
      ▼                                          │
5. call  ◄───────────────────────────────────────┘
      ▼
ebv_positive_cells.csv, summary.json, positive_cells.csv, rebveal_diagnostics.json
```

Two rules hold throughout:

1. **Align to a combined human + EBV index.** With an EBV-only index, human reads have
   nowhere better to go, land on the 172 kb viral genome, and are counted as EBV.
2. **Feed `extract` all reads.** EBV genes have human homologues (BCRF1 and IL10, BHRF1 and
   BCL2), so a pool of "reads Cell Ranger left unmapped" has already lost real EBV reads.

`rebveal run` checks its inputs first (config keys, tools, Python modules, every path) and
reports all problems together. `--skip-preflight` turns that off. The same check warns when
STAR is older than 2.7.11b or samtools is older than 1.17; it doesn't refuse them.

A stage is skipped when its output already exists and is intact. Outputs are checked by
content: a BAM must pass `samtools quickcheck`, a `.gz` must decompress, a STARsolo matrix
must have all 3 files. `--force` redoes every stage.

## `study.yaml` keys

### Required

| Key | Meaning |
|---|---|
| `output_dir` | where results go |
| `star_index` | combined human + EBV STAR index directory |
| `whitelist` | 10x barcode whitelist for the chemistry, plain text |
| `library_prep` | `none`, `v1`, `v2`, `v2.2`, `latency16` or `twist`. No default. `v2`, `v2.2` and `latency16` need [panel files](#primer-panel-files) |
| `samples` | list of samples, each with `name`, `r1`, `r2`, `cellranger_dir` |

### `library_prep`

Declares how the library was made. rebveal can't infer it from the FASTQs.

| Value | Library | Counted from | Caller path | Works out of the box |
|---|---|---|---|---|
| `none` | standard 10x, no EBV enrichment | `ebv_only.bam` | standard | yes |
| `v1` | EBVseq primer-enriched, 23-primer pool (Younis et al. 2025) | STARsolo matrix | standard | yes |
| `v2` | EBVseq primer-enriched, 24-primer pool | STARsolo matrix | standard | needs panel files |
| `v2.2` | EBVseq primer-enriched, the 16-oligo physical pool | STARsolo matrix | standard | needs panel files |
| `latency16` | EBVseq latency-staging pool (16 oligos, 5 of them on EBER) | `ebv_only.bam` | standard | needs panel files |
| `twist` | hybridization capture | `ebv_only.bam` | capture (provisional) | yes |

`v2.1` and `v2.3` are refused. Use `v2.2` for libraries of that generation.

So by default `none`, `latency16` and `twist` are BAM-counted, and `v1`, `v2` and `v2.2`
are matrix-counted.

`count_substrate: bam` or `count_substrate: matrix` overrides the "counted from" column.
BAM counting is CIGAR-aware read counting on `ebv_only.bam`. Matrix counting reads the
STARsolo `GeneFull_ExonOverIntron` matrix. Counting a primer-enriched library from the BAM
is a legitimate choice; state which one you used.

`enriched:` and `capture_mode:` are older spellings that rebveal now derives. Setting
either to a value that contradicts `library_prep` is an error.

`library_prep` is top-level, so one config is one prep. A config of enriched libraries
stops unless `gex_absent_ack: true` is set, because the standard library of the same cells
holds EBV molecules the enriched one doesn't. Run the standard libraries in their own
config: `library_prep: none` when their cDNA never saw the primers, or the pool that was in
the tube plus `library: gex` when it did, as with a spike added before the size split. The
3 supported arrangements, with complete configs, are in
[getting_started.md](getting_started.md#variation-primer-enriched-ebvseq-libraries).

`rebveal run` takes no `panel:` key. Primer-amplicon rescue exists only on the standalone
`rebveal build-pickle --enriched --panel ...` command.

### Primer panel files

Only the published `v1` panel ships with the public package. The `v2`, `v2.2` and
`latency16` panel files are distributed separately and are available from the author on
request. A config that names one of those preps without its panel file stops at load,
before any alignment, and says so.

Point rebveal at the files in 1 of 2 ways. Both name a directory that is searched before
the packaged one:

| Way | How |
|---|---|
| environment variable | `export REBVEAL_PANEL_DIR=/data/refs/ebvseq_panels` |
| `study.yaml` key | `panel_dir: /data/refs/ebvseq_panels` (top level; wins over the environment variable) |

The directory mirrors the packaged layout:

```text
/data/refs/ebvseq_panels/
├── v2.yaml                    # panels in V01555.2 coordinates
├── latency16.yaml
└── nc007605/
    ├── v2.yaml                # panels in NC_007605 coordinates
    └── v2.2_physical.yaml     # the file behind the name `v2.2`
```

A panel name is resolved in the coordinate frame of the data, so a V01555.2 alignment uses
`<dir>/<name>.yaml` and an NC_007605 alignment uses `<dir>/nc007605/<name>.yaml`. rebveal
never substitutes one frame's file for the other's, or one panel for another.
`rebveal build-pickle --panel` also accepts the path to a single panel YAML.

`rebveal selftest` reports each separately distributed panel as checked or as
`not installed (optional)`.

### Per-sample keys

| Key | Meaning |
|---|---|
| `name` | sample name; also the output subdirectory and the prefix of every cell ID |
| `r1`, `r2` | raw sequencer FASTQs, one file each |
| `cellranger_dir` | Cell Ranger `outs/` directory (`count` or `multi` layout). Only its filtered matrix (`filtered_feature_bc_matrix/`) is read. `possorted_genome_bam.bam` is never opened and can be deleted |
| `paired_cellranger_dir` | for an enriched library: the `outs/` of the standard library from the same emulsion, used as the cell list and as the barcode set a `metadata:` table is checked against |
| `umi_len` | 10 or 12; overrides detection for this sample |
| `solo_strand` | `Reverse`, `Forward`, `Unstranded` or `auto`; overrides the study value |
| `donor`, `library` | optional labels (`library`: `gex`, `eber`, `twist`, `ebvseq`). Inferred when absent: `library` from `library_prep`, then the sample-name suffix, which therefore loses to the prep. They feed the missing-GEX check only. They don't change how a sample is counted. Set `library: gex` on a whole-transcriptome library whose cDNA was primer-spiked, so the check sees the channel it is; never on a genuinely enriched library |
| `paired_sample` | for an enriched sample: the `name` of another sample in the same config whose B-cell count the diagnostics should use for it |

### Optional top-level keys

| Key | Default | Meaning |
|---|---|---|
| `metadata` | none | your own cell-type CSV; replaces the built-in labels |
| `eber_policy` | `include` for `library_prep: none`, else `exclude` | `exclude` or `include`. Write it here, at the top level. `pipeline.eber_policy` is also accepted and means the same; setting both to different values is a config error. With `library_prep: none` and a sample that isn't a standard library (`library: eber`, `enriched: true`), there is no default: set it. See [interpreting_results.md](interpreting_results.md) |
| `eber_policy_ack` | false | keep your `eber_policy` when the data disagree: `exclude` where EBER looks like per-cell signal (otherwise the run stops), or `include` where EBER looks like a bulk amplicon (otherwise the answer file carries a caveat) |
| `solo_strand` | `auto` | STARsolo `--soloStrand`. `auto` reads the chemistry from R1 and falls back to `Reverse` |
| `umi_len` | 12 | study-wide UMI length when R1 can't show it |
| `star_threads` | job allocation, else 8 | STAR `--runThreadN` |
| `threads` | 4 | `pigz` workers for extract only |
| `limit_bam_sort_ram` | 45% of job memory, 24 GB minimum | STAR `--limitBAMsortRAM`, in bytes |
| `bam_sorting_bins` | 100 | STAR `--outBAMsortingBinsN`; more bins need less sort memory |
| `gtf` | resolved from the BAM's contigs | EBV GTF, for a reference rebveal doesn't ship |
| `reference_fasta` | resolved from the BAM's contigs | EBV sequence for splice-motif strand assignment |
| `latency_genes`, `lytic_genes` | packaged panels | gene lists the caller tests |
| `panel_dir` | `REBVEAL_PANEL_DIR`, else none | directory of primer-panel files that aren't in the public package. See [Primer panel files](#primer-panel-files) |

### `pipeline:` keys

| Key | Default | Meaning |
|---|---|---|
| `fdr_t3` | 0.01 | FDR cutoff of the calling test (per-cell EBV counts against ambient, Benjamini-Hochberg within each sample) |
| `fdr_t4` | 0.01 | FDR cutoff for a secondary total-EBV test that is reported for comparison. It doesn't decide calls |
| `min_reads_per_umi` | 1 | read pairs a UMI needs to count as a molecule (the 2 reads of one pair count once). A value above 1 on a matrix-counted library is a config error: the STARsolo matrix records no per-UMI read counts |
| `read_support_attested` | unset | only `single_record_per_pair`. States that a count file from before 1.18.0 (or one with no sidecar) holds 1 alignment record per read pair, so `rebveal call` can apply a read floor without a rebuild. Recorded in the answer file and `summary.json` as attested, not measured. `rebveal run` recounts from the BAM anyway. See [read_support.md](read_support.md#count-files-built-before-1180) |
| `metadata_allow_unmatched` | false | let a run continue when fewer than 50% of a sample's `metadata:` rows are among its Cell Ranger cells. The rows still count as cells, and the answer file gets a denominator caveat. It never overrides the stop at 0 matched |
| `eber_candidates` | true | `true` or `false`; anything else is a config error. Mark untested B cells that hold a screened EBER molecule below the 2-molecule floor as `call == "eber_candidate"` in the answer file. Only acts under `eber_policy: include` on a BAM-counted library. It never changes which cells are called. `false` writes them as `evidence_only`. See [interpreting_results.md](interpreting_results.md#eber-candidates) |
| `precision_filter` | true | the composition filter that moves late-lytic-dominant and single-locus cells to `filtered` |
| `precision_min_latency_umi` | 0 (off) | extra latency-UMI floor inside that filter |
| `precision_lytic_programme_umi` | 0 (off) | exempt cells with this many BZLF1/BRLF1 UMIs from the filter |
| `ebv_contigs` | packaged list | EBV contig names to count reads from |
| `paired`, `patient_groups` | false | paired pre/post design: `patient_groups: {patient_1: [s_pre, s_post]}` |

Accepted and ignored, with a warning when set to anything but the fixed value:
`min_latency_umi` (the latency floor is fixed at 2 UMIs), `restrict_to_bcells` (the caller
always tests B cells) and `seed` (fixed at 42, recorded in `summary.json`).

Any other key rebveal doesn't read gets a warning too, at every level of the file. A
misspelt key comes with a "Did you mean" suggestion, and a real key at the wrong level
(for example `min_reads_per_umi` at the top level of a run config) is told where it belongs.

### Default gene panels

Latency: `BYRF1_EBNA2`, `EBNA1`, `EBNA-LP`, `EBNA3A`, `EBNA3B`, `EBNA3C`, `LMP1`, `LMP2A`,
`LMP2B`, the terminal-repeat LMP2 fusion, and `BART`. `EBER1` and `EBER2` join the panel
under `eber_policy: include`. Lytic: `BZLF1`, `BRLF1`, `BHLF1`.

The lists in `rebveal._run` carry alternative names for some loci (`EBNA-LP_exon` and
`EBNA-LP_locus`; `BART` and its older ORF names `RPMS1`, `A73`, `BARF0`). Only one naming
exists in any one annotation, so nothing is counted twice.

## The stages as standalone commands

`rebveal run` is the supported path. The stage commands exist for debugging and for
pipelines that need to swap one stage out.

### 1. extract

```bash
rebveal extract S1 --r1 S1_R1.fastq.gz --r2 S1_R2.fastq.gz --out-dir work/S1 --umi-len 12
```

Writes `work/S1/S1_R1.fq.gz` (cell barcode + UMI) and `work/S1/S1_cdna.fq.gz`.

- R2 is always emitted as cDNA.
- In 5' chemistry a long R1 also holds cDNA after the barcode, UMI and 13 nt template-switch
  oligo. That span is emitted as a second cDNA record under the same barcode and UMI.
- For 3' chemistry R1 carries the poly(dT) primer there, so `--r1-cdna auto` (the default) skips it.
- A 26 or 28 nt R1 has nothing extra to recover.

Why extract at all: STARsolo needs a clean barcode read, separate from cDNA.

### 2. align

```bash
rebveal align \
  --r1 work/S1/S1_R1.fq.gz --r2 work/S1/S1_cdna.fq.gz \
  --star-index ~/refs/GRCh38-EBV1complete \
  --whitelist  ~/refs/3M-5pgex-jan-2023.txt \
  --umi-len 12 --out-dir work/S1/star
```

Runs STARsolo and writes:

- `Solo.out/GeneFull_ExonOverIntron/raw/` (the count matrix; `Solo.out/Gene/` is written as a cross-check)
- `ebv_only.bam` (+ index): reads on the EBV contigs. The full BAM is deleted after this subset
- `Log.final.out`: STAR's mapping summary

The FASTQs can be gzipped or plain, as long as both are the same. Gzipped input is
decompressed with `gzip -dc`.

Settings that matter, all defaults:

| Setting | Value | Why |
|---|---|---|
| `--solo-strand` | `Reverse` | right for 10x 5'. 3' needs `Forward`. `Unstranded` credits antisense BART reads to the lytic genes they overlap |
| `--solo-multimappers` | `Unique EM` | W-repeat and EBNA-LP reads map to 11 repeat copies; without EM they get no barcode and the locus reads as zero |
| UMI dedup | `1MM_Directional_UMItools` | |
| output | coordinate-sorted BAM | STARsolo writes corrected barcode tags only on a sorted BAM |
| curated junctions | passed for the V01555.2 rescue index | 45 known EBV junctions via `--sjdbFileChrStartEnd` |
| filters | `outFilterMatchNmin 40`, splice overhangs 20 | `--legacy-filters` restores the older ratio-based set |

The sort is the slow, memory-hungry step. STAR's temporary files go under `$TMPDIR`.

`align` warns when the index's `sjdbOverhang` is shorter than `read length - 1`. A longer
overhang costs nothing.

### Splice scan (between align and build)

Runs inside `rebveal run` only. It scans each `ebv_only.bam` for spliced reads with at
least 20 nt anchored on each side and writes `splice/splice_scanner.csv`, which the caller
uses as corroborating evidence.

### 3. build

Standard libraries (BAM counting):

```bash
rebveal build-pickle --bam work/S1/star/ebv_only.bam --sample-id S1 --library-prep none \
  --out results/rebveal_cell_genes.pkl
```

Several samples: `--manifest cohort.tsv` with `sample_id` and `bam_path` columns.
`--library-prep` takes the same values as `library_prep:` in a run config, `latency16`
included.

Matrix counting (the default for `v1`, `v2`, `v2.2`):

```bash
rebveal build-counts --solo-dir work/S1/star/Solo.out/GeneFull_ExonOverIntron/raw \
  --sample-id S1 --out results/rebveal_cell_genes.pkl
```

The BAM build resolves the annotation, sequence, low-complexity mask and splice catalog
as one set from the BAM's own contigs, and writes `<pickle>.reference.json` recording what
it used. It stops with `NoEbvReadsError` on a reference mismatch. A sample whose reference
matches and simply has no EBV reads is built as an empty entry and flagged `zero_ebv_reads`.

### 4. annotate

```bash
rebveal annotate-cells S1,/data/cellranger/S1/outs/filtered_feature_bc_matrix \
  --cohort rebveal --out-dir results
```

Writes `results/rebveal_ncount.csv` (`sample,barcode,nCount_RNA`) and
`results/rebveal_metadata.csv` (`cell,is_b_cell`). Each cell gets the label of its
highest-scoring marker panel (B, plasma, T, NK, monocyte). B and plasma count as B lineage.

In `rebveal run` this stage always runs, because it's the only producer of the depth file.
Your `metadata:` file then replaces the labels.

### 5. call

```bash
rebveal call --config results/call.yaml
```

`call` expects `rebveal_cell_genes.pkl`, `rebveal_ncount.csv` and `rebveal_metadata.csv`
in the config's `output_dir`. Run by itself, `call` has no library prep to read, so its
`eber_policy` default is `exclude`. For a standard library pass `--eber-policy include`,
or set `eber_policy: include` in its config (top level or under `pipeline:`). A minimal
config:

```yaml
samples:
  - name: S1
output_dir: .            # relative to this file
pipeline:
  fdr_t3: 0.01
```

The `metadata` and depth tables are joined to the counts on cell ID. The accepted ID
forms, and the cases where a failed join stops the run, are in
[getting_started.md](getting_started.md) (step 5).

A runnable synthetic example of build → annotate → call is in
[`examples/README.md`](../examples/README.md).

What the caller does:

1. Fits, per sample, the expected EBV count for a cell of a given host depth from empty
   droplets and non-B cells.
2. Picks a per-sample threshold on the non-B cells, which act as known negatives, and
   reports how many it flagged.
3. Tests every B cell with 2 or more latency UMIs against the ambient model and applies
   Benjamini-Hochberg correction within the sample.
4. Moves significant cells with a late-lytic-dominant or single-locus composition to `filtered`.
5. Labels each call with a latency program and writes the outputs.

## Enriched libraries and their standard partners

An enriched library and the standard library from the same cells capture different
molecules. Each is run from its own config. `rebveal merge` then pools the per-arm results
by barcode and UMI, matching samples by `name`. Arm names are `gex`, `eber` and
`twist_cdna`:

```bash
rebveal merge --arm gex=/results/run_gex --arm eber=/results/run_eber --out-dir /results/merged
```

See `rebveal merge --help`. This path is newer than the rest and isn't covered by the walkthrough.

## Checking where a result came from

```bash
rebveal verify results/my_study/S1                      # or the path to its summary.json
rebveal verify results/my_study/S1 --min-version 1.17.4
```

`verify` prints the rebveal version, git commit and reference behind a result set. It exits
non-zero for a result that can't say, or one older than `--min-version`.
`--allow-unstamped` reads a result that predates provenance stamping.

## Using your own EBV reference

Set `gtf:` (and `pipeline.ebv_contigs:` when the contig name is new) and rebveal derives the
contigs from the GTF. Without `gtf:`, an EBV contig that no packaged build covers is an
error. Details in [build_index.md](build_index.md).
