# Interpreting results

What a rebveal call means, and where it stops meaning anything. Read this before a number
goes into a figure or a paper.

Each point below is how the code behaves at 1.18.0.

## What a call is

rebveal tests **B cells**. For each one it asks whether the cell carries more EBV latency
transcripts than ambient RNA would put there, given the cell's sequencing depth.

Ambient is modelled per sample, in 2 parts:

- **How much.** The expected number of ambient latency molecules at a given depth is fit on
  the sample's non-B cells.
- **Which genes.** The gene mix of ambient comes from barcodes that hold EBV reads and aren't
  cells in your metadata (empty droplets).

Cells that pass the test are held to a Benjamini-Hochberg FDR within each sample (default
0.01). A cell with a latency-diagnostic splice junction is called without that test
(`tier == "splice"`), so the FDR doesn't cover those rows. Since 1.18.0 such a cell needs
at least 2 canonical reads on that junction (`pipeline.min_latency_junction_reads`),
because the junction's structure shows the molecule is genuine EBV latency mRNA without
showing it was transcribed in that droplet's cell, and ambient is genuine mRNA in the wrong
droplet.

`rebveal run` writes a depth for cells only. The depth of an empty droplet is never
recorded, so empty droplets can't stand in for missing non-B cells there. What happens
then is in [Know your library](#know-your-library).

Consequences:

- Non-B cells are the negative reference. EBV in T cells, NK cells or epithelial cells is never called.
- The cell-type labels decide the denominator and the negatives. Wrong labels move every number.
- A call says "more EBV than ambient explains". It says nothing certain about viral load.

## Know your library

Five properties of a library change what a call means. Check each before you read a number.

**Few non-B cells (a sorted or B-cell-enriched library).** Non-B cells are the measured
null. Below 50 of them in a sample, rebveal has nothing to measure ambient on:

- the amount of ambient falls back to a fit on empty droplets, and if that fit is
  unusable, to a fit on the B cells under test with the top 5% trimmed. `summary.json`
  records which one ran as `glm_latency_source` (`non_b_cells`, `empty_droplets` or
  `b_cells_trimmed`). The B-cell fit leans toward under-calling;
- the spread of ambient can't be estimated, so the test assumes a Poisson background. The
  answer file carries a `# CAVEAT:` saying so. If real ambient is more variable, every
  p-value is too small. A very clean library with plenty of non-B cells gets the same
  caveat, because the estimate needs about 50 ambient molecules to work from;
- the false-positive check in the header reads `could NOT be measured`.

Calls from such a library rest on an assumed null. Say so when you report them.

**A capture primer was spiked in, and the config says `library_prep: none`.** rebveal
can't detect this today. It takes the declared prep at its word, counts EBER as evidence
(the default for `none`), and applies the plain-library null. An EBER or latency primer
adds target molecules that a plain library wouldn't have, so calls come out higher than on
a plain library of the same cells. The EBER check described under [EBER](#eber) catches a
bulk amplicon only, and only with a warning. Declare the real prep, and never compare rates
between a spiked library and a plain one.

**28 bp R1.** Nothing is recovered from R1, so all the cDNA comes from R2 and each read
pair gives 1 alignment. Read support is 1 per read pair, the same unit as on a long-R1
library, and the same numbers this kind of library got before 1.18.0. That equality is
tested on synthetic reads only. rebveal can't read the chemistry from a 28 bp R1: a 3'
library needs `solo_strand: Forward` set by hand, and a 10 nt UMI needs `umi_len: 10`
([getting started](getting_started.md#variation-10x-3-libraries)).

**3' chemistry.** Supported since 1.17.2 and tested on synthetic reads. One real 3' library
has run end to end, and it held no EBV reads. No 3' call has been checked against a known
positive, so treat 3' calls as unvalidated.

**No empty droplets in the depth table.** This is every `rebveal run` result: the depth
table lists cells only. The `eber_candidate` ambient line then reads `not measured`, and
you have no estimate of how many single-EBER B cells ambient alone would give. To get one,
run `rebveal call` yourself with a depth table that includes the raw barcodes.

## The `call` column

`ebv_positive_cells.csv` has one row per B cell with any EBV molecule.

| `call` | Meaning | Use |
|---|---|---|
| `high` | an EBV+ call. Either `tier` is `T3` (passed the significance test and has a coherent latency composition) or `tier` is `splice` (carries a latency-diagnostic splice junction on 2 or more reads, whatever the test said) | your EBV+ cells. Each is also a row of `positive_cells.csv` |
| `filtered` | significant, then removed by the composition filter (late-lytic-dominant, or a single locus) | may be real lytic cells or ambient lytic debris; the data can't separate them |
| `eber_candidate` | a B cell that was never tested because it holds fewer than 2 latency molecules, and holds at least 1 screened EBER molecule | **not a call, and unconfirmed.** A lead to follow up. Never count these rows as EBV+ cells. See [EBER candidates](#eber-candidates) |
| `evidence_only` | carries EBV molecules, reached no call | **not a call.** Listed so you can see what sits below the bar. Don't count these rows as EBV+ cells |

Those are the only 4 values, and the file is sorted in that order. Each cell has one row, and the `why` column says in words what
put it there. The header says the same thing in its second line: `EBV+ CELLS (call == high):
N of M B cells`.

The count columns:

| Column | Meaning |
|---|---|
| `n_ebv_umi` | distinct EBV molecules (UMIs) in the cell, on any gene |
| `n_latency_umi` | distinct molecules on the latency gene panel. A molecule in exons shared by LMP2A and LMP2B counts once, so this never exceeds `n_ebv_umi`. Filled for `call == "high"` and `call == "eber_candidate"` rows |
| `n_latency_loci` | latency loci with at least 1 molecule. BART, RPMS1, A73 and BARF0 are 1 locus; the EBNA-LP spellings are 1 locus; LMP2A and LMP2B are 2; EBER1/EBER2 aren't counted |

`obs_latency` in `positive_cells.csv` is a different number: the per-gene sum the test was
run on. It counts a shared-exon molecule under both genes, so it can be larger than
`n_latency_umi`.

If your question is lytic reactivation, the composition filter works against you. Look at
the `filtered` rows, or rerun the call with the filter off (`pipeline: {precision_filter: false}`).

### `call` and `confidence` are different columns

The word "high" appears in 2 places and means 2 things.

| Where | Column | Values | Question it answers |
|---|---|---|---|
| `ebv_positive_cells.csv` | `call` | `high`, `filtered`, `eber_candidate`, `evidence_only` | is this cell an EBV+ call? |
| `positive_cells.csv` | `confidence` | `high`, `medium` | among the calls, does this one also have splice evidence? |

`positive_cells.csv` holds only the `call == "high"` cells. Its `confidence` is `high`
when the cell also has splice evidence above ambient, and `medium` when the call rests on
the count test alone. Its `stability` is `stable` when the cell still has 2 or more
latency UMIs at the next stricter alignment-quality threshold, `fragile` when it doesn't,
and `N/A` when there's no stricter threshold to try or the call came by the splice route.

**The rule: count EBV+ cells with `call == "high"`, and nothing else.** A cell with
`confidence == "medium"` is a call. `medium` means only that no splice evidence was
added on top of the count test, which is common in sparse single-cell data. Use
`confidence` and `stability` to rank calls or to run a stricter sensitivity analysis, and
say so when you do.

## A rate needs a denominator and an interval

"12 EBV+ cells" means nothing without the number of B cells that were tested. Report every
result as k of N B cells, with an interval.

- N is `per_sample_b_cells` in `summary.json`, and the header of `ebv_positive_cells.csv`
  states it ("k of N B cells").
- rebveal prints the rate per 10,000 B cells. It doesn't print an interval. Compute one:

```python
from scipy.stats import binomtest

k, n = 2, 4310                      # calls, B cells
ci = binomtest(k, n).proportion_ci(confidence_level=0.95, method="exact")
print(f"{k/n*1e4:.1f} per 10,000 B cells (95% CI {ci.low*1e4:.1f} to {ci.high*1e4:.1f})")
# 4.6 per 10,000 B cells (95% CI 0.6 to 16.8)
```

With a few calls the interval is wide. That width is the honest size of the result, so
show it.

N comes from the cell-type labels, so anything that changes which barcodes count as B cells
changes the rate. See [Cell types](#cell-types).

## A zero is undetermined

A sample with no calls gives you an upper bound. Report it that way: "0 of N B cells", with
a 95% upper limit of about 3/N.

Don't write "EBV-negative". Most adults carry EBV, the caller misses some infected cells,
and at the frequencies rebveal's power model assumes (1 to 30 infected per 10,000 B cells)
many libraries hold too few B cells to expect even one.

rebveal tells you which kind of zero you have:

- `rebveal_diagnostics.json` gives each sample a `detection_floor` with a `verdict`.
  `underpowered` means the library couldn't have found a positive. Only
  `interpretable_negative: true` supports any statement about absence.
- A sample with no EBV reads at all gets a `# CAVEAT:` line in `ebv_positive_cells.csv`
  naming it as undetermined, and a `[zero-EBV]` log line with STAR's mapping numbers.
- If STAR mapped nothing, the run stops with `ZeroFromFailedAlignmentError`. That zero is
  an alignment failure.

The detection-floor model uses fixed inputs (55% recall, a 1 to 30 per 10,000 prior). The
55% is measured on the spike-in ladder ([results](validation_results.md)) at 54.5% pooled,
but recall is a step function of molecule load, **0% at 1 or 2 molecules and 100% at 10 or
more**, so the pooled figure describes that ladder's load mix and not the caller. The
prior is still an assumption. Treat the power figures as rough guides.

## Count molecules

The unit of evidence is the UMI (one molecule). Read counts measure amplification.

- Every count rebveal reports is in UMIs.
- A read is one read pair. The R2 read and the cDNA recovered from R1 of the same pair
  count once.
- By default a UMI seen in a single read pair counts (`pipeline.min_reads_per_umi: 1`).
- The number of read pairs behind a UMI reflects PCR duplication and sequencing depth. It
  doesn't say where the molecule came from: an ambient molecule and a molecule from an
  infected cell are amplified and sequenced alike. In the libraries checked so far,
  single-read-pair molecules showed no sign of being sequencing errors.
- A floor of 2 removes every UMI seen in 1 read pair, whatever its origin. In a shallow
  library that's most molecules, and a cell with many distinct molecules can drop out.
- A floor above 1 needs per-UMI read counts, which only BAM-counted libraries have. On a
  matrix-counted library (`v1`, `v2`, `v2.2` by default) a floor above 1 is a config error.
- `rebveal_diagnostics.json` → `read_support` shows how many cells would remain at a floor
  of 2, and notes when calls rest on single-read molecules. If that share is large and the
  library is deep, run the call at both floors and report both. The reasoning is in
  [read_support.md](read_support.md).

## At least 2 latency UMIs

A B cell is tested only if it carries 2 or more UMIs across the latency gene panel. This
floor is fixed in the caller. (`min_latency_umi` under `pipeline:` is accepted, has no
effect, and draws a warning when set to anything but 2.)

So a truly infected cell captured with a single latency molecule is never called. Quiet
latency (latency 0/I, a handful of transcripts per cell) is where this bites hardest, and
it's the main reason calls are a lower bound on infection.

Such a cell is still listed. It appears as `evidence_only`, or as `eber_candidate` when its
one molecule is a screened EBER molecule and `eber_policy` is `include`
(see [EBER candidates](#eber-candidates)). Neither is a call.

The header's evidence ladder shows how many cells sit at 1, 2, 3, 5 and 10+ EBV UMIs, so
you can see what the floor costs in your data.

## EBER

EBER1 and EBER2 are the most abundant EBV RNAs in an infected cell. They are also the
easiest to get wrong, so the default depends on the library, and you can override it.

| `eber_policy` | Effect |
|---|---|
| `exclude` (default for `v1`, `v2`, `v2.2`, `latency16`, `twist`) | EBER1/EBER2 are dropped from the latency panel. They don't count toward the 2-UMI floor or the test |
| `include` (default for `library_prep: none`) | EBER counts like any other latency gene. A cell with EBER and no other latency gene is labelled `EBER_only` |

Which is right depends on the library:

- **Primer-enriched and capture libraries:** EBER reads are often a bulk amplicon with no
  real cell barcode. `exclude` is the safe choice.
- **Standard gene expression libraries:** EBER is counted as evidence, and excluding it can
  remove most of the calls. That is why `include` is the default here. Counting it doesn't
  make every EBER molecule cell-derived. A cell still needs 2 latency molecules and must
  beat ambient to be called. A B cell with a single EBER molecule is reported as an
  `eber_candidate`, never as a call, and such cells are often ambient-compatible: in one
  clean library they were as frequent as the empty droplets predicted.

What rebveal does about it:

- If you set `exclude` on a standard library, it inspects each library's EBER reads after
  the build. If they look like real per-cell signal (20 or more barcodes, no single barcode
  dominating), the run **stops** and tells you to set `eber_policy: include`, or
  `eber_policy_ack: true` to keep excluding. Rerunning skips the finished alignment.
- With fewer than 20 EBER-carrying barcodes it can't judge, keeps `exclude`, and logs a warning.
- On matrix-counted builds (`v1`, `v2`, `v2.2`) the check can't run. The answer file
  carries a caveat saying the exclusion was not verified.
- The check runs the other way too. If the policy is `include` and a library's EBER reads
  look like a bulk amplicon, the run goes on (one very EBER-rich cell can fool the check),
  logs a warning, and the answer file gets a `# CAVEAT:` naming the libraries. EBER-based
  calls and candidates from those libraries are suspect. `eber_policy_ack: true` silences it.
- A config with `library_prep: none`, no `eber_policy`, and a sample that declares
  `library: eber` (or `twist`, `ebvseq`, or `enriched: true`) **stops at load**. The default
  would be `include`, and nobody chose that for an enriched library. Set `eber_policy`
  yourself.

**Set `eber_policy` deliberately for every EBER-enriched library and every standard
library, state it in your methods, and never compare rates across the two settings.**
`summary.json` records the policy, where it came from (`eber_policy_source`: `default`,
`config` or `cli`) and the genes dropped. The answer file's header carries the same in 1
line, for example `# eber_policy: include (default for library_prep: none)`.

### EBER candidates

With `eber_policy: include`, a B cell holding a single EBER molecule sits under the
2-molecule floor and is never tested. Since 1.18.0 the answer file marks those cells
`call == "eber_candidate"`, so they're visible without being counted.

A cell is an `eber_candidate` when all of these hold:

- it's a B cell, and it isn't already `high` or `filtered`;
- the effective `eber_policy` is `include` (`exclude` and `downweight` switch the tier off);
- the library was counted from the BAM, so each molecule's UMI and read count are known;
- it was never tested: fewer than 2 molecules on the latency panel;
- at least 1 of its EBER1/EBER2 molecules has 2 or more read pairs (or
  `min_reads_per_umi` read pairs, if that is higher) and passes the screen below.

An EBER molecule seen in a single read pair never makes a candidate, even at
`min_reads_per_umi: 1`. The R2 read and the R1 cDNA of one pair are 1 read pair.

The UMI screen rejects a molecule whose UMI:

- shares 8 or more bases in a row with the 10x template-switch oligo `TTTCTTATATGGG`
  (the real-data example is the UMI `TCTTATATGG`, a piece of the oligo read as a UMI);
- has a run of 6 or more of the same base;
- holds a base outside A, C, G and T;
- is also assigned to a non-EBER gene in the same cell. That is 1 molecule placed
  ambiguously, and it can't be counted as EBER.

A cell whose EBER molecules were all rejected stays `evidence_only`, and its `why` names
the UMI and the reason.

A candidate can hold other EBV molecules, as long as fewer than 2 are on the latency panel.
When it does, its `why` says how many (`also holds 30 EBV molecules off the latency
panel`). EBER plus a pile of lytic molecules reads more like debris than like quiet
latency, so check that number.

**A candidate is unconfirmed.** It was never tested against ambient, it has no `fdr`, and
it's in no count: `EBV+ CELLS`, the rate, `n_calls` and `positive_cells.csv` are the same
with the tier on and off. A single ambient EBER molecule that landed in a real, uninfected
B cell looks identical to a candidate. Nothing in the data can tell the two apart.

The header reports the tier directly under the rate:

```text
# EBV+ CELLS (call == high): 12 of 30,906 B cells
#   rate: 3.88 per 10,000 B cells
# EBER CANDIDATES (call == eber_candidate): 9
#   B cells holding EBER below the 2-molecule calling floor. They were never tested against ambient, are UNCONFIRMED, and are NOT in the EBV+ count above.
#   ambient context: 4 of 5,000 empty droplets (depth-table barcodes that are not cells, with 10 or more UMIs and at most a tenth of the depth of that sample's shallowest 1% of cells) hold an EBER molecule that passes the same screen. Expected from that rate alone among 30,906 B cells: 24.7. ...
```

The numbers in that example are made up to show the layout.

The ambient line is context. It counts how many empty droplets hold a screened EBER
molecule, and what that rate would give among your B cells. In the example the ambient rate
alone predicts more EBER-holding B cells than there are candidates, so those 9 could all be
ambient. It's a rough guide: a cell and an empty droplet don't take up ambient RNA at the
same rate.

What counts as an empty droplet is strict, and decided per sample. A barcode counts when:

- it's in the depth table, the metadata doesn't call it a cell, and it isn't excluded;
- it has 10 or more UMIs;
- its depth is at most a tenth of the 1st percentile of that sample's annotated cells'
  depth. A barcode as deep as a cell is a cell your metadata left out (a QC drop, say),
  and it would carry real EBER.

A sample with fewer than 100 such barcodes adds nothing. The rate pools the samples that
do, the projection uses only their B cells, and the line says how many samples it covers
when that isn't all of them. If no sample qualifies the line says `not measured`. That's
the outcome of every `rebveal run`, whose depth table lists cells only
(see [Know your library](#know-your-library)).

When `eber_policy` is `include` and the counts came from a matrix (no per-UMI read
support), the tier can't run, and the header says so on that line. Read support is judged
per sample, so a run that mixes the 2 kinds names the samples the tier skipped.

To switch the tier off, set `pipeline: {eber_candidates: false}` or pass
`rebveal call --no-eber-candidates`. The candidates are then written as `evidence_only`.
`summary.json` records `n_eber_candidates`.

To confirm a candidate you need evidence from outside this run: deeper sequencing of the
same library, an EBER-enriched library of the same cells, or EBER in situ on the sample.

## Latency labels

`latency_program` comes from fixed rules on which genes were seen in the cell:

| Label | Rule, roughly |
|---|---|
| `Latency_III` | EBNA2 or an EBNA3, plus LMP |
| `Latency_IIb` | EBNA2 or an EBNA3, no LMP |
| `Latency_II` | LMP without EBNA2 |
| `Latency_I` | EBNA1 without EBNA2, LMP or lytic genes |
| `EBER_only` | EBER and nothing else (only under `eber_policy: include`) |
| `Abortive_lytic`, `Lytic_late`, `Lat_III_Lytic`, `Mixed_latent_lytic` | lytic genes present, in various combinations |
| `Structural_only`, `Low_signal`, `Unresolved` | too little or too mixed to classify |

Single-cell capture is sparse. A cell in latency III that happened to yield 2 LMP1
molecules and nothing else is labelled `Latency_II`. Read the labels as "what was
captured", report their distribution across many cells, and avoid conclusions from one
cell's label. `Low_signal` and `Unresolved` are honest answers.

## Cell types

The built-in annotation scores 5 small marker panels (B, plasma, T, NK, monocyte) and takes
the highest. It's a default so that a first run works. It isn't publication-grade typing:
it has no doublet handling and no reference mapping.

For results you'll report, pass your own labels with `metadata:` and use `exclude` for
doublets and unplaceable cells ([getting_started.md](getting_started.md), step 5).

**Your table sets the denominator.** Every row of the metadata table is a cell, whether or
not Cell Ranger called that barcode in this sample. A row labelled B that isn't in the
sample still adds 1 to its B-cell count, and the rate drops accordingly. rebveal never
drops such rows. It stops when fewer than half of a sample's rows are among its Cell
Ranger cells, and between 50% and 90% it runs and writes a `# CAVEAT:` line into
`ebv_positive_cells.csv`. If you see that caveat, fix the table before you quote a rate.

## Primer pools: LMP2A in `v1` and `v2` is partly BNRF1

In the `v2` EBVseq pool, the oligo named LMP2A binds the BNRF1 3' UTR. A `v2` library
therefore doesn't enrich LMP2A. On the amplicon path (`build-pickle --enriched --panel v2`),
reads counted under that amplicon are BNRF1. Don't read LMP2A status from `v2` libraries.
The `v2.2` panel carries a redesigned LMP2A oligo. rebveal prints this caveat whenever the
`v2` panel file is loaded.

The `v2` panel file carries its own caveats, and rebveal prints each of them when the
panel is loaded. The `v2`, `v2.2` and `latency16` panel files aren't part of the public
package ([how to get them](pipeline.md#primer-panel-files)).

The `v1` pool has 2 LMP2 oligos. `LMP2_a` has no exact match in the reference (its best
match, at 4 mismatches, is at position 5,400, inside BNRF1) and is left out of the panel
file. `LMP2_b` maps to LMP2A. So treat LMP2A from `v1` libraries with caution too: part
of what that pool was meant to capture as LMP2A may be BNRF1.

## Results depend on the reference frame

rebveal ships two EBV coordinate frames: V01555.2 (what `fetch-index` gives you) and
NC_007605.1. They differ in sequence content, annotation, curated splice junctions and
masked regions. V01555.2 with its two extra contigs covers the BART region that plain
B95-8 lacks.

- Keep one frame for a whole study.
- Don't compare counts or rates across frames.
- Coordinates differ by a non-constant offset. Translate with the shipped chain file
  (`reference/v01555_to_nc007605.chain.tsv`), never with a flat shift.

Both packaged frames are type 1 EBV. In a type 2 infection expect undercounting at EBNA2
and the EBNA3s, the genes that differ most between types.

## Enriched and standard libraries aren't rate-comparable

A rate per 10,000 B cells is a property of the assay as much as of the donor. Enrichment
finds more EBV+ cells in the same droplets. The detection-floor model assumes capture finds
about 7.5 times as many as a standard library, a figure that rests on a single paired
library ([diagnostics.md](diagnostics.md)).

Compare rates only between libraries made with the same prep, counted the same way, and
aligned to the same frame. An enriched library also needs `paired_cellranger_dir` for a
trustworthy denominator.

## This run's own false-positive check

The header of `ebv_positive_cells.csv` reports how many non-B cells the chosen threshold
flagged. Read the wording:

- **measured**: non-B cells carried viral signal, were tested, and some number were flagged.
- **NOT TESTED**: no non-B cell carried a viral molecule, so the test never ran on a
  negative. The line gives an upper bound (exact 95% limit for 0 of n).
- **clamped**: every threshold missed the false-positive target, and the strictest was
  used. Treat that sample's calls with suspicion.

## What has and hasn't been validated

- The test suite and the smoke tiers check the software: wiring, reference resolution,
  counting rules, and the statistics on synthetic data.
- This repository holds no reproducible benchmark on real data against an independent
  truth set. See [benchmarks.md](benchmarks.md).
- 10x 3' support is tested on synthetic reads only.
- `library_prep: twist` is provisional. It uses a separate caller, needs an NC_007605
  index, writes a different `positive_cells.csv`, and doesn't produce `ebv_positive_cells.csv`.

Report rebveal results with the version, the index, `library_prep`, `eber_policy`, and the
evidence ladder from the answer file. That lets a reader judge the number.
