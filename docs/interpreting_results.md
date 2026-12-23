# Interpreting results

What a rebveal call means, and where it stops meaning anything. Read this before a number
goes into a figure or a paper.

Each point below is how the code behaves at 1.17.4.

## What a call is

rebveal tests **B cells**. For each one it asks whether the cell carries more EBV latency
transcripts than ambient RNA would put there, given the cell's sequencing depth. Ambient is
modelled per sample, from empty droplets and from non-B cells. Calls are FDR-controlled
within each sample (Benjamini-Hochberg, default 0.01).

Consequences:

- Non-B cells are the negative reference. EBV in T cells, NK cells or epithelial cells is never called.
- The cell-type labels decide the denominator and the negatives. Wrong labels move every number.
- A call says "more EBV than ambient explains". It says nothing certain about viral load.

## The `call` column

`ebv_positive_cells.csv` has one row per B cell with any EBV molecule.

| `call` | Meaning | Use |
|---|---|---|
| `high` | an EBV+ call. Either `tier` is `T3` (passed the significance test and has a coherent latency composition) or `tier` is `splice` (carries a latency-diagnostic splice junction, whatever the test said) | your EBV+ cells. Each is also a row of `positive_cells.csv` |
| `filtered` | significant, then removed by the composition filter (late-lytic-dominant, or a single locus) | may be real lytic cells or ambient lytic debris; the data can't separate them |
| `evidence_only` | carries EBV molecules, reached no call | **not a call.** Listed so you can see what sits below the bar. Don't count these rows as EBV+ cells |

Those are the only 3 values. Each cell has one row, and the `why` column says in words what
put it there. The header says the same thing in its second line: `EBV+ CELLS (call == high):
N of M B cells`.

The count columns:

| Column | Meaning |
|---|---|
| `n_ebv_umi` | distinct EBV molecules (UMIs) in the cell, on any gene |
| `n_latency_umi` | distinct molecules on the latency gene panel. A molecule in exons shared by LMP2A and LMP2B counts once, so this never exceeds `n_ebv_umi`. Filled for `call == "high"` rows only |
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
| `ebv_positive_cells.csv` | `call` | `high`, `filtered`, `evidence_only` | is this cell an EBV+ call? |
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

The detection-floor model uses fixed assumptions (55% recall, a 1 to 30 per 10,000 prior).
Treat its power figures as rough guides.

## Count molecules

The unit of evidence is the UMI (one molecule). Read counts measure amplification.

- Every count rebveal reports is in UMIs.
- By default a UMI seen in a single read counts (`pipeline.min_reads_per_umi: 1`). In a
  deeply sequenced library a single-read UMI is more likely a sequencing error. In a
  shallow one most real molecules are single-read.
- A floor of 2 removes every single-read UMI, errors and real molecules alike.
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

So a truly infected cell captured with a single latency molecule is never called. It
appears as `evidence_only`. Quiet latency (latency 0/I, a handful of transcripts per cell)
is where this bites hardest, and it's the main reason calls are a lower bound on infection.

The header's evidence ladder shows how many cells sit at 1, 2, 3, 5 and 10+ EBV UMIs, so
you can see what the floor costs in your data.

## EBER

EBER1 and EBER2 are the most abundant EBV RNAs in an infected cell. They are also the
easiest to get wrong, so rebveal makes you choose.

| `eber_policy` | Effect |
|---|---|
| `exclude` (default) | EBER1/EBER2 are dropped from the latency panel. They don't count toward the 2-UMI floor or the test |
| `include` | EBER counts like any other latency gene. A cell with EBER and no other latency gene is labelled `EBER_only` |

Which is right depends on the library:

- **Primer-enriched and capture libraries:** EBER reads are often a bulk amplicon with no
  real cell barcode. `exclude` is the safe choice.
- **Standard gene expression libraries:** EBER reads can be real per-cell signal, and
  excluding them can remove most of the calls.

What rebveal does about it:

- On standard libraries it inspects each library's EBER reads after the build. If they
  look like real per-cell signal (20 or more barcodes, no single barcode dominating) while
  the policy is `exclude`, the run **stops** and tells you to set `eber_policy: include`, or
  `eber_policy_ack: true` to keep excluding. Rerunning skips the finished alignment.
- With fewer than 20 EBER-carrying barcodes it can't judge, keeps `exclude`, and logs a warning.
- On matrix-counted builds (`v1`, `v2`, `v2.2`) the check can't run. The answer file
  carries a caveat saying the exclusion was not verified.

**Set `eber_policy` deliberately for every EBER-enriched library and every standard
library, state it in your methods, and never compare rates across the two settings.**
`summary.json` records the policy and the genes dropped.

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
