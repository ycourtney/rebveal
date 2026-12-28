# Reading `rebveal_diagnostics.json`

`rebveal run` writes `rebveal_diagnostics.json` next to its results. A count of EBV+ cells
can't be judged alone. This file answers 3 questions about it:

1. Was the denominator right?
2. Could this library have detected anything?
3. How much of the evidence rests on single reads?

Top-level layout:

```json
{
  "samples": {"S1": {"denominator": {...}, "detection_floor": {...}, "funnel": null, "ebv_cells": 4}},
  "read_support": {...},
  "warnings": ["..."]
}
```

Start with `warnings`. It lists every number in the run that needs a caveat.

## 1. `denominator`: how many cells, and who says so

```json
"denominator": {
  "n_cells": 32527,
  "source": "paired",
  "reliable": true,
  "provenance": "paired library cells (100% barcode overlap); enriched libraries cannot call their own cells",
  "barcode_overlap_with_pair": 1.0
}
```

| `source` | Meaning |
|---|---|
| `own` | the library's own Cell Ranger cell calls. Normal for a standard library |
| `paired` | the cell calls of the standard library from the same emulsion (`paired_cellranger_dir`) |
| `own_enriched_unreliable` | an enriched library's own cell calls, with no paired library given |

**If the library is enriched, set `paired_cellranger_dir`.** Enrichment removes most host
mRNA, and cell callers use host signal to tell a cell from an empty droplet. An enriched
library therefore undercounts its own cells. That is wrong twice over: the denominator is
too small, so the rate is inflated, and real cells get treated as empty droplets, so their
EBV molecules feed the ambient model.

```yaml
samples:
  - name: S1_EBV
    r1: /data/fastq/S1_EBV_R1.fastq.gz
    r2: /data/fastq/S1_EBV_R2.fastq.gz
    cellranger_dir: /data/cellranger/S1_EBV/outs
    paired_cellranger_dir: /data/cellranger/S1_GEX/outs    # same emulsion
```

Without it the run completes, `reliable` is `false`, and a warning names the sample. Treat
that rate as an upper bound.

## 2. `detection_floor`: could this library have found anything?

```json
"detection_floor": {
  "n_b_cells": 253,
  "observed": 0,
  "expected_low": 0.0,
  "expected_high": 0.1,
  "power_low": 0.0,
  "power_high": 0.05,
  "verdict": "underpowered",
  "interpretable_negative": false,
  "report": "UNDERPOWERED: 253 B cells give only 5% chance of DETECTING one EBV+ cell even at the disease rate. ..."
}
```

| `verdict` | What you may say |
|---|---|
| `observed_nonzero` | EBV+ cells were called |
| `informative_negative` | zero calls, and the library had power even at the low prior |
| `informative_at_disease_rate_only` | zero calls. Rules out a high burden, says nothing about ordinary carriage |
| `underpowered` | zero calls, and the library couldn't have found one. The zero carries no information |

**Report a zero as absence only when `interpretable_negative` is `true`.**

The model behind it is deliberately simple:

- prior frequency of EBV+ B cells: 1 to 30 per 10,000 (`_low` and `_high`)
- caller recall: 55%. Measured on the spike-in ladder (`docs/validation_results.md`):
  54.5% pooled over 2,220 transplanted positives. Treat the single number as close to
  meaningless anyway, because recall is a step function of molecule load: **0% at 1 or 2
  molecules, 21% at 3 to 4, 29% at 5 to 9, 100% at 10 or more.** The pooled figure
  describes the ladder's load mix rather than the caller, so a cohort of low-load cells is
  served badly by it. Pass a recall matched to the load you expect
- a standard (poly-dT) library is assumed to detect 7.5 times fewer EBV+ cells than a
  capture-enriched one. That ratio comes from a single paired library, with a confidence
  interval of 4.5 to 12.3
- "informative" means 80% power

B cells needed for 95% power under those assumptions (from `rebveal._detection_floor.b_cells_needed`):

| Library | At 1 per 10,000 | At 30 per 10,000 |
|---|---|---|
| enriched | 54,466 | 1,814 |
| standard | 406,905 | 13,562 |

The binding quantity is B cells assayed times assay sensitivity. Sequencing a small library
deeper doesn't change it.

The count is of **B cells**, read from `rebveal_metadata.csv`. If that file is missing,
`detection_floor` is `null`.

Limits of this section: the verdict doesn't fold in false positives, so `observed_nonzero`
alone doesn't rule out a false-positive explanation. Every input is an assumption from a
small amount of data. Use the verdict to catch underpowered zeros, and don't quote its
power figures as measurements.

## 3. `funnel`

`rebveal run` still writes `"funnel": null` at 1.18.0. The field is reserved for a read-level
breakdown of where EBV signal was lost (no reads, EBER only, no cell barcode, single-read
molecules, ambient only). The stage logic exists in `rebveal._ebv_funnel`, and the
pipeline doesn't populate it yet.

Until then, use the `why` column and the evidence ladder in `ebv_positive_cells.csv`, and
the `[zero-EBV]` log line for samples with no EBV reads.

## 4. `read_support`: how much rests on single reads

```json
"read_support": {
  "current_min_reads": 1,
  "singleton_fraction": 0.44,
  "by_threshold": {
    "1": {"molecules": 5170, "cells": 127, "is_current": true},
    "2": {"molecules": 2893, "cells": 96,  "is_current": false},
    "3": {"molecules": 1710, "cells": 71,  "is_current": false}
  }
}
```

(Illustrative numbers.) Each row shows what the run would have counted had a UMI needed
that many reads. A large drop from row 1 to row 2 means many calls rest on single-read
molecules. See [read_support.md](read_support.md) for what to do about it, and for why this
section is uninformative on matrix-counted libraries.

## 5. `warnings`

```json
"warnings": [
  "'S3': zero is NOT interpretable as absence (underpowered); ...",
  "'S1_EBV': denominator is not reliable -- own calls, NO paired library",
  "read-support: 127 cells at min_reads=1 vs 96 at >=2 (...)"
]
```

An empty list means every sample has a reliable denominator and no flagged result. If the
diagnostics step itself fails, the file is still written, with an `error` field and a
warning that says so.
