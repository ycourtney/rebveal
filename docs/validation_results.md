# Spike-in ladder: results

Scored against `validation_criteria.md`, which was committed before this run with no
results in it (`85bf9ec`). Two of its criteria turned out to be mis-specified; both are
recorded below and in that file rather than quietly rewritten.

## The run

Donor profiles pooled from 62 ANCA libraries, because each library alone has at most 2
positive donors, which cannot support a recall curve. 18 positive donors (3 or more
molecules) and 56 negative donors (empty droplets carrying a molecule). 20,000 barcodes
per spike level at 0, 0.001, 0.01 and 0.1, seed 0, `min_reads_per_umi: 1`, the shipped
default, and one config across all levels.

## Criterion 1, high-tier false positives at spike 0: PASS

**0 of 20,000.** Not one pure-ambient barcode was called `high`, at any spike level: every
`high` call in the whole ladder, 1,211 of them, is a true positive. The limit was 0.1%.

The `FPR_LOW` and `FPR_HIGH` constants in `_detection_floor.py` (0.13% to 0.16%) are
therefore safe as an upper bound on this donor pool, and conservative.

## Criterion 2, any-tier false positives at spike 0: MIS-SPECIFIED, not failed

100% of barcodes appear in `ebv_positive_cells.csv`, which the criterion called a failure.
The criterion could not have been met: negatives ARE empty-droplet profiles, so all 20,000
carry 1 to 3 molecules by construction and every one of them appears. 100% was guaranteed
before the run, and the specification error was knowable when the criterion was written.

What the criterion was reaching for is real and worth having. At spike 0, of 20,000 ambient-only
barcodes:

| tier | n | share |
| --- | --- | --- |
| `eber_candidate` | 5,017 | 25.1% |
| `evidence_only` | 14,983 | 74.9% |
| `high` | 0 | 0% |

So **a quarter of barcodes that carry ambient EBV reach `eber_candidate`**. That is
conditional on carrying ambient at all, which is the hardest negative available, not a
rate over all cells.

**Corrected after the second ladder (see below).** The 25.1% above is measured with no
non-B negatives, which is not how a real run behaves. With non-B negatives the figure is
**12.4%**, and that is the one to use for ANCA, whose runs fit on non-B cells in 60 of 62
libraries. At the depth-matched ambient rate of 1.14e-4 that predicts
1.14e-4 x 0.124 x 236,848 = **3.3 candidates against 9 observed**, and the Poisson 95%
interval on 9 observed is 4.1 to 24.4, so 3.3 sits BELOW it.

**Ambient alone does not account for the ANCA candidate tier.** Either some of those 9
cells are real, or something beyond ambient contributes. An earlier version of this file
claimed the two measurements agreed; that used the 25.1% from the ladder with no non-B
negatives and was wrong.

## Criterion 3, recall at 5 or more molecules: PASS

**1,113 of 1,396, or 79.7%.** The limit was 50%.

## Criterion 4, recall by molecule load

Pooled over all 2,220 positives recall is **54.5%**, which sits almost exactly on the 0.55
the detection-floor model assumes. That agreement is a coincidence and should not be
reported as a confirmation:

| molecules | positives | called `high` | recall |
| --- | --- | --- | --- |
| 1 | 225 | 0 | **0.0%** |
| 2 | 138 | 0 | **0.0%** |
| 3 to 4 | 461 | 98 | 21.3% |
| 5 to 9 | 399 | 116 | 29.1% |
| 10 or more | 997 | 997 | **100.0%** |

Recall is a step function, 0 below 3 molecules and 1 at 10 or more. A pooled figure is an
average over whatever load mix the ladder happened to use, so **0.55 is a property of the
donor mix, not of the caller.** Change the mix and the number moves while the caller is
untouched. That is the whole reason criterion 4 exists.

The pre-registered consequence for recall below 0.2 at 1 to 2 molecules is triggered, at
0.0%: the docs must say plainly that single-molecule and two-molecule cells are not called,
and `evidence_only` keeps its name.

This agrees with the ambient measurement from the other direction. Ambient says a
single-molecule cell cannot be distinguished from ambient; the ladder says the caller does
not call one anyway. The tier structure is doing what it claims.

## Criterion 5, monotonicity: PASS on calls

`high` calls rise 0, 9, 98, 1,104 across the four levels. Measured as written, on barcodes
appearing at any tier, it is 20,000 at every level and the criterion is vacuous, the same
specification error as criterion 2.

## Criterion 6, tier inversion: PASS, on a corrected reading

Recall in the 5 to 9 band reads 50.0% (n=2), 31.7% (n=41), 28.7% (n=356) as the spike
rises, and an earlier version of this file called that a real effect caused by defect C1.
It is not. Fisher's exact on the two larger levels gives **p = 0.717**, and the second
ladder returns the band **identically** (116 of 399, and the same figure at every spike
level) with non-B negatives in place. A cause that changes nothing when removed is not the
cause. The trend is sampling noise across donor draws.

## The second ladder: non-B negatives

`--nonb-frac 0.5` labels half the NEGATIVES as non-B cells, so the ambient null has a
population not under test instead of falling back to a trimmed fit on the cells under test
(defect C1). Only negatives are relabelled; a positive marked non-B would put an infected
profile into the population that defines the null.

| load | null = trimmed B cells | null = non-B cells |
| --- | --- | --- |
| 1 | 0.0% (225) | 0.0% (225) |
| 2 | 0.0% (138) | 0.0% (138) |
| 3 to 4 | 21.3% (461) | **44.3%** (461) |
| 5 to 9 | 29.1% (399) | 29.1% (399) |
| 10 or more | 100.0% (997) | 100.0% (997) |
| pooled | 54.5% | 59.3% |

So C1 does cost real recall, and it costs it **only in the 3 to 4 molecule band**, where it
more than halves it. High-tier false positives stay at 0 of 20,000 either way. The
`eber_candidate` share of ambient-only barcodes falls from 25.1% to 12.4%.

**And `ambient_null_measured` comes back TRUE for the first time, on all 4 samples**, with
160 to 198 non-B cells tested and the dispersion fitted from data rather than Poisson. That
matters beyond the ladder: it shows the measured path works end to end, so the flag reading
false on all 62 ANCA libraries is a fact about that cohort's cells, not a defect in the
code.

## Reproducing this

```
make benchmark RUN_DIR=/path/to/per-library-runs OUT_DIR=/path/to/out \
               DEPTHS=/path/to/depths NONB_FRAC=0.5
```

`RUN_DIR` holds one subdirectory per library with the files `rebveal call` reads. `DEPTHS`
is optional and adds droplets carrying no viral molecule, which is what gives the ambient
null a denominator. The target pools donors with `tools/merge_ladder_donors.py`, because a
single library rarely has enough, then builds the ladder. Run the caller on the result and
score it against its `truth.csv` following `validation_criteria.md`.

The donor data is not in this repository, so the figures above cannot be reproduced
exactly from a bare checkout. The procedure can, on your own runs, and that is what the
target is for.

## The ladder does not cover the splice path

Worth stating plainly, because the 0-false-positive result above invites the wrong
reading. The ladder is built from molecule counts, and the splice scanner needs BAMs, so
every ladder run logs `No splice data available` and `Splice-certain calls: 0`. **None of
the criteria above test the splice-certain tier.** A cell promoted by that tier is promoted
by a path the ladder never exercised.

What settles that tier is a direct count on real data, on two cohorts:

| cohort | barcodes with any canonical junction | reads on the latency junction | outcome |
| --- | --- | --- | --- |
| ANCA, 62 libraries | 7 | 31, 6, 5, 5, 4, 1, 1 | the tier promotes exactly **1** cell, the one with **1** read, 1 EBV molecule, ambient p 0.278 |
| CNS, 1 sample | 16 splice-certain | 13 carry 30 to 198 molecules; 2 more rest on 86 and 132 junction reads | the remaining 1 is a **non-B cell on a single read**, which the earlier call had as EBV-negative |

Both doubtful calls, in cohorts analysed years apart, are the single-read ones, and no
well-supported call falls below 4 reads. So 1.18.0 gates the tier at 2 reads on the
latency junction (`pipeline.min_latency_junction_reads`). Re-called across all 62 ANCA
libraries that moves exactly 1 cell of 19 `high` to `evidence_only` and leaves every other
call, including all 9 `eber_candidate`, untouched.

Gating on molecules instead would also discard the 2 CNS cells carrying 86 and 132 junction
reads, which are plainly real (same clone and same junctions as 13 well-supported cells).
The gate belongs on the quantity the tier actually asserts.

## What this does not establish

Everything in `validation_criteria.md` under limitations still holds. In particular the
donor profiles come from one cohort and one assay, so a bias shared by every barcode, such
as a mismapping artifact, is invisible here; a scrambled-reference decoy is the control for
that. And nothing here is a biological negative from a seronegative human.
