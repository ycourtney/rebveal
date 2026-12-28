# Pre-registered pass criteria for the spike-in ladder

Written and committed BEFORE the first ladder was run, so the thresholds below cannot be
chosen to fit the answer. The commit that adds this file carries no results. If a
criterion is changed later, the change and its reason belong in this file, above the
original, with both kept.

## Amendments after the first run (2026-12-26)

Recorded here rather than edited into the criteria, as this file requires. Results are in
`validation_results.md`.

- **Criteria 2 and 5 were mis-specified and could not be met or failed.** Both score
  barcodes "appearing in `ebv_positive_cells.csv` at any tier". Negatives in this ladder
  ARE empty-droplet profiles, so every one carries 1 to 3 molecules by construction and all
  20,000 appear at every spike level. Criterion 2 therefore reads 100% whatever the caller
  does, and criterion 5 is vacuous. Both were knowable before the run.
  Replacements, for the next ladder: criterion 2 becomes the share of ambient-only
  barcodes reaching `eber_candidate`, with no threshold pre-set because none had been
  measured; criterion 5 is scored on `high` calls.
- **Criterion 6 needs a load-matched form.** As written it tracks an individual positive
  across spike levels, but barcodes differ between levels, so it is not testable. Scored
  instead per molecule-load band.
- **The ladder has no non-B negatives.** The tool labels every synthetic barcode
  `is_b_cell=True`, so the ambient null falls back to a trimmed fit on the cells under
  test. That is the worst case for recall at high spike, not the usual one. The next
  ladder should label a share of barcodes non-B. This is a property of the instrument,
  not a criterion change.

## What is being measured

`tools/make_spikein_ladder.py` builds barcodes with known labels from real data. Positives
are the EBV gene profile of a real, strongly infected cell moved onto a fresh barcode.
Negatives are the profile of a real EMPTY DROPLET given a cell-level host depth, so a
negative is a cell that has seen ambient and is not infected. Reads, UMI structure and
gene composition are real throughout. Only the labels are constructed.

At spike 0 every call is a false positive, so the ladder reports recall and a
false-positive rate off the same runs, which is the whole point: a recall figure with no
FPR beside it cannot tell a real gain from a moved threshold.

## Criteria

Scored on 20,000 barcodes per spike level, spikes 0, 0.001, 0.01 and 0.1, seed fixed, the
SAME thresholds and config at every level.

1. **False positives, `high` tier.** At spike 0, at most 0.1% of barcodes called `high`
   (20 of 20,000). The code currently states a per-cell FPR of 0.13% to 0.16% from an
   earlier run; this criterion is deliberately tighter than that claim, so passing it
   means the claim is safe and failing it means the claim is not.
2. **False positives, all tiers.** At spike 0, at most 1% of barcodes appearing in
   `ebv_positive_cells.csv` at any tier. The low tiers are evidence, not calls, so they
   are allowed to be looser, but not unbounded.
3. **Recall, `high` tier.** Among positives carrying 5 or more molecules, at least 50%
   called `high`. The detection-floor model assumes 0.55, so this tests the assumption
   rather than restating it.
4. **Recall is reported per molecule load, not pooled.** Recall at 1, 2, 3 to 4, 5 to 9
   and 10 or more molecules, each with its denominator. A single pooled figure hides that
   recall on low-load cells has never been measured, which is the gap this exists to fill.
5. **Monotonicity.** Called cells must rise with the spike fraction at every step. A
   ladder that does not is measuring something other than the spike.
6. **No tier inversion.** No positive may be called `high` at a lower spike level and drop
   below `high` at a higher one with the same molecule load.

## Consequences, fixed in advance

- Criterion 1 fails: `FPR_LOW` and `FPR_HIGH` in `_detection_floor.py` are not defensible
  and are replaced by the measured figure, and the release waits for that change.
- Criterion 3 fails: the 0.55 `RECALL` constant is replaced by the measured value and
  every power figure in the docs is restated. If measured recall is below 0.3, the
  detection-floor verdicts are withdrawn rather than restated, because at that level a
  cohort zero carries almost no information and saying so with a number would mislead.
- Criterion 4 shows recall below 0.2 at 1 to 2 molecules: the docs must say plainly that
  single-molecule and two-molecule cells are near the limit of detection, and the
  `evidence_only` tier keeps its name.
- Criterion 5 or 6 fails: the ladder itself is suspect and nothing from it is reported
  until the cause is found.

## Limitations, stated in advance

- Donor profiles come from ONE library, so the ladder inherits that library's ambient
  composition and cannot see a bias shared by every barcode in the run, such as a
  mismapping artifact. A scrambled-reference decoy is the control for that and is not
  part of this.
- Negative donors are limited to the empty droplets of the donor library that carry a
  viral molecule, which is a small pool (tens of barcodes), sampled with replacement. The
  FPR this yields describes that pool, not every possible ambient profile.
- Transplanting a profile keeps its molecule counts and loses whatever made its host
  droplet physically different. A spiked barcode is not a sequenced cell.
- Nothing here is a biological negative from a seronegative human. No in-silico ladder can
  supply one.
