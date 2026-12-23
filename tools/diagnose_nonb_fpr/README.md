# non-B false-positive diagnosis

`freeze_sets.py` freezes a positive and a non-B set to `frozen_sets.json`;
`read_provenance.py` reads that file back and reports per-cell read support.

## Why no frozen set ships here

A set frozen on 2026-08-04 turned out to be unusable as ground truth: its "real
positives" and its non-B "false positives" had statistically indistinguishable
evidence profiles, so it could not discriminate anything. Regenerate your own
with `freeze_sets.py` against a run you trust.

Any figure derived from that set -- in particular a non-B false-positive rate of
0.017% -- is retracted and must not be quoted.
