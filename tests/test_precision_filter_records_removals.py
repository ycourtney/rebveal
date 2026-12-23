"""The precision filter must say WHICH calls it removed, not just how many.

On one hybrid-capture library the filter removed 84% of T3 calls. All had
already passed the FDR-controlled significance test; they were dropped for
COMPOSITION (late-lytic-dominant, or resting on a single latency locus), which
is a statement about programme, not about whether the cell carries EBV.

`summary.json` recorded `n_removed: 37` and nothing else. `positive_cells.csv`
held only the 7 survivors. So the 37 were unrecoverable without re-running the
entire library with the filter disabled -- 82 libraries' worth of compute to
answer "were those real?".

That matters because the two populations inside those 37 are different things:

  - ambient lytic debris          -> genuine false positives, correctly removed
  - lytically infected cells      -> real EBV+, removed by design

The filter cannot separate them, so the user has to be able to. A filter that
discards 84% of candidates without naming them is not auditable.
"""

from __future__ import annotations

import pytest

from rebveal._precision_filter import PrecisionFilterConfig, apply_precision_filter


LATENCY = ["EBNA1", "LMP1", "LMP2A", "EBNA-LP_locus", "BYRF1_EBNA2",
           "RPMS1", "A73", "BARF0"]
# Real late/structural lytic genes; the filter stands down below 5 of them
# because without a lytic denominator the latency-vs-late ratio is undefined.
LATE_LYTIC = ["BALF4", "BARF1", "BBRF1", "BBRF2", "BBRF3", "BDLF1"]
ALL_GENES = LATENCY + LATE_LYTIC


def _counts_fn(table):
    def f(key):
        return table.get(key)
    return f


class TestRemovalsAreRecorded:
    def _run(self):
        called = {("s1", "latent"), ("s1", "lytic"), ("s1", "single")}
        table = {
            # two latency loci, no late-lytic -> kept
            ("s1", "latent"): {"LMP1": 5.0, "LMP2A": 4.0},
            # late-lytic dominant -> removed
            ("s1", "lytic"): {"BALF4": 20.0, "BARF1": 11.0, "LMP1": 1.0},
            # one latency locus only -> removed
            ("s1", "single"): {"EBNA1": 9.0},
        }
        return apply_precision_filter(
            called, _counts_fn(table), PrecisionFilterConfig(enabled=True),
            ALL_GENES)

    def test_the_filter_still_removes_what_it_should(self):
        kept, report = self._run()
        assert ("s1", "latent") in kept
        assert report.n_removed == 2

    def test_report_names_the_removed_cells(self):
        _, report = self._run()
        removed = {k for k, _ in report.removed}
        assert removed == {("s1", "lytic"), ("s1", "single")}, (
            "the filter reports a COUNT of removals but not WHICH cells, so "
            "37 statistically-significant calls became unrecoverable")

    def test_each_removal_carries_a_reason(self):
        _, report = self._run()
        reasons = {k[1]: why for k, why in report.removed}
        assert "late" in reasons["lytic"].lower()
        assert "loc" in reasons["single"].lower()

    def test_removals_reach_the_json(self):
        _, report = self._run()
        d = report.to_dict()
        assert "removed" in d
        assert len(d["removed"]) == 2
        assert all("cell" in r and "reason" in r for r in d["removed"])

    def test_kept_cells_are_not_listed_as_removed(self):
        _, report = self._run()
        assert ("s1", "latent") not in {k for k, _ in report.removed}

    def test_disabled_filter_records_no_removals(self):
        called = {("s1", "a")}
        kept, report = apply_precision_filter(
            called, _counts_fn({("s1", "a"): {"LMP1": 3.0}}),
            PrecisionFilterConfig(enabled=False), ALL_GENES)
        assert kept == called
        assert not report.removed
