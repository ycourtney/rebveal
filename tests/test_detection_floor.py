"""A zero must never be reportable without the power behind it.

THE FAILURE THIS PREVENTS
-------------------------
rebveal reports what it found and cannot say what it was CAPABLE of finding, so
a cohort zero gets written up as biology. Measured on the 2026-08-08 run:

  * Libraries in one small-input cohort hold ~2,600-6,200 cells. At the healthy end of the
    prior they expect **0.03 EBV+ cells**. Finding zero there carries no
    information whatsoever.
  * The same libraries were sequenced to 94.6% saturation at 119,519 reads per
    cell. Depth was spent on an axis that cannot help: detection is bounded by
    CELLS ASSAYED x ASSAY SENSITIVITY, never by reads.

95% power needs ~30,000 B cells at the healthy rate (1/10K) and ~1,000 at the
disease rate (30/10K). Capture enrichment recovers 7.5x more EBV+ cells than
poly-dT from identical droplets (one paired library, same cells), so a
poly-dT-only cohort needs ~7.5x the cells for the same power.

THE B-CELL DENOMINATOR
----------------------
The prior is per B CELL. Applying it to a total-cell count silently overstates
power by ~8x on PBMC. The API therefore takes ``n_b_cells`` and refuses to guess
from a PBMC total unless a fraction is passed explicitly.
"""

from __future__ import annotations

import math

import pytest

from rebveal._detection_floor import (
    PREVALENCE_HIGH,
    PREVALENCE_LOW,
    SENSITIVITY_RATIO_CAPTURE_VS_POLYDT,
    Verdict,
    b_cells_needed,
    detection_floor,
)


class TestPower:
    def test_power_rises_with_cells(self):
        lo = detection_floor(n_b_cells=100, observed=0)
        hi = detection_floor(n_b_cells=100_000, observed=0)
        assert hi.power_high > lo.power_high

    def test_expected_counts_are_prior_times_recall(self):
        """Expected DETECTED, not expected present: recall ~55% applies."""
        from rebveal._detection_floor import RECALL
        f = detection_floor(n_b_cells=10_000, observed=0)
        assert f.expected_low == pytest.approx(10_000 * PREVALENCE_LOW * RECALL)
        assert f.expected_high == pytest.approx(10_000 * PREVALENCE_HIGH * RECALL)

    def test_power_formula_is_one_minus_miss_probability(self):
        from rebveal._detection_floor import RECALL
        n = 5_000
        f = detection_floor(n_b_cells=n, observed=0)
        assert f.power_high == pytest.approx(1 - (1 - PREVALENCE_HIGH * RECALL) ** n)

    def test_b_cells_needed_exceeds_the_naive_targets_because_of_recall(self):
        """The naive figures (29,956 / 997) assumed perfect recall."""
        assert b_cells_needed(PREVALENCE_LOW) > 29_956
        assert b_cells_needed(PREVALENCE_HIGH) > 997


class TestVerdicts:
    def test_an_observation_is_reported_as_an_observation(self):
        assert detection_floor(n_b_cells=1_000, observed=3).verdict is Verdict.OBSERVED_NONZERO

    def test_tiny_library_zero_is_underpowered_not_negative(self):
        """A 2,112-cell library with ~253 B cells. A zero there means nothing."""
        f = detection_floor(n_b_cells=253, observed=0)
        assert f.verdict is Verdict.UNDERPOWERED
        assert f.is_interpretable_negative is False

    def test_large_library_zero_is_informative(self):
        f = detection_floor(n_b_cells=200_000, observed=0)
        assert f.verdict is Verdict.INFORMATIVE_NEGATIVE
        assert f.is_interpretable_negative is True

    def test_middling_library_is_informative_only_against_disease_rate(self):
        f = detection_floor(n_b_cells=4_000, observed=0)
        assert f.verdict is Verdict.INFORMATIVE_AT_DISEASE_RATE_ONLY
        assert f.is_interpretable_negative is False


class TestAssaySensitivity:
    def test_polydt_needs_more_cells_than_capture_for_equal_power(self):
        """Capture finds 7.5x more EBV+ cells from identical droplets, so a
        poly-dT library at the same cell count has materially less power."""
        cap = detection_floor(n_b_cells=3_000, observed=0, capture_enriched=True)
        pdt = detection_floor(n_b_cells=3_000, observed=0, capture_enriched=False)
        assert cap.power_high > pdt.power_high

    def test_sensitivity_ratio_is_the_measured_value(self):
        assert SENSITIVITY_RATIO_CAPTURE_VS_POLYDT == pytest.approx(7.5, rel=0.05)

    def test_polydt_effective_rate_is_scaled_down(self):
        pdt = detection_floor(n_b_cells=10_000, observed=0, capture_enriched=False)
        cap = detection_floor(n_b_cells=10_000, observed=0, capture_enriched=True)
        assert pdt.expected_high < cap.expected_high


class TestRefusalToGuess:
    def test_zero_b_cells_is_an_error_not_a_zero_rate(self):
        with pytest.raises(ValueError, match="no B cells"):
            detection_floor(n_b_cells=0, observed=0)

    def test_negative_observed_is_rejected(self):
        with pytest.raises(ValueError):
            detection_floor(n_b_cells=100, observed=-1)

    def test_report_names_the_denominator_so_it_cannot_be_misread(self):
        f = detection_floor(n_b_cells=1_234, observed=0)
        assert "1,234" in f.report or "1234" in f.report
        assert "B cell" in f.report


class TestRecallIsFoldedIn:
    """W1: power must be P(DETECTED), not P(exists).

    `1-(1-rate)^n` is the probability an EBV+ cell EXISTS among n B cells. The
    verdict is read as "we would have found one", which additionally requires
    the caller to detect it -- measured recall ~55%. Without recall, a
    20,000-B-cell capture library returned `informative_negative` at true power
    0.67, licensing "we can exclude EBV carriage in this cohort".
    """

    def test_recall_lowers_power(self):
        from rebveal._detection_floor import RECALL
        assert 0 < RECALL < 1
        f = detection_floor(n_b_cells=20_000, observed=0, capture_enriched=True)
        naive = 1 - (1 - PREVALENCE_LOW) ** 20_000
        assert f.power_low < naive

    def test_twenty_thousand_b_cells_is_no_longer_an_informative_negative(self):
        f = detection_floor(n_b_cells=20_000, observed=0, capture_enriched=True)
        assert f.verdict is not Verdict.INFORMATIVE_NEGATIVE

    def test_b_cells_needed_accounts_for_recall(self):
        """The published ~29,956 assumed perfect recall; the real number is
        higher because half the true positives are missed."""
        assert b_cells_needed(PREVALENCE_LOW) > 29_956


class TestFalsePositivesAreSurfaced:
    """W4: `positive` is the most quotable string in this module."""

    def test_verdict_does_not_claim_biology(self):
        f = detection_floor(n_b_cells=1_000, observed=3)
        assert f.verdict is Verdict.OBSERVED_NONZERO

    def test_report_carries_expected_false_positives(self):
        """At 0.13-0.16% FPR over 32,527 cells, FPs are 42-52 -- more than the
        whole plausible true range at the healthy end."""
        f = detection_floor(n_b_cells=32_527, observed=127)
        assert "false positive" in f.report.lower()


class TestSensitivityRatioIsParameterised:
    """W2: one donor, n=17, CI [4.53, 12.33]. It must not be a silent constant."""

    def test_ratio_is_overridable(self):
        lo = detection_floor(n_b_cells=5_000, observed=0,
                             capture_enriched=False, sensitivity_ratio=4.53)
        hi = detection_floor(n_b_cells=5_000, observed=0,
                             capture_enriched=False, sensitivity_ratio=12.33)
        assert lo.power_high > hi.power_high

    def test_ci_is_exported_for_callers_that_need_it(self):
        from rebveal._detection_floor import SENSITIVITY_RATIO_CI
        assert SENSITIVITY_RATIO_CI[0] < SENSITIVITY_RATIO_CAPTURE_VS_POLYDT < SENSITIVITY_RATIO_CI[1]
