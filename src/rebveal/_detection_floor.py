"""What could this library have detected? A zero is meaningless without it.

rebveal reports what it found. Without this module it cannot say what it was
CAPABLE of finding, so a cohort zero gets written up as biology.

MEASURED ON THE 2026-08-08 RUN
------------------------------
The libraries of one low-prevalence cohort hold ~2,600-6,200 cells. At the healthy end of the
prevalence prior they expect **0.03 EBV+ cells**, so finding zero carries no
information at all. Those same libraries were sequenced to 94.6% saturation at
119,519 reads per cell: depth spent on an axis that cannot help, because
detection is bounded by CELLS ASSAYED x ASSAY SENSITIVITY x RECALL, never by
reads.

POWER HERE MEANS P(DETECTED), NOT P(EXISTS)
-------------------------------------------
``1-(1-rate)^n`` is the probability an EBV+ cell EXISTS among n B cells. The
verdict is read as "we would have found one", which additionally requires the
caller to detect it. Recall is ASSUMED to be 0.55, so the two differ badly: at
20,000 B cells the existence probability is 0.865 while the detection
probability is 0.667. Reporting the former licensed "we can exclude EBV carriage
in this cohort" on a library that had a one-in-three chance of missing it.
Recall is therefore folded into the effective rate for BOTH arms.

The 0.55 is an ASSUMPTION, not a measurement of this caller on real cells. It
comes from an in-silico spike-in ladder built from one library, which moves the
EBV profiles of strongly infected cells onto fresh barcodes. Neither the input
library nor the result table is in this repository, so it cannot be reproduced
from here, and recall on cells carrying only a few EBV molecules has never been
measured. Every power figure this module prints inherits that assumption.

THE DENOMINATOR IS B CELLS, NOT CELLS
-------------------------------------
The prior is per B cell. Feeding it a PBMC total silently overstates power by
roughly 8x. This module takes ``n_b_cells`` and will not infer it.

WHAT THIS DELIBERATELY DOES NOT DO
----------------------------------
It does not model false positives inside the verdict. At 0.13-0.16% FPR over
32,527 cells the expected false positives are 42-52, which exceeds the entire
plausible true range at the healthy end of the prior, so ``OBSERVED_NONZERO``
is named for what it is and the expected FP count is printed beside the
observation rather than folded into a claim of biology.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from enum import Enum
from typing import Tuple

logger = logging.getLogger(__name__)

__all__ = [
    "FPR_HIGH",
    "FPR_LOW",
    "INFORMATIVE_POWER",
    "PREVALENCE_HIGH",
    "PREVALENCE_LOW",
    "RECALL",
    "SENSITIVITY_RATIO_CAPTURE_VS_POLYDT",
    "SENSITIVITY_RATIO_CI",
    "DetectionFloor",
    "Verdict",
    "b_cells_needed",
    "detection_floor",
    "limit_of_detection",
]

#: EBV+ per B cell in ANY human. There are no human negative controls, so a
#: cohort zero is a detection failure until power says otherwise.
#: NEVER use the 1-50/10^6 figure from Khan 1996; it does not describe this assay.
PREVALENCE_LOW: float = 1 / 10_000
PREVALENCE_HIGH: float = 30 / 10_000

#: Recall of the caller, as a SINGLE NUMBER. An EBV+ cell must be PRESENT and
#: DETECTED. Measured on the spike-in ladder of docs/validation_results.md:
#: 54.5% pooled over 2,220 transplanted positives, which lands on the 0.55 this
#: has always carried.
#:
#: ⚠️ That agreement is a COINCIDENCE and a pooled recall is close to
#: meaningless here, because recall is a step function of molecule load:
#:
#:     1 molecule    0.0%  (225 positives)
#:     2 molecules   0.0%  (138)
#:     3-4          21.3%  (461)
#:     5-9          29.1%  (399)
#:     10+         100.0%  (997)
#:
#: So 0.55 describes the LADDER'S LOAD MIX, not the caller. Change the mix and
#: it moves while the caller is untouched. Every power figure in this module
#: inherits that, which is why its verdicts are guides and not measurements.
#: Pass `recall=` to use a figure matched to the load you actually expect.
RECALL: float = 0.55

#: Measured per-cell false-positive rate, reported as a range.
FPR_LOW: float = 0.0013
FPR_HIGH: float = 0.0016

#: EBV+ cells recovered by capture vs poly-dT on the SAME droplets.
#: One donor's paired libraries, 32,527 shared cells: capture 127, poly-dT 17.
#:
#: ⚠️ ONE donor, n=17 in the smaller arm. Wilson CI on 127/144 gives a ratio
#: interval of [4.53, 12.33] -- a 2.7x span on the number that decides whether a
#: poly-dT-only cohort is answerable (135,613 vs 369,325 B cells for 95% power).
#: It is also NOT a constant: poly-dT preferentially misses LOW-LOAD cells, so
#: the ratio shrinks toward 1 on lytic/latency-III-heavy samples and grows on
#: latency 0/I cohorts. Applying this single-donor ratio to a naive-repertoire
#: cohort transports the estimate across the axis it depends on. Override via
#: `detection_floor(..., sensitivity_ratio=...)`.
SENSITIVITY_RATIO_CAPTURE_VS_POLYDT: float = 127 / 17
SENSITIVITY_RATIO_CI: Tuple[float, float] = (4.53, 12.33)

#: A zero is only worth interpreting if detection was likely.
INFORMATIVE_POWER: float = 0.80


class Verdict(Enum):
    """What this library's result actually licenses you to say."""

    #: EBV+ cells were observed. Deliberately NOT called "positive": at this
    #: prevalence expected false positives can exceed the true range, so the
    #: observation is a count, not yet a biological claim.
    OBSERVED_NONZERO = "observed_nonzero"
    #: Zero, with detection power at BOTH ends of the prior.
    INFORMATIVE_NEGATIVE = "informative_negative"
    #: Zero, powered only against a disease-level rate. Cannot exclude carriage.
    INFORMATIVE_AT_DISEASE_RATE_ONLY = "informative_at_disease_rate_only"
    #: Zero, and the library could not have detected a positive anyway.
    UNDERPOWERED = "underpowered"


@dataclass(frozen=True)
class DetectionFloor:
    """Detectability of one library, reported alongside its calls."""

    n_b_cells: int
    observed: int
    capture_enriched: bool
    expected_low: float
    expected_high: float
    power_low: float
    power_high: float
    sensitivity_ratio: float
    expected_fp_low: float
    expected_fp_high: float

    @property
    def verdict(self) -> Verdict:
        if self.observed > 0:
            return Verdict.OBSERVED_NONZERO
        if self.power_high < INFORMATIVE_POWER:
            return Verdict.UNDERPOWERED
        if self.power_low < INFORMATIVE_POWER:
            return Verdict.INFORMATIVE_AT_DISEASE_RATE_ONLY
        return Verdict.INFORMATIVE_NEGATIVE

    @property
    def is_interpretable_negative(self) -> bool:
        """True only when a zero here may be reported as absence of signal."""
        return self.verdict is Verdict.INFORMATIVE_NEGATIVE

    @property
    def report(self) -> str:
        """One line to print next to the call. Names the denominator, always."""
        assay = "capture-enriched" if self.capture_enriched else "poly-dT"
        scaled = "" if self.capture_enriched else (
            f", divided by {self.sensitivity_ratio:.1f} because a standard "
            "poly-dT library detects that many times fewer EBV+ cells than a "
            "capture-enriched one")
        return (
            f"{self.observed} EBV+ among {self.n_b_cells:,} B cells ({assay}); "
            f"expected {self.expected_low:.2f}-{self.expected_high:.2f} DETECTED "
            f"(assumes {PREVALENCE_LOW * 1e4:.0f}-{PREVALENCE_HIGH * 1e4:.0f} "
            f"EBV+ cells per 10,000 B cells, of which the caller detects "
            f"{RECALL:.0%}{scaled}); "
            f"expected false positives {self.expected_fp_low:.1f}-"
            f"{self.expected_fp_high:.1f}; "
            f"power {self.power_low:.0%}/{self.power_high:.0%} "
            f"-> {self.verdict.value}")


def _effective_rate(rate: float, capture_enriched: bool,
                    sensitivity_ratio: float) -> float:
    """Prevalence scaled by what the assay AND the caller can actually see.

    Recall applies to both arms: an EBV+ cell must be present, captured, and
    then called. The sensitivity ratio applies only to poly-dT, and models its
    lower per-cell capture as an independent Bernoulli thinning.
    """
    r = rate * RECALL
    return r if capture_enriched else r / sensitivity_ratio


def b_cells_needed(rate: float, power: float = 0.95,
                   capture_enriched: bool = True,
                   sensitivity_ratio: float = SENSITIVITY_RATIO_CAPTURE_VS_POLYDT) -> float:
    """B cells required for `power` probability of DETECTING at least one.

    Args:
        rate: EBV+ per B cell (before recall and assay scaling).
        power: Desired detection probability.
        capture_enriched: False applies the poly-dT sensitivity penalty.
        sensitivity_ratio: Capture-vs-poly-dT ratio; see the module constant's
            caveats before relying on the default.

    Returns:
        Required B cells. Larger than the naive figure because recall < 1.
    """
    if not 0 < rate < 1:
        raise ValueError(f"rate must be in (0,1), got {rate}")
    if not 0 < power < 1:
        raise ValueError(f"power must be in (0,1), got {power}")
    eff = _effective_rate(rate, capture_enriched, sensitivity_ratio)
    return math.log(1 - power) / math.log(1 - eff)


def limit_of_detection(n_b_cells: int, power: float = 0.80,
                       capture_enriched: bool = True,
                       sensitivity_ratio: float = SENSITIVITY_RATIO_CAPTURE_VS_POLYDT,
                       against_background: bool = True,
                       fpr: float = FPR_HIGH) -> float:
    """Lowest EBV+ per-B-cell prevalence this library could detect at `power`.

    ⚠️ NOT reported in the primary output, deliberately. This is a modelling
    layer on top of the measured FPR: a normal approximation to a one-sided
    Poisson test, assuming the false-positive rate is known exactly and is
    homogeneous across cells. It is useful for study DESIGN ("how many B cells
    would I need?"), not for qualifying a result. The answer file quotes the
    expected false-positive count instead, which is plain arithmetic.

    The inverse of :func:`b_cells_needed`.
    `detection_floor` reports power at an ASSUMED prevalence, which requires a
    disease prior the user of a different cohort has no basis for. An LOD needs
    no prior: it answers the question a zero actually raises -- "how low would
    the true prevalence have to be for this result to be unsurprising?"

    Args:
        n_b_cells: B cells assayed. NOT total cells; the prior is per B cell and
            a PBMC total overstates sensitivity by roughly 8x.
        power: Detection probability the limit is quoted at.
        capture_enriched: False applies the poly-dT sensitivity penalty.
        sensitivity_ratio: See the module constant's caveats. It rests on ONE
            donor with n=17 in the smaller arm (CI 4.53-12.33), so quote the
            interval rather than this point estimate when it matters.

    Returns:
        Prevalence as a fraction of B cells. Multiply by 10,000 for the per-10K
        units this project reports in.

    Raises:
        ValueError: If `n_b_cells` < 1 or `power` is outside (0,1).
    """
    if n_b_cells < 1:
        raise ValueError(f"n_b_cells must be >= 1, got {n_b_cells}")
    if not 0 < power < 1:
        raise ValueError(f"power must be in (0,1), got {power}")
    if not against_background:
        eff = 1.0 - (1.0 - power) ** (1.0 / n_b_cells)
        rate = eff / RECALL
        return rate if capture_enriched else rate * sensitivity_ratio

    # FALSE POSITIVES SCALE WITH N TOO. "Detect >= 1 true cell" stops being a
    # detection criterion once the expected FP count exceeds 1, which at
    # FPR_HIGH happens at only ~625 B cells -- i.e. for essentially every real
    # library. The question becomes whether the observed count EXCEEDS the
    # false-positive background, a one-sided Poisson test, and the limit then
    # scales as 1/sqrt(N) rather than 1/N. Pooling 16 libraries improves the
    # limit ~4x, not 16x.
    #
    # Normal approximation to the Poisson; it degrades when lambda_fp is small
    # (a few hundred B cells), where the naive arm is the better guide anyway.
    lam_fp = fpr * n_b_cells
    z_alpha, z_beta = 1.645, _z_for_power(power)
    lam = max(1e-9, z_alpha * math.sqrt(lam_fp))
    for _ in range(200):                       # fixed point; converges in ~10
        lam = z_alpha * math.sqrt(lam_fp) + z_beta * math.sqrt(lam_fp + lam)
    rate = lam / (n_b_cells * RECALL)
    return rate if capture_enriched else rate * sensitivity_ratio


def _z_for_power(power: float) -> float:
    """Normal quantile for a one-sided test at `power`. Table, not scipy."""
    table = {0.50: 0.000, 0.80: 0.842, 0.90: 1.282, 0.95: 1.645, 0.99: 2.326}
    best = min(table, key=lambda k: abs(k - power))
    return table[best]


def detection_floor(n_b_cells: int, observed: int,
                    capture_enriched: bool = True,
                    sensitivity_ratio: float = SENSITIVITY_RATIO_CAPTURE_VS_POLYDT
                    ) -> DetectionFloor:
    """What this library could have detected, and what its result licenses.

    Args:
        n_b_cells: B cells assayed. NOT total cells -- the prior is per B cell,
            and a PBMC total overstates power by roughly 8x.
        observed: EBV+ B cells called.
        capture_enriched: True for TWIST/EBVseq. Poly-dT has its effective
            prevalence divided by `sensitivity_ratio`.
        sensitivity_ratio: See `SENSITIVITY_RATIO_CAPTURE_VS_POLYDT`; it is one
            donor with a [4.53, 12.33] CI and is load-dependent.

    Returns:
        A :class:`DetectionFloor`. Print ``report`` next to every call, and
        never report a zero as absence unless ``is_interpretable_negative``.

    Raises:
        ValueError: If there are no B cells, or observed is negative. Both are
            refusals to guess: power over an empty denominator is undefined,
            not small.
    """
    if n_b_cells <= 0:
        raise ValueError(
            "cannot compute a detection floor with no B cells: the prevalence "
            "prior is per B cell, so an empty denominator makes power undefined")
    if observed < 0:
        raise ValueError(f"observed must be >= 0, got {observed}")

    lo = _effective_rate(PREVALENCE_LOW, capture_enriched, sensitivity_ratio)
    hi = _effective_rate(PREVALENCE_HIGH, capture_enriched, sensitivity_ratio)
    floor = DetectionFloor(
        n_b_cells=n_b_cells, observed=observed, capture_enriched=capture_enriched,
        expected_low=n_b_cells * lo, expected_high=n_b_cells * hi,
        power_low=1 - (1 - lo) ** n_b_cells,
        power_high=1 - (1 - hi) ** n_b_cells,
        sensitivity_ratio=sensitivity_ratio,
        expected_fp_low=n_b_cells * FPR_LOW, expected_fp_high=n_b_cells * FPR_HIGH,
    )
    if floor.verdict is Verdict.UNDERPOWERED:
        logger.warning(
            "UNDERPOWERED: %d B cells give only %.0f%% chance of DETECTING one "
            "EBV+ cell even at the disease rate. This zero is not evidence of "
            "absence; %s B cells would be needed for 95%% power.",
            n_b_cells, 100 * floor.power_high,
            f"{b_cells_needed(PREVALENCE_HIGH, capture_enriched=capture_enriched, sensitivity_ratio=sensitivity_ratio):,.0f}")
    if floor.observed and floor.observed <= floor.expected_fp_high:
        logger.warning(
            "%d EBV+ cells is within the expected false-positive range "
            "(%.1f-%.1f at %.2f-%.2f%% FPR over %d B cells): the observation "
            "does not by itself establish infection.",
            floor.observed, floor.expected_fp_low, floor.expected_fp_high,
            100 * FPR_LOW, 100 * FPR_HIGH, n_b_cells)
    return floor
