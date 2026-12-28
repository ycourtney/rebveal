#!/usr/bin/env python3
"""
rEBVeal EBV calling: unified tiered caller.

Combines a deviance-decomposition test with a canonical-splice scanner
and an empirical FDR-calibration step into a single per-cell EBV
calling routine.

Tier hierarchy (highest qualifying tier wins):
  T1: MAPQ255 canonical splice + reproducible junction + above ambient splice rate
  T2: Any canonical splice + above ambient splice rate
  T3: Deviance decomposition (enrichment + composition) with empirical calibration
  T4: Total EBV deviance (quasi-Poisson, robust phi)

Confidence levels:
  high:   T1, T2, or T3 with splice support
  medium: T3 without splice, or T4 with fold>5x
  low:    T4 with fold<=5x

Inputs:
  - Pickle: {sample: {threshold: {barcode: {gene: umi_count}}}}
  - Cell metadata CSV: cell identifiers + B cell flag + nCount
  - Splice scanner CSVs (optional): per-barcode canonical/noncanonical spliced read counts
  - Junction frequency CSVs (optional): per-junction barcode counts, reproducibility
  - Splice per-gene CSV (optional): per-gene spliced UMI counts per barcode
  - Cohort config: paths, sample names, barcode/gene conventions

Usage:
  rebveal call --config my_cohort.yaml
  EBV_BASE=/path/to/data rebveal call --config my_cohort.yaml

Seed: 42 (all stochastic operations).
"""

import os, sys, csv, pickle, json, warnings, time, argparse
import hashlib, platform, subprocess, datetime
from collections import defaultdict, Counter
import numpy as np
import scipy
from scipy import stats as sp_stats
from scipy.stats import nbinom
from scipy.optimize import minimize
from scipy import optimize as sp_opt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from rebveal._version import __version__

from rebveal._pickle_compat import (
    carries_read_support as _carries_read_support,
    detect_format_version,
    load_pickle as _load_pickle_compat,
)
from rebveal._read_support import (
    ATTEST_KEY as _ATTEST_KEY,
    ATTEST_VALUES as _ATTEST_VALUES,
    SOURCE_ATTESTED as _SOURCE_ATTESTED,
    attestation_line as _attestation_line,
    check_read_support as _check_read_support,
    validate_attestation as _validate_attestation,
)
# Single source of truth for the config-mode `latency_genes` fallback below --
# `_run.py`'s `_DEF_LATENCY` is what `rebveal run` itself defaults to, so a
# bare `rebveal call --config` (no explicit `latency_genes` in the YAML) must
# fall back to the exact same list. They used to be two independently
# hand-maintained copies that drifted (this one omitted EBNA1, silently
# dropping the Task-3.1 EBNA1-alone logic for any config-mode run that didn't
# set `latency_genes` explicitly).
from rebveal._run import _DEF_LATENCY as _DEFAULT_CONFIG_LATENCY_GENES
from rebveal._splice_certain import (
    DEFAULT_MIN_LATENCY_JUNCTION_READS as _DEFAULT_MIN_LAT_JUNC_READS,
    passes_read_gate as _splice_passes_read_gate,
)
from rebveal._eber_candidates import (
    EBER_GENES as _EBER_CANDIDATE_GENES,
    candidate_why as _eber_candidate_why,
    collect_eber_molecules as _collect_eber_molecules,
    is_eber_candidate as _is_eber_candidate,
    rejected_why as _eber_rejected_why,
    setting_enabled as _eber_candidates_setting,
    tier_off_reason as _eber_tier_off_reason,
)
from rebveal._eber_ambient import ambient_context as _eber_ambient_context
from rebveal._precision_filter import (
    PrecisionFilterConfig,
    apply_precision_filter,
)
from rebveal._cell_keys import (
    CSV_ENCODING,
    CellJoinError,
    CellKeyReader,
    check_conflicting_labels,
    check_depth_join,
    check_table_join,
    find_id_columns,
)

warnings.filterwarnings('ignore')
sys.stdout.reconfigure(line_buffering=True)

T_START = time.time()
def elapsed():
    return f"[{time.time() - T_START:.0f}s]"

# ============================================================================
# PARAMETERS (named constants, all at top of file)
# ============================================================================
SEED = 42

# Adaptive threshold selection (v10)
# STATISTICAL DECISION: Select per-sample alignment stringency by calibrating
# Type I error on non-B cells (biological negative control). Non-B cells cannot
# harbor EBV infection; any calls among them are false positives.
# Criterion: most permissive threshold where non-B FP rate <= FDR target.
# This is Neyman-Pearson logic: maximize power subject to Type I error control.
# Fallback (no non-B cells): held-out 50% empty droplet split.
THRESHOLD_OPTIONS = [0.1, 0.2, 0.3, 0.4]
CALIBRATION_FDR_TARGET = 0.01  # target FP rate among non-B cells
MIN_NONB_FOR_CALIBRATION = 50  # minimum non-B cells for reliable FP estimate

# Ambient model
AMBIENT_PSEUDOCOUNT = 1.0
MIN_EMPTY_DROPLETS = 100

# GLM
# STATISTICAL DECISION (defect C1, fixed 2026-08): the ambient depth->latency
# GLM is fit on NON-B CELLS, which cannot harbour EBV and are therefore true
# negatives. It used to be fit on the very B cells being tested, with no
# trimming (GLM_FIT_QUANTILE = 1.0), so any real infection pulled the ambient
# expectation up towards itself -- positives acting as their own null. Simulated
# impact: the ambient prediction inflates 5.6x at 5% true prevalence and 96.8x
# at 100% (docs/consolidation/06_PATH_TO_SHAREABLE.md section 3). The all-gene
# GLM four lines down already masked (`all_y_lat <= 1`); the asymmetry was
# accidental. `calibrate_threshold` has always fit on non-B cells -- this makes
# the main pipeline agree with the threshold calibrator it already trusts.
# Fallback when a cohort has no usable non-B cells: a TRIMMED fit on B cells.
MIN_CELLS_GLM = 50
MIN_NONB_FOR_GLM = 50
GLM_FIT_QUANTILE = 1.0      # legacy: untrimmed (kept for the all-gene GLM)
GLM_TRIM_QUANTILE = 0.95    # B-cell fallback only: drop the top 5% of y

# Stage 1 (T3): Latency deviance
# STATISTICAL DECISION: combined Poisson deviance plus a fold-enrichment floor,
# applied to EVERY cell (see `t3_decision`).
#
# The deviance is still DECOMPOSED into enrichment (more EBV than expected?) and
# composition (different gene profile?), and both are reported -- but as of
# 1.16.0 composition is a diagnostic, not a gate. It used to gate cells with
# obs >= 2*N_LAT_GENES, which made the test a cell got depend on a cutoff that
# moved with the data, and made EBER-dominated libraries uncallable at any FDR
# (their ambient IS EBER, so fdr_comp is 1.000 by construction). See the
# `t3_decision` docstring for the measurement that settled it.
FDR_CUTOFF_T3 = 0.01
N_SIM = 100_000
PRED_BIN_WIDTH = 0.25   # legacy linear bin width (superseded, see PRED_BIN_RATIO)
MIN_LATENCY_UMI = 2
#: Minimum canonical reads on ONE latency-diagnostic junction before the
#: splice-certain tier may promote a cell. See rebveal._splice_certain for the
#: measurement behind it; 1 restores the pre-1.18.0 behaviour.
MIN_LATENCY_JUNCTION_READS = _DEFAULT_MIN_LAT_JUNC_READS
MIN_FOLD_ENRICHMENT = 1.0
MIN_PHI = 1.0
MAX_PHI = 10.0

#: `(sample, threshold, barcode) -> distinct EBV molecules across genes`.
#: Reporting only -- see `_pickle_compat.distinct_umi_counts`.
DISTINCT_UMI: dict = {}


def reported_molecules(sample, threshold, barcode, gene_umi_pair_sum):
    """Distinct molecules for a cell, falling back to the gene-UMI pair sum.

    Dict lookup only -- no scan. An earlier draft fell back to a linear search
    over every cell, which is the same O(N^2)-by-accident shape that cost this
    pipeline 57.6 hours per sample in `_probe_strand_purity`.

    The fallback is deliberate and already announced: if the distinct map is
    unavailable the number reverts to the historical (inflated) one rather than
    reporting a smaller number nobody can account for, and the load step has
    printed a warning saying so.
    """
    hit = DISTINCT_UMI.get((sample, threshold, barcode))
    return int(hit) if hit is not None else int(gene_umi_pair_sum)


#: `(sample, threshold, barcode) -> distinct molecules on the latency panel`.
#: Reporting only, on the same basis as `DISTINCT_UMI`.
DISTINCT_LATENCY_UMI: dict = {}
#: Set once the latency map has been built, so a barcode missing from it is
#: known to hold zero latency molecules and not an unknown number.
DISTINCT_LATENCY_READY: list = []


#: One `ReadSupportCheck` per count pickle: the unit of its read support and
#: whether the build recorded it or the user attested it. Provenance only.
READ_SUPPORT_CHECKS: list = []

#: `(sample, threshold, barcode) -> EberMolecules`: each barcode's EBER
#: molecules at the read floor, screened. Feeds the `eber_candidate` tier of
#: the answer file and nothing else; no test reads it.
EBER_MOLECULES: dict = {}
#: `sample -> bool`: whether that sample's counts carry per-UMI read support,
#: without which the UMI screen cannot run and the tier is off.
EBER_SCREENABLE: dict = {}


def reported_latency_molecules(sample, threshold, barcode, gene_umi_pair_sum):
    """Distinct latency-panel molecules for a cell.

    `n_ebv_umi` counts distinct molecules, so the latency count beside it has
    to as well: LMP2A and LMP2B share exons, and the per-gene sum credits a
    molecule in the shared part to both. Falls back to the gene-UMI pair sum
    only when the distinct map could not be built, which the load step has
    already announced.

    Args:
        sample: Sample name.
        threshold: The sample's selected match-fraction threshold.
        barcode: Bare cell barcode.
        gene_umi_pair_sum: The per-gene sum over the latency panel.

    Returns:
        The number of latency molecules to REPORT. The tested statistic
        (`obs_latency`) is the per-gene sum and is not derived from this.
    """
    if not DISTINCT_LATENCY_READY:
        return int(gene_umi_pair_sum)
    return int(DISTINCT_LATENCY_UMI.get((sample, threshold, barcode), 0))



def t3_decision(record, fdr_cutoff=None, min_fold=None):
    """Whether one cell reaches a T3 call.

    A cell is called when its COMBINED deviance clears the FDR cutoff and it
    carries at least `min_fold` times the latency UMI the ambient model
    predicts for it. Both conditions, for every cell, regardless of count.

    `fdr_comp` is deliberately NOT consulted. Until 1.16.0 cells with
    `obs_latency >= 2 * N_LAT_GENES` had to clear an AND-gate on `fdr_comp`
    as well as `fdr_enrich`, while cells below that cutoff were judged on
    combined deviance. Two different tests, and which one a cell got depended
    on `N_LAT_GENES` -- the count of latency genes OBSERVED in that library,
    not the configured panel -- so the cutoff moved with the data (1 observed
    gene gave 2; 4 gave 8).

    The composition test asks whether a cell's EBV gene mix differs from the
    AMBIENT EBV gene mix. In an EBER-dominated library the ambient IS EBER, so
    `fdr_comp` is 1.000 by construction, and with one observed latency gene the
    multinomial is degenerate and `pval_comp` is identically 1.0. Such a library
    could not produce a T3 call at ANY FDR, including 0.50.

    Measured on the 20260829 EBER cohort: the decomposed branch called 0 of 19
    candidates, the combined branch 10 of 17. A B cell with
    `fdr_enrich = 3.9e-118` was rejected on `fdr_comp` alone while a 4-UMI cell
    in the same sample was called.

    Args:
        record: One cell's stage-1 result. Needs `fdr_combined`, `obs_latency`
            and `pred_lat`.
        fdr_cutoff: FDR to clear. Defaults to the module's `FDR_CUTOFF_T3`,
            which `main` reassigns from `--fdr-t3` / the run config.
        min_fold: Fold-enrichment floor over `pred_lat`. Defaults to
            `MIN_FOLD_ENRICHMENT`.

    Returns:
        True when the cell is a T3 call.
    """
    if fdr_cutoff is None:
        fdr_cutoff = FDR_CUTOFF_T3
    if min_fold is None:
        min_fold = MIN_FOLD_ENRICHMENT
    return bool(record['fdr_combined'] < fdr_cutoff
                and record['obs_latency'] >= min_fold * record['pred_lat'])

# Prediction binning for the simulated D_total null.
# STATISTICAL DECISION: geometric (log-spaced) bins, not linear.
# The observed deviance is computed at the cell's RAW predicted ambient rate,
# but simulating a null per cell is unaffordable, so nulls are cached per bin.
# A linear 0.25-wide bin put a cell with pred = 0.01 against a null simulated at
# lambda = 0.25 -- 25x too generous, and unboundedly so once the C1 fix let the
# non-B GLM predict genuinely small ambient rates. Geometric bins keep the null's
# lambda within PRED_BIN_RATIO of the observed lambda everywhere on the range.
PRED_BIN_RATIO = 1.10       # <=10% relative error between binned and raw lambda
PRED_LAT_FLOOR = 1e-6       # matches calibrate_threshold's long-standing floor

# Monte-Carlo tail extrapolation (defect C5)
# STATISTICAL DECISION: a rank-based MC p-value cannot go below 0.5/N_SIM = 5e-6.
# BH-adjusted across 20,000 candidates that floor becomes 0.10, so ONE genuinely
# infected cell in a 20,000-cell sample was uncallable at FDR 0.01 no matter how
# extreme its evidence -- which is exactly the regime a cohort "zero" lives in.
# Fix: (a) the enrichment p-value is now analytic (NB survival function, no
# floor at all), and (b) composition/D_total p-values below the MC grid are
# extrapolated by fitting a generalized Pareto distribution to the simulated
# null's upper tail (Knijnenburg et al. 2009, Bioinformatics 25:i161, "Fewer
# permutations, more accurate P-values").
GPD_N_EXCEED = 250          # order statistics used for the tail fit
GPD_MIN_EXCEED = 50
GPD_EMPIRICAL_MIN_HITS = 10  # >= this many exceedances -> plain empirical p

# EBER policy
# STATISTICAL DECISION: when this caller is run by itself with no policy,
# EBER1/EBER2 are EXCLUDED from per-cell evidence. (`rebveal run` chooses by
# library prep, include for a standard library, and writes its choice into
# the config this reads.) In 10x/TWIST libraries prepared for this project the EBER reads
# arrive as a bulk amplicon -- every read carries EBER1's own first 16bp in the
# position where the cell barcode belongs -- so an "EBER-positive barcode" is an
# artifact of the amplicon, not a measurement of that cell. EBERs were also the
# highest-weighted gene in every LATENCY_PROGRAM_GENES profile (10, vs 5 for
# EBNA1/LMP1), and an EBER-only cell was labelled Latency_I. Under every policy,
# Latency_I now requires non-EBER latency evidence (EBNA1 is the Qp-driven
# Latency I diagnostic); EBER-only cells are labelled EBER_only.
#   exclude    - drop EBER1/EBER2 from the tested latency panel entirely
#                (the default of this caller; see above)
#   downweight - keep them, but at weight 1 rather than 10
#   include    - legacy weights (still no EBER-only Latency_I)
EBER_GENES = frozenset({'EBER1', 'EBER2'})
EBER_POLICIES = ('exclude', 'downweight', 'include')
DEFAULT_EBER_POLICY = 'exclude'
EBER_DOWNWEIGHT = 1.0

# Empirical null calibration (v8) -- defect C4
# STATISTICAL DECISION: kept, but it is now a no-op, and that is the point.
#
# Original rationale: the Pearson phi was inflated by residual EBV+ cells in the
# "null" population, so identify confident nulls (fold < CALIB_FOLD_MAX) and
# tune phi_mult until P(p < 0.01)/0.01 ~ 1.0 on them. In other words this was a
# patch over a broken dispersion estimate (C3) and a mis-conditioned null (C2).
#
# RE-MEASURED 2026-08 with C1/C2 fixed and C3 replaced by a real NB1 estimator
# (tests/test_stats_dispersion_cohort.py::test_phi_mult_calibration_is_now_a_noop):
#
#   ambient  phi_true  confident nulls  inflation @ phi_mult=1  final phi_mult
#     2.0      1.0          7,525              0.01x               1.000
#     2.0      3.0          4,455              0.00x               1.000
#     5.0      1.0         15,814              0.26x               1.000
#     5.0      3.0         11,825              0.00x               1.000
#     0.09     1.0             <50   CAN_CALIBRATE False           1.000
#
# The binary search never runs: `ratio_1x <= 1.0 + CALIB_TOLERANCE` short-
# circuits it every time. phi_mult is 1.000 in every regime tested, including
# the high-ambient one this was designed for. It is retained rather than
# deleted so that a future regression announces itself as a phi_mult != 1.0
# instead of silently reintroducing inflation.
#
# RESIDUAL BIAS, unfixed and worth stating: the calibration target is itself
# wrong. `CALIB_FOLD_MAX = 1.5` selects cells whose observed count is already
# BELOW 1.5x their prediction, then asks that 1% of them reject at p < 0.01. A
# correctly-specified model produces far fewer than 1% rejections in that
# subset -- the measured 0.00-0.26x above is not conservatism to be tuned away,
# it is the right answer for a population selected on small residuals. Driving
# it to 1.0 would make the test anti-conservative, which is what the multiplier
# would do if inflation ever crept just over the tolerance. The tolerance and
# the short-circuit are the only things standing between this and that failure.
# Fixing it properly means calibrating against P(p < q | selection) computed
# under the selection, not against the unconditional q.
CALIB_FOLD_MAX = 1.5
CALIB_TARGET_Q = 0.01
CALIB_TOLERANCE = 0.3
CALIB_MAX_ITER = 8
CALIB_SUBSAMPLE = 20_000
CALIB_N_SIM = 10_000

# Stage 2 (T4): Total EBV deviance
# STATISTICAL DECISION: Quasi-Poisson with robust phi (median Pearson / 0.4549)
# Rationale: Standard Pearson phi is inflated by outlier EBV+ cells remaining
# after T3 exclusion. Median-based estimator is resistant to these outliers.
# D/phi ~ chi2(1), one-sided (only when obs > pred).
# Alternatives: Standard Pearson (inflated), NB with MLE phi (unstable at
# low counts), simulation-based null (expensive, already used in T3).
STAGE2_MIN_TOTAL_UMI = 3
FDR_CUTOFF_T4 = 0.01
STAGE2_PHI_FLOOR = 1.0
STAGE2_PHI_MAX = 10.0

# T5: REMOVED in v10 (see DECISIONS.md entry 2)
# Shared-model excess was overcomplicated for this paper.
# T4 is kept as comparison-only, not a calling tier.

# Composition gate (post-classification filter)
# STATISTICAL DECISION: GOF test replaces cosine similarity gate (v10).
# Rationale: Cosine gate (0.95) had no distributional justification.
# G-test provides formal H0: cell's gene profile = ambient multinomial.
# Cells failing to reject H0 are labeled "composition_unresolved"
# rather than hard-filtered, making the inference transparent.
# For cells with < 2k UMIs (k = N_GENES), the multinomial has
# insufficient power; these receive enrichment-only calls.
# The existing d_comp composition deviance within T3 is kept.
# GOF replaces only the post-hoc cosine filter.
# Old cosine gate kept as fallback constant for comparison.
GOF_ALPHA = 0.05
COSINE_AMBIENT_GATE = 0.95  # kept for comparison logging only

# Splice tiers (T1/T2)
SPLICE_PVAL_CUTOFF = 0.05

# TWIST cohorts: use --threshold 0.4 (stricter alignment filters capture noise).
# The quasi-Poisson T4 works correctly at T=0.4 for TWIST data.
# Do NOT use T=0.1 for TWIST (alignment noise inflates ambient).

# Latency program profiles
LATENCY_PROGRAM_GENES = {
    'Latency_I': {'EBER1': 10, 'EBER2': 10, 'EBNA1': 5, 'BART': 5, 'LMP2A': 0.5},
    'Latency_II': {'EBER1': 10, 'EBER2': 10, 'EBNA1': 5, 'LMP1': 5, 'LMP2A': 3,
                   'LMP2B': 2, 'EBNA-LP_exon': 1, 'EBNA-LP_locus': 1},
    'Latency_III': {'EBER1': 10, 'EBER2': 10, 'EBNA1': 5, 'BYRF1_EBNA2': 5, 'LMP1': 5,
                    'EBNA3B': 4, 'EBNA3C': 4, 'EBNA-LP_exon': 3, 'EBNA-LP_locus': 3, 'LMP2A': 3,
                    'LMP2B': 2},
}
MIX_FRACTIONS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0]

# Splice junction classification is now delegated to rebveal.splice.JunctionClassifier
# which loads NC_007605-anchored patterns from YAML by default (see
# src/rebveal/splice/references/); legacy V01555.2 patterns remain selectable via
# JunctionClassifier.from_reference("V01555.2"). This replaces the legacy hardcoded
# coordinate constants. See classify_junction_latency below for the shim.


# ============================================================================
# STATISTICAL CORE
# ============================================================================
# Everything from here to the COHORT CONFIG banner is pure: no closure over
# main()'s locals, no I/O. That is deliberate -- these are the functions the
# caller's claims rest on, so they have to be importable and testable on their
# own (see tests/test_stats_*.py). Anything that needs main()'s configuration
# stays nested inside main().
#
# NEGATIVE-BINOMIAL PARAMETERISATION -- read this before touching anything below.
# ------------------------------------------------------------------------------
# This file uses ONE parameterisation everywhere: **NB1**, also called the
# quasi-Poisson parameterisation.
#
#     Var[X] = phi * E[X]           phi >= 1;  phi == 1 is exactly Poisson
#
# phi is a variance-INFLATION factor: bigger phi means a heavier tail. That is
# the convention every other phi in this file already assumed -- MIN_PHI = 1.0,
# MAX_PHI = 10.0, the Pearson-residual estimator in STEP 3, the median-Pearson
# robust estimator in STEP 6, the `dev / phi ~ chi2(1)` scaling in T4, and the
# `phi_mult` multipliers from the empirical calibration.
#
# Two incompatible parameterisations used to coexist here: `_draw_counts` drew
# NB1 (gamma-Poisson with shape lam/(phi-1), scale phi-1 -> Var = phi*lam) while
# `nb_sf` and `calibrate_phi_nb` used **NB2** (Var = mu + mu^2/phi, where phi is
# a SIZE parameter and bigger phi means a LIGHTER tail -- the opposite meaning).
# Nothing called the NB2 pair, so the contradiction never fired; wiring the
# analytic survival function into the enrichment test (defect C5) would have
# fired it immediately, and in the wrong direction.
#
# NB1 <-> scipy.stats.nbinom: n = mu / (phi - 1), p = 1 / phi.
# Check: nbinom mean = n(1-p)/p = mu, var = n(1-p)/p^2 = mu/p = phi*mu. Which is
# also exactly what the gamma-Poisson mixture in `_draw_counts` produces, so the
# simulated null and the analytic survival function now agree by construction
# (tests/test_stats_nb.py asserts it).


def bh_fdr(pvals):
    """Benjamini-Hochberg FDR correction."""
    n = len(pvals)
    if n == 0:
        return np.array([])
    order = np.argsort(pvals)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    fdr = pvals * n / ranks
    sorted_fdr = fdr[order].copy()
    for i in range(n - 2, -1, -1):
        sorted_fdr[i] = min(sorted_fdr[i], sorted_fdr[i + 1])
    fdr[order] = sorted_fdr
    return np.clip(fdr, 0, 1)


def test_ambient_gof(observed_counts, ambient_proportions, alpha=GOF_ALPHA):
    """G-test: does cell's gene profile differ from ambient multinomial?

    Tests H0: observed counts are drawn from the ambient gene proportions.
    Used as post-call quality filter replacing the cosine similarity gate.

    Args:
        observed_counts: per-gene UMI counts for this cell (numpy array)
        ambient_proportions: ambient gene proportions from empty droplets
        alpha: significance threshold

    Returns:
        (p_value, rejects_ambient): p-value and whether H0 is rejected
    """
    total = observed_counts.sum()
    if total < 2:
        return 1.0, False  # insufficient data

    expected = total * ambient_proportions
    # G-test (log-likelihood ratio)
    mask = (observed_counts > 0) & (expected > 0)
    if mask.sum() == 0:
        return 1.0, False

    g_stat = 2 * np.sum(
        observed_counts[mask] * np.log(observed_counts[mask] / expected[mask])
    )
    df = max(np.sum(ambient_proportions > 0) - 1, 1)
    p_value = float(sp_stats.chi2.sf(g_stat, df))
    return p_value, p_value < alpha


def neg_poisson_ll(params, y, x):
    """Negative Poisson log-likelihood for GLM fitting."""
    a, b = params
    log_mu = np.clip(a + b * x, -20, 20)
    return -np.sum(y * (a + b * x) - np.exp(log_mu))


def fit_poisson_glm(y, log_depth, quantile=None):
    """Fit log(E[y]) = a + b*log_depth via Poisson MLE.

    `quantile` < 1.0 trims the upper tail of y before fitting -- use it only
    when the fitting population may itself contain positives (see
    fit_ambient_glm's fallback branch).
    """
    if quantile is not None and quantile < 1.0:
        thresh = np.percentile(y, quantile * 100)
        mask = y <= thresh
        y_fit, ld_fit = y[mask], log_depth[mask]
    else:
        y_fit, ld_fit = y, log_depth
    m = y_fit > 0
    if m.sum() > 20:
        try:
            x0 = list(np.polyfit(ld_fit[m], np.log(y_fit[m] + 1), 1)[::-1])
        except np.linalg.LinAlgError:
            x0 = [-5, 0.5]
    else:
        x0 = [-5, 0.5]
    r = minimize(neg_poisson_ll, x0, args=(y_fit, ld_fit),
                 method='Nelder-Mead', options={'maxiter': 10000})
    return r.x


#: DO NOT apply a host-depth floor to the empty droplets used for the ambient
#: fit, and do not "correct" the near-flat depth slope it produces.
#:
#: Within empty droplets, depth IS soup, so ambient EBV really does scale about
#: linearly with depth: filtering LCL2's empties to >=10 host UMI moves the
#: slope from 0.099 to 1.010. That relationship is real -- and extrapolating it
#: to CELLS is a category error. A cell's depth is mostly its own transcriptome;
#: the soup it captured is the same absolute volume any droplet captures. So
#: ambient in a cell is roughly CONSTANT, not scaled by that cell's depth.
#:
#: Measured cost of getting this wrong, on the spike-in ladder:
#:   slope 0.099 (no floor)  -> ambient 1.12 at cell depth, recall 55%, FPR 0.14%
#:   slope 1.010 (floored)   -> ambient 16.81,              recall 1.4%, FPR 0.01%
#: and 16.81 is impossible: LCL2 is ~100% infected and its cells carry 5.13
#: molecules TOTAL. Ambient cannot exceed the quantity it is a component of.
#:
#: That impossibility is now a guard, below.

#: Minimum empty droplets before their ambient fit is trusted. Empties are
#: plentiful (LCL2 has 29,799 carrying EBV), so this only rejects degenerate
#: inputs such as a pre-filtered pickle containing cells alone.
MIN_EMPTY_FOR_GLM = 200


def ambient_fit_is_possible(coef, ld_test, observed_test, quantile=0.75):
    """Reject an ambient fit that predicts more ambient than is actually there.

    An ambient expectation is a COMPONENT of what a cell carries, so it cannot
    exceed the cell's observed load. When it does, the fit was extrapolated
    outside the depth range it was estimated on and the prediction is not
    meaningful.

    This is the check that caught a plausible-looking "fix": filtering the
    empty droplets to >=10 host UMI recovers the true within-empties slope
    (0.099 -> 1.010), and then predicts 16.81 ambient molecules at cell depth
    for LCL2 -- whose ~100%-infected cells carry 5.13 molecules in total. The
    slope was right for empties and wrong for cells, because a cell's depth is
    mostly its own transcriptome while the soup it captured is the same
    absolute volume any droplet captures.

    Args:
        coef: (a, b) from the candidate fit.
        ld_test: log(depth+1) for the cells under test.
        observed_test: observed latency UMI sums for those same cells.
        quantile: the observed level the prediction must stay under. 0.75 keeps
            the guard from firing on a genuinely low-prevalence sample, where
            most cells legitimately sit at ambient.

    Returns:
        True if the fit is usable, False if it is impossible.
    """
    if observed_test is None or ld_test is None:
        return True
    obs = np.asarray(observed_test, dtype=float)
    ld = np.asarray(ld_test, dtype=float)
    if obs.size == 0 or ld.size == 0:
        return True
    a, b = coef
    predicted = float(np.exp(a + b * float(np.median(ld))))
    ceiling = float(np.quantile(obs, quantile))
    return predicted <= max(ceiling, 1e-9)


def fit_ambient_glm(y_neg, ld_neg, y_fallback, ld_fallback,
                    min_neg=MIN_NONB_FOR_GLM, trim_quantile=GLM_TRIM_QUANTILE,
                    y_empty=None, ld_empty=None,
                    min_empty=MIN_EMPTY_FOR_GLM, observed_test=None):
    """Fit the ambient depth->latency-UMI GLM on TRUE NEGATIVES (defect C1).

    Non-B cells cannot harbour EBV, so their latency UMI counts are pure
    ambient: they are the correct null population for the very B cells being
    tested. Fitting on the B cells instead -- which is what this pipeline used
    to do, untrimmed -- lets real positives drag the ambient expectation up
    towards themselves, so the test asks "is this cell unusual compared to a
    population that includes this cell", and the answer trends to no exactly
    when prevalence is high.

    Args:
        y_neg, ld_neg: latency UMI sums and log(depth+1) for non-B cells.
        y_fallback, ld_fallback: same for B cells, used only when nothing
            better exists.
        min_neg: minimum non-B cells required to trust the negative fit.
        trim_quantile: upper-tail trim applied ONLY on the fallback path, where
            the fitting population is contaminated by the cells under test.
        y_empty, ld_empty: same for EMPTY DROPLETS. Empties hold only ambient
            RNA by definition, are not under test, and exist in every droplet
            run -- including sorted or pure-cell-line samples that have no non-B
            cells at all. Measured on LCL2: 29,799 EBV-bearing empties against
            15,682 EBV-bearing cells, separating 6.45x (mean 0.79 molecules per
            empty vs 5.13 per cell).
        min_empty: minimum empty droplets required to trust their fit.
        observed_test: observed latency UMI sums for the cells under test. Used
            only as a sanity guard: a fitted ambient expectation that exceeds
            what the test cells actually carry is impossible, and means the fit
            was extrapolated outside its support. Such a fit is rejected.

    Returns:
        ((a, b), source, n_cells) -- source is 'non_b_cells', 'empty_droplets'
        or 'b_cells_trimmed', recorded in summary.json so a reader can tell
        which null a number came from.

    Preference order, and the reason for it:
      1. ``non_b_cells``     true negatives at MATCHED host depth. Best.
      2. ``empty_droplets``  pure ambient, but a lower depth range, so the fit
                             extrapolates up to cell depth. Weaker than (1),
                             far better than fitting on the positives.
      3. ``b_cells_trimmed`` circular, and warned about at the call site.

    Without (2), an obligate-positive line like LCL2 -- which has zero non-B
    cells -- fell straight to (3) and called 221 of the 8,065 cells whose
    evidence supported a call.
    """
    if y_neg is not None and len(y_neg) >= min_neg:
        return fit_poisson_glm(np.asarray(y_neg, dtype=float),
                               np.asarray(ld_neg, dtype=float)), 'non_b_cells', len(y_neg)
    if y_empty is not None and len(y_empty) >= min_empty:
        ye = np.asarray(y_empty, dtype=float)
        lde = np.asarray(ld_empty, dtype=float)
        coef = fit_poisson_glm(ye, lde)
        if not ambient_fit_is_possible(coef, ld_fallback, observed_test):
            print("    ambient fit from empty droplets predicts MORE ambient than "
                  "the test cells actually carry, which is impossible; the fit was "
                  "extrapolated outside its support. Falling back.")
        else:
            return coef, 'empty_droplets', len(ye)
    return (fit_poisson_glm(np.asarray(y_fallback, dtype=float),
                            np.asarray(ld_fallback, dtype=float),
                            quantile=trim_quantile),
            'b_cells_trimmed', len(y_fallback))


# ----------------------------------------------------------------------------
# NB1 DISPERSION (defect C3)
# ----------------------------------------------------------------------------
# The estimator this replaces selected its fitting cells as
# `bcell_vec[k][TEST_IDX].sum() == MIN_LATENCY_UMI` -- the response variable,
# pinned to exactly 2. With `obs` a constant vector of 2s the Pearson residual
#
#     sum((obs - pred)**2 / max(pred, 0.01)) / max(len(obs) - 2, 1)
#
# collapses to `mean_i (2 - pred_i)^2 / pred_i`: a deterministic function of
# `pred` alone, into which the data's dispersion never entered. Measured:
#
#     ambient pred_lat   phi_hat   after clip
#         0.05            76.8       10.0  (MAX_PHI)
#         0.30             9.6        9.6
#         1.00             1.00       1.00
#         2.00             0.00       1.0  (MIN_PHI)
#
# Backwards. Clean samples got the heaviest-tailed null and were therefore the
# LEAST sensitive; dirty samples got plain Poisson and were the most permissive.
# On a clean cohort (ambient 0.09) phi saturated at 10 and a cell carrying 21
# latency UMIs got p_enrich = 0.029 -- uncallable. At phi = 1 it is 5e-40.
# Below 20 selected cells it returned 1.0 silently, so the sparsest samples got
# the most liberal test with no record that anything had been guessed.
#
# The replacement fits NB1 (Var = phi*mu, the file's one parameterisation) over
# the FULL range of NON-B cells -- the same true negatives `fit_ambient_glm` and
# `calibrate_threshold` already use -- with no conditioning on the response.
#
# Why non-B cells are the right population: they cannot harbour EBV, so their
# latency counts are ambient by construction, and the mean of that ambient is
# already fit to them by the C1 GLM. A Poisson GLM's intercept score equation
# forces sum(mu) ~ sum(y) on its fitting set, so the mean is calibrated and what
# is left for this estimator to measure is dispersion and nothing else.
#
# Information, not sample size, is the binding constraint: 10,000 cells at
# ambient 1e-6 know nothing about dispersion. The gate is therefore on BOTH the
# cell count and sum(mu), the expected number of ambient UMIs available. Below
# either, `estimate_dispersion` returns ok=False and says so; callers fall back
# to the pooled cohort estimate and, failing that, to Poisson -- flagged in the
# output and in summary.json, never silently.

MIN_NONB_FOR_DISPERSION = 50    # cells; matches MIN_NONB_FOR_GLM
MIN_EXPECTED_FOR_DISPERSION = 50.0  # expected ambient UMIs, i.e. sum(mu)
DISPERSION_METHOD = 'mle'       # 'mle' (default) or 'mom'


class DispersionEstimate:
    """An NB1 phi with the provenance a reader needs to judge it.

    Attributes:
        phi: the value the caller should use, clipped to [MIN_PHI, MAX_PHI].
        raw_phi: the fitted value before clipping.
        source: 'non_b_cells' | 'b_cells_trimmed' | 'pooled' | 'insufficient_data'.
        method: 'nb1_mle' | 'nb1_mom' | 'none'.
        n_cells / expected_total: the information the fit had.
        clipped: whether `phi` differs from `raw_phi`.
    """

    __slots__ = ('phi', 'raw_phi', 'source', 'method', 'n_cells',
                 'expected_total', 'clipped')

    def __init__(self, phi, raw_phi, source, method, n_cells, expected_total,
                 clipped):
        self.phi = float(phi)
        self.raw_phi = float(raw_phi)
        self.source = str(source)
        self.method = str(method)
        self.n_cells = int(n_cells)
        self.expected_total = float(expected_total)
        self.clipped = bool(clipped)

    @property
    def ok(self):
        """True when a dispersion was actually estimated from data."""
        return self.source != 'insufficient_data'

    def as_dict(self):
        return {'phi': self.phi, 'raw_phi': self.raw_phi, 'source': self.source,
                'method': self.method, 'n_cells': self.n_cells,
                'expected_total': self.expected_total, 'clipped': self.clipped,
                'ok': self.ok}

    def __repr__(self):
        return (f"DispersionEstimate(phi={self.phi:.3f}, source={self.source!r}, "
                f"method={self.method!r}, n={self.n_cells}, "
                f"expected={self.expected_total:.1f})")


def nb1_dispersion_mom(y, mu, n_params=2):
    """Method-of-moments NB1 dispersion: E[(y-mu)^2] = phi*mu.

    Aggregated as sum((y-mu)^2) / sum(mu) rather than the classical
    mean((y-mu)^2/mu). Both are unbiased for phi, but the classical form
    weights each cell by 1/mu, which at the ambient rates this caller works in
    (mu ~ 1e-2) hands almost all the weight to whichever handful of cells
    happened to carry a UMI. The mu-weighted form is the same moment identity
    read the stable way round.
    """
    y = np.asarray(y, dtype=float)
    mu = np.maximum(np.asarray(mu, dtype=float), 1e-12)
    n = len(y)
    if n <= n_params:
        return 1.0
    denom = float(np.sum(mu))
    if denom <= 0:
        return 1.0
    phi = float(np.sum((y - mu) ** 2) / denom) * n / (n - n_params)
    return phi if np.isfinite(phi) else 1.0


def nb1_dispersion_mle(y, mu, max_phi=200.0):
    """Maximum-likelihood NB1 dispersion with the means held at `mu`.

    A profile likelihood in the single parameter phi: the mean is already
    pinned by the ambient GLM, so this is a 1-D bounded search over
    log(phi - 1). Poisson (phi = 1) is a boundary case, not a limit the search
    can reach, so it is evaluated separately and wins ties -- otherwise a
    perfectly Poisson sample returns 1 + epsilon and every downstream `phi > 1`
    branch takes the negative-binomial path for no reason.

    Preferred over method-of-moments because it degrades more gracefully:
    at 2,000 cells and ambient 0.09 (~200 expected UMIs) it recovered a true
    phi of 5 as 4.85 where MoM gave 3.87.
    """
    y = np.asarray(y, dtype=float)
    mu = np.maximum(np.asarray(mu, dtype=float), 1e-12)
    if len(y) < 2:
        return 1.0

    ll_poisson = float(np.sum(sp_stats.poisson.logpmf(y, mu)))

    def _nll(log_t):
        phi = 1.0 + float(np.exp(log_t))
        with np.errstate(divide='ignore', invalid='ignore'):
            ll = np.sum(nbinom.logpmf(y, mu / (phi - 1.0), 1.0 / phi))
        return np.inf if not np.isfinite(ll) else -float(ll)

    try:
        res = sp_opt.minimize_scalar(
            _nll, bounds=(np.log(1e-6), np.log(max_phi - 1.0)),
            method='bounded', options={'xatol': 1e-4})
    except (ValueError, FloatingPointError):
        return nb1_dispersion_mom(y, mu)

    if not res.success or not np.isfinite(res.fun) or -res.fun <= ll_poisson:
        return 1.0
    phi = 1.0 + float(np.exp(res.x))
    return phi if np.isfinite(phi) else 1.0


def estimate_dispersion(y, mu, source='non_b_cells', method=DISPERSION_METHOD,
                        min_cells=MIN_NONB_FOR_DISPERSION,
                        min_expected=MIN_EXPECTED_FOR_DISPERSION,
                        min_phi=MIN_PHI, max_phi=MAX_PHI):
    """Estimate NB1 phi from a true-negative population (defect C3).

    Args:
        y: observed latency UMI totals, the FULL range -- no selection on the
            response. Selecting `y == 2` is exactly the defect this replaces.
        mu: the ambient GLM's predicted rate for those same cells.
        source: which population `y` came from, carried into the result.
        method: 'mle' or 'mom'.
        min_cells, min_expected: the information floor. Below either, the
            result is flagged ok=False rather than quietly defaulting.

    Returns:
        DispersionEstimate. When ok is False, `phi` is min_phi (Poisson) and
        the caller is expected to substitute a pooled estimate or record the
        fallback.
    """
    y = np.asarray(y, dtype=float)
    mu = np.asarray(mu, dtype=float)
    n = int(len(y))
    expected_total = float(np.sum(np.maximum(mu, 0.0))) if n else 0.0

    if n < min_cells or expected_total < min_expected:
        return DispersionEstimate(min_phi, min_phi, 'insufficient_data', 'none',
                                  n, expected_total, False)

    if method == 'mom':
        raw = nb1_dispersion_mom(y, mu)
        used = 'nb1_mom'
    else:
        raw = nb1_dispersion_mle(y, mu)
        used = 'nb1_mle'

    phi = float(np.clip(raw, min_phi, max_phi))
    return DispersionEstimate(phi, raw, source, used, n, expected_total,
                              phi != raw)


def resolve_sample_dispersion(sample_est, pooled_est, min_phi=MIN_PHI):
    """Per-sample estimate, else the pooled cohort estimate, else Poisson.

    The old code wrote `sample_phi_lat[s] = 1.0` for any sample with fewer than
    20 selected cells, which SHADOWED the `.get(s, global_phi_lat)` fallback
    everywhere downstream -- so the sparsest samples silently received the most
    liberal null available. This makes the chain explicit and, at every step,
    recorded.
    """
    if sample_est is not None and sample_est.ok:
        return sample_est
    if pooled_est is not None and pooled_est.ok:
        return DispersionEstimate(
            pooled_est.phi, pooled_est.raw_phi, 'pooled', pooled_est.method,
            sample_est.n_cells if sample_est is not None else 0,
            sample_est.expected_total if sample_est is not None else 0.0,
            pooled_est.clipped)
    n = sample_est.n_cells if sample_est is not None else 0
    exp_t = sample_est.expected_total if sample_est is not None else 0.0
    return DispersionEstimate(min_phi, min_phi, 'insufficient_data', 'none',
                              n, exp_t, False)


def nb_sf(observed, expected, phi):
    """P(X >= observed) for X ~ NB1(mean=expected, Var=phi*expected).

    NB1 / quasi-Poisson (see the parameterisation note at the top of this
    section): phi >= 1 is a variance-inflation factor, phi == 1 is Poisson.
    Mapped to scipy as nbinom(n=mu/(phi-1), p=1/phi).
    """
    expected = float(expected)
    if expected <= 0:
        return 0.0 if observed > 0 else 1.0
    if observed <= 0:
        return 1.0
    k = int(np.ceil(observed)) - 1
    if phi <= 1.0 + 1e-9:
        return float(sp_stats.poisson.sf(k, expected))
    n = expected / (phi - 1.0)
    p = 1.0 / phi
    return float(nbinom.sf(k, n, p))


def nb_conditional_sf(observed, expected, phi, min_total=0):
    """P(X >= observed | X >= min_total) for X ~ NB1(expected, phi).

    The caller only ever tests a cell once it already has
    obs_lat >= MIN_LATENCY_UMI, so the null has to be conditioned on that same
    event or it is a null for a different experiment (defect C2). Conditioning
    is just a ratio of survival functions, and it has a consequence worth
    stating plainly: a cell sitting exactly at the selection threshold gets
    p == 1.0 from the enrichment test, because the only thing it has shown is
    that it was selected. Its evidence, if any, lives in the composition test.
    """
    if min_total is None or min_total <= 0:
        return nb_sf(observed, expected, phi)
    denom = nb_sf(min_total, expected, phi)
    if denom <= 0.0:
        return 1.0 if observed <= min_total else 0.0
    return float(min(max(nb_sf(observed, expected, phi) / denom, 0.0), 1.0))


def calibrate_phi_nb(expected_arr, observed_arr, target_rate, target_pval,
                     lo=1.0, hi=200.0, n_iter=50):
    """Binary search for the NB1 phi giving `target_rate` FP at `target_pval`.

    NB1 semantics: LARGER phi -> heavier tail -> FEWER false positives, so the
    search direction is the reverse of the NB2 version this replaced (which was
    dead code, and whose direction would have been wrong the moment it was
    wired up).
    """
    obs_int = np.asarray(observed_arr).astype(int)
    expected_arr = np.maximum(np.asarray(expected_arr, dtype=float), 1e-12)
    phi = lo
    for _ in range(n_iter):
        phi = (lo + hi) / 2
        if phi <= 1.0 + 1e-9:
            pvals = sp_stats.poisson.sf(obs_int - 1, expected_arr)
        else:
            pvals = nbinom.sf(obs_int - 1, expected_arr / (phi - 1.0), 1.0 / phi)
        pvals = np.where(obs_int > 0, pvals, 1.0)
        frac = float(np.mean(pvals < target_pval))
        if frac > target_rate * 1.02:
            lo = phi          # too many FPs -> need MORE dispersion -> larger phi
        elif frac < target_rate * 0.98:
            hi = phi
        else:
            break
    return phi


def compute_enrichment_deviance(obs_lat, pred_lat):
    """D_enrich = 2 * [obs * log(obs/pred) - (obs - pred)].
    Tests whether total latency count exceeds ambient expectation.
    """
    if obs_lat <= 0 or pred_lat <= 0:
        return 0.0
    return max(2.0 * (obs_lat * np.log(obs_lat / pred_lat) - (obs_lat - pred_lat)), 0.0)


def compute_composition_deviance(y, obs_lat, p, n_genes):
    """D_comp = 2 * sum_g y_g * log((y_g/obs_lat) / p_g) for y_g > 0.
    Tests whether gene proportions differ from ambient, conditional on total.
    """
    if obs_lat <= 0:
        return 0.0
    d = 0.0
    for g in range(n_genes):
        if y[g] > 0 and p[g] > 0:
            d += y[g] * np.log((y[g] / obs_lat) / p[g])
    return max(2.0 * d, 0.0)


def compute_deviance_vec(y, lam, n_genes):
    """Combined Poisson deviance D_total = sum_g D_g.

    Exactly decomposes as D_total = D_enrich + D_comp when lam = pred * p and
    p sums to 1 (tests/test_stats_deviance.py pins this).
    """
    lam_safe = np.maximum(lam, 1e-10)
    deltas = np.zeros(n_genes)
    for g in range(n_genes):
        yg, lg = y[g], lam_safe[g]
        if yg == 0:
            deltas[g] = 2 * lg
        else:
            deltas[g] = max(2 * (yg * np.log(yg / lg) - (yg - lg)), 0.0)
    return deltas.sum(), deltas


def obs_lat_to_bin(obs_lat):
    """Bin observed latency count for composition null simulation."""
    obs_lat = int(obs_lat)
    if obs_lat <= 20:
        return obs_lat
    elif obs_lat <= 100:
        return int(round(obs_lat / 5) * 5)
    elif obs_lat <= 1000:
        return int(round(obs_lat / 50) * 50)
    return int(round(obs_lat / 500) * 500)


def pred_to_bin(pred, ratio=PRED_BIN_RATIO, floor=PRED_LAT_FLOOR):
    """Geometric bin for a predicted ambient rate.

    Returns a value within `ratio` of `pred`, so a null simulated at the bin is
    a null for (very nearly) the cell's own lambda. See PRED_BIN_RATIO.
    """
    pred = max(float(pred), floor)
    k = int(round(np.log(pred / floor) / np.log(ratio)))
    return float(floor * (ratio ** k))


def _draw_counts(lam_safe, n_sim, n_genes, phi=1.0):
    """Draw an (n_sim x n_genes) count matrix from NB1(lam, phi).

    phi == 1 is Poisson; phi > 1 is the gamma-Poisson mixture with
    Var = phi * lam (see the parameterisation note above).
    """
    if phi <= 1.0 + 1e-6:
        return np.random.poisson(lam_safe, size=(n_sim, n_genes))
    shape = lam_safe / (phi - 1)
    scale = phi - 1
    G = np.random.gamma(shape, scale, size=(n_sim, n_genes))
    return np.random.poisson(G)


def _draw_gammas(lam_safe, n_sim, n_genes, phi):
    """Per-gene NB1 mixing rates; degenerate (== lam) when phi == 1."""
    if phi <= 1.0 + 1e-6:
        return np.tile(np.asarray(lam_safe, dtype=float), (n_sim, 1))
    return np.random.gamma(lam_safe / (phi - 1), phi - 1, size=(n_sim, n_genes))


def draw_conditional_totals(lam_total, n_sim, phi, min_total):
    """Draw S ~ NB1(lam_total, phi) conditioned on S >= min_total.

    Exact inverse-CDF on the TAIL rather than the head. Take
    V ~ Uniform(0, sf(k-1)] and S = isf(V), where sf(x) = P(X > x) and
    isf(q) = min{x : sf(x) <= q}. Then

        S >= s  <=>  V <= sf(s-1)      so  P(S >= s) = sf(s-1) / sf(k-1)

    which is exactly P(X >= s | X >= k). Working in tail mass keeps the
    arithmetic accurate when P(X >= k) is ~1e-7, which is precisely the regime
    rejection sampling could not reach: at lam_total = 0.1 and k = 2 the accept
    rate is 0.0047, so an accept/reject loop needs ~32M draws per bin to fill
    100k simulations.

    Watch the off-by-one. `S = isf(V) + 1` looks right and is not: it shifts
    every draw up by one, inflating the null and silently costing sensitivity.
    tests/test_stats_null_conditioning.py checks this sampler against
    brute-force rejection sampling for exactly that reason.
    """
    lam_total = max(float(lam_total), 1e-12)
    k = max(int(min_total), 1)
    if phi <= 1.0 + 1e-6:
        dist = sp_stats.poisson(lam_total)
    else:
        dist = sp_stats.nbinom(lam_total / (phi - 1.0), 1.0 / phi)
    hi = float(dist.sf(k - 1))
    if not np.isfinite(hi) or hi <= 0.0:
        return np.full(n_sim, k, dtype=np.int64)
    v = np.maximum(np.random.uniform(size=n_sim), 1e-15)
    totals = dist.isf(hi * v)
    totals = np.where(np.isfinite(totals), totals, k)
    return np.maximum(totals, k).astype(np.int64)


def _split_multinomial(totals, P):
    """Split each row total across genes with per-row probabilities P.

    Sequential-binomial factorisation of the multinomial: n_genes vectorised
    binomial draws over all rows, rather than one np.random.multinomial call
    per row (P differs per row once phi > 1).
    """
    n_sim, n_genes = P.shape
    Y = np.zeros((n_sim, n_genes), dtype=np.int64)
    remaining = np.asarray(totals, dtype=np.int64).copy()
    p_rem = np.ones(n_sim, dtype=float)
    for g in range(n_genes - 1):
        pg = np.clip(P[:, g] / np.maximum(p_rem, 1e-12), 0.0, 1.0)
        draw = np.random.binomial(remaining, pg)
        Y[:, g] = draw
        remaining -= draw
        p_rem = np.maximum(p_rem - P[:, g], 0.0)
    Y[:, n_genes - 1] = remaining
    return Y.astype(float)


def _draw_counts_conditional(lam_safe, n_sim, n_genes, phi, min_total):
    """NB1 draws conditioned on the row total being >= min_total. Exact.

    Rests on a factorisation that only holds because the per-gene gamma mixing
    rates share a scale. With G_g ~ Gamma(lam_g/(phi-1), phi-1) independent:

        S = sum_g Y_g  ~  NB1(lam_total, phi)
        p = G / sum(G) ~  Dirichlet(lam / (phi-1))        and  p _||_ S
        Y | S, p       ~  Multinomial(S, p)

    The Dirichlet proportions are independent of the total, so conditioning on
    S >= k touches ONLY the total: draw the conditional total from the NB1
    marginal, draw the proportions unconditionally, split.

    The obvious-looking alternative -- draw the gammas, then draw a Poisson
    total conditioned on those gammas -- is WRONG, and wrong in the
    anti-conservative direction. Conditioning on a large total tilts the
    posterior of the mixing rates upward too, so sampling the rates from their
    marginal produces a null whose rates are systematically too small and whose
    deviances are therefore too small. Measured cost of getting this wrong:
    6.2x type-I inflation at phi = 2, pred_lat = 0.1 -- roughly what defect C2
    itself cost. (Caught by tests/test_stats_null_conditioning.py, which checks
    the sampler against brute-force rejection sampling.)

    For phi == 1 the gammas are degenerate, p is the fixed vector
    lam / lam_total, and this reduces to the textbook
    "Poisson total, multinomial split" factorisation.
    """
    lam_safe = np.asarray(lam_safe, dtype=float)
    if min_total is None or min_total <= 0:
        return _draw_counts(lam_safe, n_sim, n_genes, phi).astype(float)
    lam_total = float(lam_safe.sum())
    totals = draw_conditional_totals(lam_total, n_sim, phi, int(min_total))
    if phi <= 1.0 + 1e-6:
        P = np.tile(lam_safe / max(lam_total, 1e-12), (n_sim, 1))
    else:
        G = _draw_gammas(lam_safe, n_sim, n_genes, phi)
        P = G / np.maximum(G.sum(axis=1, keepdims=True), 1e-300)
    return _split_multinomial(totals, P)


def simulate_enrichment_null(pred_lat, n_sim, n_genes, phi, sample_p,
                             min_total=None):
    """Simulate the null for the enrichment deviance, conditioned like the data.

    Defect C2 (second half): this function did NO conditioning at all and
    therefore carried the full N == 0 point mass, while every cell it was used
    to test satisfied obs_lat >= MIN_LATENCY_UMI. Measured type-I error at
    nominal 0.01 was 100x at pred_lat = 0.1.

    The calling path now takes its enrichment p-value analytically from
    `nb_conditional_sf` (defect C5); this stays as the simulation the analytic
    form is checked against, and for diagnostics.
    """
    if min_total is None:
        min_total = MIN_LATENCY_UMI
    lam = np.maximum(np.asarray(pred_lat, dtype=float) * np.asarray(sample_p, dtype=float),
                     1e-10)
    if min_total <= 0:
        Y = _draw_counts(lam, n_sim, n_genes, phi)
        totals = Y.sum(axis=1).astype(float)
    else:
        # only the total matters here, so skip the multinomial split entirely
        totals = draw_conditional_totals(float(lam.sum()), n_sim, phi,
                                         int(min_total)).astype(float)
    with np.errstate(divide='ignore', invalid='ignore'):
        d = np.where(totals > 0,
                     2.0 * (totals * np.log(totals / pred_lat) - (totals - pred_lat)),
                     0.0)
    return np.sort(np.maximum(d, 0.0))


def simulate_composition_null(obs_lat_bin, n_sim, sample_p):
    """Simulate null for composition deviance via Multinomial(obs_lat_bin, p).

    Already conditional by construction (it conditions on the observed total),
    which is why C2 never touched it.
    """
    if obs_lat_bin <= 0:
        return np.zeros(n_sim)
    Y = np.random.multinomial(obs_lat_bin, sample_p, size=n_sim).astype(float)
    p_safe = np.maximum(sample_p, 1e-10)
    with np.errstate(divide='ignore', invalid='ignore'):
        prop = Y / obs_lat_bin
        log_ratio = np.where(Y > 0, np.log(prop / p_safe), 0.0)
    d = 2.0 * np.sum(Y * log_ratio, axis=1)
    return np.sort(np.maximum(d, 0.0))


def simulate_null_batch(lam, n_sim, n_genes, conditional=True, phi=1.0,
                        min_total=None):
    """Simulate the combined D_total null.

    DEFECT C2 (fixed 2026-08). `conditional=True` used to keep draws with
    `Y.sum(axis=1) >= 1`, but a cell is only ever tested once it satisfies
    `obs_lat >= MIN_LATENCY_UMI` (= 2). The null was therefore conditioned on a
    strictly larger event than the data, which loads it with draws no real
    candidate could have produced and makes the observed deviance look extreme
    by comparison. Measured type-I error at nominal 0.01, before/after:

        pred_lat 0.1  ->  14.1x / 1.0x
        pred_lat 0.3  ->   3.3x / 1.0x
        pred_lat 5.0  ->   1.0x / 1.0x

    (tests/test_stats_null_conditioning.py is the regression test.)

    `min_total` defaults to MIN_LATENCY_UMI. Pass the cell's own selection
    level when it differs -- the splice bypass in STEP 3 admits a few cells at
    obs_lat == 1, and conditioning those on >= 2 would be testing them against
    a null they were never drawn from.
    """
    lam_safe = np.maximum(lam, 1e-10)
    if not conditional:
        Y = _draw_counts(lam_safe, n_sim, n_genes, phi).astype(float)
    else:
        if min_total is None:
            min_total = MIN_LATENCY_UMI
        Y = _draw_counts_conditional(lam_safe, n_sim, n_genes, phi, int(min_total))
    with np.errstate(divide='ignore', invalid='ignore'):
        log_ratio = np.where(Y > 0, Y * np.log(np.maximum(Y, 1e-300) / lam_safe), 0.0)
    d_pos = 2 * (log_ratio - (Y - lam_safe))
    d_zero = 2 * lam_safe
    deviance = np.where(Y > 0, d_pos, d_zero)
    return np.sort(np.maximum(deviance, 0).sum(axis=1))


def gpd_tail_pvalue(null_sorted, stat, n_exceed=GPD_N_EXCEED,
                    min_exceed=GPD_MIN_EXCEED):
    """Extrapolate a p-value past the Monte-Carlo grid via a GPD tail fit.

    Defect C5. A rank-based p-value on N simulations bottoms out at 0.5/N; with
    N = 100,000 that is 5e-6, and BH across 20,000 candidates turns the single
    most extreme cell in a sample into adjusted p = 0.10. One genuinely infected
    cell in a 20,000-cell sample was therefore uncallable at FDR 0.01 no matter
    how extreme it was -- which makes every cohort "zero" a statement about the
    grid rather than about the sample.

    Extreme-value theory says the exceedances of a sufficiently high threshold
    converge to a generalized Pareto distribution regardless of the parent, so
    fit a GPD to the top `n_exceed` order statistics and read the tail off the
    fitted model (Knijnenburg et al. 2009, Bioinformatics 25:i161).

    BOUNDED FITS. A negative fitted shape gives the GPD a finite upper endpoint,
    and rebveal's statistics really are bounded -- the composition deviance of N
    UMIs over k equiprobable genes maxes out at 2 N log k. Past that endpoint the
    fitted model says the probability is exactly zero, which is both false and
    useless (it sends the caller back to the 0.5/N floor this function exists to
    escape). When that happens the tail is refitted as an EXPONENTIAL (shape
    fixed at 0), which is the maximum-entropy tail given the observed mean
    excess, stays defined everywhere, and decays more slowly than any bounded
    fit -- so the substitution moves p UP, never down.

    Extrapolating far past the simulated range is an extrapolation and should be
    read as one. It is used to decide "is this below FDR 0.01 after BH", not
    quoted as an effect size.

    Returns None when it cannot or should not extrapolate; callers fall back to
    the empirical p-value.
    """
    null_sorted = np.asarray(null_sorted, dtype=float)
    n = null_sorted.size
    n_exceed = int(min(n_exceed, max(int(0.02 * n), min_exceed)))
    if n < 10 * min_exceed or n_exceed < min_exceed:
        return None
    u = float(null_sorted[n - n_exceed - 1])
    if not np.isfinite(u) or stat <= u:
        return None
    excesses = null_sorted[n - n_exceed:] - u
    excesses = excesses[excesses > 0]
    if excesses.size < min_exceed // 2 or float(excesses.max()) <= 0:
        return None

    shape, scale = None, None
    try:
        shape, _loc, scale = sp_stats.genpareto.fit(excesses, floc=0.0)
    except Exception:
        shape, scale = None, None
    if shape is None or not (np.isfinite(shape) and np.isfinite(scale)) or scale <= 0:
        shape, scale = 0.0, float(excesses.mean())
    # bounded fit and the statistic is past its endpoint -> exponential tail
    if shape < 0 and (stat - u) >= -scale / shape:
        shape, scale = 0.0, float(excesses.mean())
    if scale <= 0:
        return None

    log_tail = float(sp_stats.genpareto.logsf(stat - u, shape, loc=0.0, scale=scale))
    if not np.isfinite(log_tail):
        return None
    log_p = np.log(n_exceed / n) + log_tail
    return float(max(np.exp(log_p), np.finfo(float).tiny))


def mc_pvalue(null_sorted, stat, n_exceed=GPD_N_EXCEED,
              min_hits=GPD_EMPIRICAL_MIN_HITS):
    """Upper-tail p-value against a simulated null, with GPD extrapolation.

    Empirical rank p-value while there are enough exceedances to estimate one
    (>= `min_hits`); a GPD tail fit below that; the old 0.5/N floor only if the
    fit refuses. Never returns 0.
    """
    null_sorted = np.asarray(null_sorted, dtype=float)
    n = null_sorted.size
    if n == 0:
        return 1.0
    rank = int(np.searchsorted(null_sorted, stat, side='left'))
    n_ge = n - rank
    if n_ge >= min_hits:
        return float(n_ge / n)
    p_gpd = gpd_tail_pvalue(null_sorted, stat, n_exceed=n_exceed)
    if p_gpd is not None:
        # never claim more significance than the empirical bound allows, and
        # never less than the empirical estimate itself
        upper = max(float(min_hits) / n, 1.0 / n)
        return float(min(max(p_gpd, np.finfo(float).tiny), upper))
    return float(max(n_ge / n, 0.5 / n))


def multinomial_lr(y, p_ambient, program_probs, mix_fractions):
    """Multinomial LR test: does gene composition deviate from ambient?"""
    N = float(y.sum())
    if N < 1:
        return 0.0, 'ambient', 0.0, 1.0
    obs_p = y / N
    cos_ambient = float(np.dot(obs_p, p_ambient) /
                        (np.linalg.norm(obs_p) * np.linalg.norm(p_ambient) + 1e-30))
    ll_h0 = float(np.sum(y * np.log(p_ambient + 1e-30)))
    best_ll, best_prog, best_mix = ll_h0, 'ambient', 0.0
    for prog_name, p_prog in program_probs.items():
        for mix in mix_fractions:
            p_mixed = (1.0 - mix) * p_ambient + mix * p_prog
            ll_h1 = float(np.sum(y * np.log(p_mixed + 1e-30)))
            if ll_h1 > best_ll:
                best_ll, best_prog, best_mix = ll_h1, prog_name, mix
    return best_ll - ll_h0, best_prog, best_mix, cos_ambient


#: Bins for the calibration p-value histograms. The uniform reference line on
#: those plots is drawn at n / PVALUE_HIST_BINS, which only means something if
#: the bins span the whole of [0, 1].
PVALUE_HIST_BINS = 50


def pvalue_histogram(ax, pvals, color):
    """Histogram p-values over the fixed range [0, 1].

    Letting numpy derive the bin edges from the data raises `ValueError: Too
    many bins for data range` when the p-values sit within a few ulp of each
    other, and that took the caller down with exit 1 AFTER every result file
    had been written. A fixed range cannot fail and matches the uniform
    reference line drawn over the same axes.

    Args:
        ax: Matplotlib axes to draw on.
        pvals: P-values, each in [0, 1].
        color: Bar colour.

    Returns:
        The per-bin counts.
    """
    counts, _edges, _patches = ax.hist(
        pvals, bins=PVALUE_HIST_BINS, range=(0.0, 1.0),
        edgecolor='black', alpha=0.7, color=color)
    return counts


def calibrate_threshold(pkl_sample, thresholds, bcell_set_s, nonbcell_set_s,
                        cell_set_s, all_genes, test_idx, ncount_map, sample_name,
                        fdr_target, min_nonb, pseudo=1.0, min_empties=100,
                        n_sim=10000, min_lat_umi=2):
    """Select alignment threshold by running full T3 pipeline on non-B cells.

    For each threshold, fits the Poisson GLM on non-B cells, runs the deviance
    test on non-B cells (adjusting for library size), applies BH FDR, and counts
    how many non-B cells would be "called." Selects the most permissive
    threshold where the FP rate does not exceed fdr_target.

    This is Option C: calibrating the actual T3 test, not a proxy.

    Args:
        pkl_sample: dict {threshold: {barcode: {gene: count}}}
        thresholds: list of thresholds to test
        bcell_set_s: set of B cell barcodes for this sample
        nonbcell_set_s: set of non-B cell barcodes for this sample
        cell_set_s: set of all cell barcodes (B + non-B)
        all_genes: sorted list of all EBV gene names
        test_idx: indices of latency test genes within all_genes
        ncount_map: dict {(sample, barcode): nCount} for library sizes
        sample_name: sample identifier
        fdr_target: max allowed FP rate among non-B cells
        min_nonb: minimum non-B cells for calibration
        pseudo: pseudocount for ambient smoothing
        min_empties: minimum empty droplets for ambient model
        n_sim: number of null simulations for p-value estimation
        min_lat_umi: minimum latency UMI to test a cell

    Returns:
        (selected_threshold, report_dict)
    """
    report = {}

    for t in sorted(thresholds):
        data = pkl_sample.get(t, {})
        if not data:
            report[t] = {'status': 'no_data'}
            continue

        # --- Build vectors ---
        # Non-B cells with their latency UMI and nCount (human library size)
        nonb_all = []  # (barcode, lat_sum, ncount) for ALL non-B cells
        nonb_testable = []  # subset with lat_sum >= min_lat_umi
        n_empties_count = 0

        for bc, genes in data.items():
            lat_sum = sum(genes.get(all_genes[i], 0) for i in test_idx)

            if bc in bcell_set_s:
                continue
            elif bc in nonbcell_set_s:
                nc = ncount_map.get((sample_name, bc), 0)
                if nc > 0:
                    nonb_all.append((bc, lat_sum, nc))
                    if lat_sum >= min_lat_umi:
                        nonb_testable.append((bc, lat_sum, nc))
            elif bc not in cell_set_s:
                n_empties_count += 1

        # Non-B cells absent from `data` carry no viral molecule at this
        # threshold (load_pickle drops empty barcodes). They are true
        # negatives and belong in the GLM and the FP denominator, as they
        # already are in the main pipeline's zero-padded nonbcell_vec.
        for bc in sorted(nonbcell_set_s):
            if bc in data or bc in bcell_set_s:
                continue
            nc = ncount_map.get((sample_name, bc), 0)
            if nc > 0:
                nonb_all.append((bc, 0, nc))
                if min_lat_umi <= 0:
                    nonb_testable.append((bc, 0, nc))

        n_nonb_total = len(nonb_all)
        n_nonb_testable = len(nonb_testable)

        if n_nonb_total < min_nonb:
            report[t] = {'status': 'too_few_nonb', 'n_nonb': n_nonb_total, 'n_empties': n_empties_count}
            continue

        # --- Fit Poisson GLM on ALL non-B cells (they are guaranteed negatives) ---
        # Uses nCount (human library size) as depth predictor, same as main pipeline.
        nonb_y = np.array([x[1] for x in nonb_all], dtype=float)
        nonb_x = np.log(np.array([x[2] for x in nonb_all], dtype=float) + 1)

        if len(nonb_all) < 50:
            report[t] = {'status': 'too_few_nonb_for_glm', 'n_nonb': n_nonb_total}
            continue

        glm_a, glm_b = fit_poisson_glm(nonb_y, nonb_x)

        # --- Test non-B cells with signal for enrichment above GLM prediction ---
        pvals = []
        for bc, lat_sum, nc in nonb_testable:
            pred_lat = np.exp(glm_a + glm_b * np.log(nc + 1))
            pred_lat = max(pred_lat, PRED_LAT_FLOOR)

            dev = compute_enrichment_deviance(float(lat_sum), pred_lat)

            # D/phi ~ chi2(1), one-sided. phi=1 for calibration (conservative).
            pval = float(sp_stats.chi2.sf(dev, 1)) if lat_sum > pred_lat else 1.0
            pvals.append(pval)

        # --- BH FDR ---
        if pvals:
            fdrs = bh_fdr(np.array(pvals))
            n_fp = int(np.sum(fdrs < fdr_target))
        else:
            n_fp = 0

        # FP rate: calls among ALL non-B cells (including those below threshold)
        fp_rate = n_fp / n_nonb_total if n_nonb_total > 0 else 0

        report[t] = {
            'status': 'calibrated',
            'n_empties': n_empties_count,
            'n_nonb': n_nonb_total,
            'n_nonb_tested': n_nonb_testable,
            'glm_a': float(glm_a),
            'glm_b': float(glm_b),
            'n_fp': n_fp,
            'fp_rate': fp_rate,
            'passes': fp_rate <= fdr_target,
        }

    # Select most permissive threshold that passes
    selected = None
    how = None
    for t in sorted(thresholds):
        r = report.get(t, {})
        if r.get('passes', False):
            selected = t
            how = 'calibrated'
            break

    # Some thresholds WERE calibrated but none met the FP target. That is
    # real evidence of a false-positive problem, so clamp to the strictest
    # threshold that we actually measured.
    if selected is None:
        for t in sorted(thresholds, reverse=True):
            r = report.get(t, {})
            if r.get('status') == 'calibrated':
                selected = t
                how = 'fallback_strictest_calibrated'
                break

    # NOTHING could be calibrated -- typically because the sample has too
    # few non-B cells carrying ANY EBV signal to estimate an FP rate from.
    #
    # That is the opposite of evidence for a false-positive problem: it
    # means specificity is so good the calibrator has nothing to measure.
    # This branch used to return `max(thresholds)`, i.e. the STRICTEST
    # setting, which inverts this function's documented intent ("select the
    # most permissive threshold where the FP rate does not exceed
    # fdr_target" -- with no measurable FP rate, that constraint is
    # vacuous, not maximally binding).
    #
    # The effect was severe and silent. On Younis SLE4 (2026-08-03) only
    # 5 of 2,577 non-B cells carried any EBV, so every threshold reported
    # `too_few_nonb`, the fallback clamped to 0.4, and 52 of the 56
    # EBV-bearing B cells were dropped -- 4 calls instead of ~22-56. The
    # cleaner the sample, the harder this fires: better specificity means
    # fewer non-B cells with signal, which means calibration fails, which
    # means a stricter threshold and more lost signal. The caller punished
    # clean data.
    if selected is None:
        selected = min(thresholds)
        how = 'fallback_uncalibrated_no_nonb_signal'

    report['_selection'] = {
        'selected': selected,
        'how': how,
        'calibrated': how == 'calibrated',
        'thresholds_considered': sorted(thresholds),
        'statuses': {t: report.get(t, {}).get('status') for t in sorted(thresholds)},
    }
    return selected, report


# ============================================================================
# EBER POLICY
# ============================================================================
def resolve_eber_policy(value, default=DEFAULT_EBER_POLICY):
    """Normalise an `eber_policy` config/CLI value; unknown values raise."""
    if value is None:
        return default
    v = str(value).strip().lower()
    if v not in EBER_POLICIES:
        raise ValueError(
            f"eber_policy must be one of {EBER_POLICIES}, got {value!r}")
    return v


def apply_eber_policy_to_genes(latency_genes, policy):
    """Latency panel under `policy` (EBERs dropped when policy == 'exclude')."""
    if policy == 'exclude':
        return [g for g in latency_genes if g not in EBER_GENES]
    return list(latency_genes)


def apply_eber_policy_to_profiles(profiles, policy):
    """Latency-program weight profiles under `policy`."""
    out = {}
    for prog, weights in profiles.items():
        w = dict(weights)
        if policy == 'exclude':
            for g in EBER_GENES:
                w.pop(g, None)
        elif policy == 'downweight':
            for g in EBER_GENES:
                if g in w:
                    w[g] = EBER_DOWNWEIGHT
        out[prog] = w
    return out


# ============================================================================
# PROVENANCE
# ============================================================================
# "The highest value-per-hour item in the entire list" (06_PATH_TO_SHAREABLE
# section 5, item 10). A number in a figure has to be traceable to the run that
# produced it: which code, which inputs, which config, which seed.
PROVENANCE_MAX_HASH_BYTES = 8 * 1024 ** 3   # skip hashing beyond 8 GB

#: Config keys naming files that only SOME pipeline paths produce. The standard
#: path writes `splice_scanner.csv` via `_splice_scan.run_splice_scan` and
#: nothing else under `splice/`; `splice_pergene.csv` and `junction_freq.csv`
#: come from `_splice_scan.main()`, the standalone cohort script, under
#: different names. Declaring them unconditionally made every standard run's
#: manifest report two `unreadable: FileNotFoundError` entries for files that
#: were never going to exist.
OPTIONAL_INPUTS = frozenset({'splice_pergene_csv', 'splice_junction_csv'})

#: Keys of the reference block that name a FILE on disk. Everything else the
#: block carries -- `build`, `contigs`, `gtf_md5`, `libraries`,
#: `panel_*_missing`, `source` -- is metadata read out of the pickle sidecar and
#: must be recorded verbatim, not stat()ed.
#:
#: This set exists because the reference block was once fingerprinted wholesale,
#: which meant `os.stat()` was called on a LIST and raised TypeError. That fired
#: at the end of `build_provenance`, i.e. AFTER counting and calling had already
#: succeeded, so a full run was thrown away while writing its own receipt.
#:
#: A path key not listed here degrades gracefully: it is recorded as a plain
#: value, losing its md5 but keeping the path. That is the right failure
#: direction for a manifest.
REFERENCE_FILE_KEYS = frozenset({'gtf', 'lowcomplexity_bed', 'fasta'})


def fingerprint_reference_block(reference):
    """Fingerprint the files in a reference block; pass metadata through.

    Args:
        reference: Mapping from `_reference_block`, mixing file paths with
            sidecar metadata. May be None.

    Returns:
        Dict with the same keys. File-valued keys carry a fingerprint record;
        every other key carries its original value unchanged.
    """
    out = {}
    for key, val in (reference or {}).items():
        if key in REFERENCE_FILE_KEYS and isinstance(val, (str, os.PathLike)):
            out[key] = file_fingerprint(val, algo='md5')
        else:
            out[key] = val
    return out


def file_fingerprint(path, algo='sha256', max_bytes=PROVENANCE_MAX_HASH_BYTES,
                     optional=False):
    """{path, size, mtime, <algo>} for a file, or a reason it has no digest.

    Args:
        optional: This path is declared by the config but is not produced by
            every pipeline path. Absence then records ``not_produced`` instead
            of ``unreadable: FileNotFoundError``, which would describe a failed
            read of a file nothing was ever going to write. A manifest that
            cries wolf on routine entries trains the reader to skim it.
    """
    rec = {'path': str(path) if path else None}
    if not path:
        rec['status'] = 'not_configured'
        return rec
    # Defence in depth. Callers should not hand this a list or a dict, but a
    # provenance record is the LAST thing written, so a TypeError here discards
    # a run that already succeeded. Describe the bad value and carry on.
    if not isinstance(path, (str, bytes, os.PathLike, int)):
        rec['status'] = f'not_a_path: {type(path).__name__}'
        rec['value'] = str(path)
        return rec
    try:
        st = os.stat(path)
    except FileNotFoundError:
        rec['status'] = ('not_produced' if optional
                         else 'unreadable: FileNotFoundError')
        return rec
    except OSError as exc:
        rec['status'] = f'unreadable: {exc.__class__.__name__}'
        return rec
    rec['size_bytes'] = int(st.st_size)
    rec['mtime_utc'] = datetime.datetime.utcfromtimestamp(st.st_mtime).isoformat() + 'Z'
    if max_bytes is not None and st.st_size > max_bytes:
        rec['status'] = f'not_hashed: larger than {max_bytes} bytes'
        return rec
    if os.environ.get('REBVEAL_SKIP_INPUT_HASH'):
        rec['status'] = 'not_hashed: REBVEAL_SKIP_INPUT_HASH set'
        return rec
    try:
        h = hashlib.new(algo)
        with open(path, 'rb') as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b''):
                h.update(chunk)
        rec[algo] = h.hexdigest()
        rec['status'] = 'ok'
    except OSError as exc:
        rec['status'] = f'unreadable: {exc.__class__.__name__}'
    return rec


def git_describe(start_path):
    """{sha, dirty, describe} for the repo containing `start_path`, or a reason."""
    out = {}
    start = os.path.dirname(os.path.abspath(start_path))
    try:
        sha = subprocess.run(['git', '-C', start, 'rev-parse', 'HEAD'],
                             capture_output=True, text=True, timeout=10)
        if sha.returncode != 0:
            return {'status': 'not_a_git_checkout'}
        out['sha'] = sha.stdout.strip()
        status = subprocess.run(['git', '-C', start, 'status', '--porcelain'],
                                capture_output=True, text=True, timeout=10)
        out['dirty'] = bool(status.stdout.strip())
        desc = subprocess.run(['git', '-C', start, 'describe', '--tags', '--always', '--dirty'],
                              capture_output=True, text=True, timeout=10)
        if desc.returncode == 0:
            out['describe'] = desc.stdout.strip()
        out['status'] = 'ok'
    except (OSError, subprocess.SubprocessError):
        return {'status': 'git_unavailable'}
    return out


def build_provenance(resolved_config, seed, inputs, reference=None, extra=None):
    """Provenance block for summary.json.

    Args:
        resolved_config: the config the run actually used, after CLI overrides.
        seed: the RNG seed.
        inputs: {label: path} for every file the run read.
        reference: {label: path} for reference files (GTF etc), md5-fingerprinted.
        extra: anything else worth pinning (GLM source, EBER policy, ...).
    """
    prov = {
        'rebveal_version': __version__,
        'caller_algorithm': 'v10',
        'git': git_describe(__file__),
        'run_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'seed': seed,
        'command_line': list(sys.argv),
        'environment': {
            'python': platform.python_version(),
            'platform': platform.platform(),
            'numpy': np.__version__,
            'scipy': scipy.__version__,
        },
        'inputs': {k: file_fingerprint(v, optional=k in OPTIONAL_INPUTS)
                   for k, v in (inputs or {}).items()},
        'reference': fingerprint_reference_block(reference),
        'resolved_config': resolved_config,
    }
    if extra:
        prov.update(extra)
    return prov


# ============================================================================
# COHORT CONFIG
# ============================================================================
parser = argparse.ArgumentParser(description='rEBVeal EBV calling')
parser.add_argument('--cohort', default=None,
                    help='Cohort to analyze (from built-in COHORT_CONFIG)')
parser.add_argument('--config', default=None,
                    help='Path to config.yaml (pipeline mode, overrides --cohort)')
parser.add_argument('--base', default=None,
                    help='Base directory (default: $EBV_BASE env var or ./data/ebv)')
parser.add_argument('--fdr-t3', type=float, default=None)
parser.add_argument('--fdr-t4', type=float, default=FDR_CUTOFF_T4)
parser.add_argument('--outdir', default=None,
                    help='Output directory (default: BASE/results/rebveal/COHORT)')
parser.add_argument('--threshold', type=float, default=None,
                    help='Force a specific alignment threshold (overrides auto-selection)')
parser.add_argument('--eber-policy', default=None, choices=list(EBER_POLICIES),
                    help=f'How to treat EBER1/EBER2 as per-cell evidence '
                         f'(default here: {DEFAULT_EBER_POLICY}. `rebveal run` '
                         f'picks the default from library_prep, include for '
                         f'a standard library, and writes it into the config '
                         f'this reads. Overrides the config.)')
parser.add_argument('--no-precision-filter', action='store_true',
                    help='Disable the STEP 5c composition precision filter '
                         '(latency vs late/structural-lytic). On the spike-in '
                         'ladder the filter cuts the false-positive rate from '
                         '13.96 to 2.79 per 10,000 for a 1.14x recall cost; '
                         'turn it off if your question is lytic reactivation '
                         'rather than the latent reservoir. Overrides config '
                         'pipeline.precision_filter.')
parser.add_argument('--no-eber-candidates', action='store_true',
                    help='Switch off the eber_candidate tier of '
                         'ebv_positive_cells.csv: B cells holding EBER below '
                         'the 2-molecule calling floor are then written as '
                         'evidence_only. The tier never changes which cells '
                         'are called. Overrides config '
                         'pipeline.eber_candidates.')
parser.add_argument('--read-support-attested', default=None,
                    choices=list(_ATTEST_VALUES),
                    help='State that a count file built before 1.18.0 (or '
                         'one with no sidecar) holds 1 alignment record per '
                         'read pair: a 28 bp R1, or no R1 cDNA recovery. Its '
                         'counts then equal read-pair counts and a read floor '
                         'can be applied without a rebuild. The outputs '
                         'record that the unit was attested, not measured. '
                         'Overrides config pipeline.read_support_attested.')
parser.add_argument('--precision-min-latency-umi', type=int, default=None,
                    help='Optional absolute latency-UMI floor for the STEP 5c '
                         'filter (default 0 = off). A value of 5 drops the '
                         'ladder FPR to 1.02/10,000, but it deletes the 3-5 UMI '
                         'latency-0/I reservoir cells this caller exists to '
                         'find. Overrides config pipeline.precision_min_latency_umi.')
parser.add_argument('--precision-lytic-programme-umi', type=int, default=None,
                    help='Optional STEP 5c exemption (default 0 = off): a cell '
                         'with at least this many immediate-early (BZLF1/BRLF1) '
                         'UMIs is driving its own lytic switch and skips the '
                         'composition clauses. At 5 the ladder gains 23 true '
                         'positives at an unchanged FPR, and 18 of the 62 real '
                         'LCL2 calls the filter removes come back -- but that '
                         'threshold was chosen on the same 44 false-positive '
                         'donors it is scored against, so it is unvalidated. '
                         'Overrides config pipeline.precision_lytic_programme_umi.')
def main(argv=None):
    """Main entry point for the rebveal v10 caller.

    This function is called when running the module as a script
    (e.g. ``python -m rebveal._call_internal --cohort lcl``). It is
    also safe to call directly as a library function with a list of
    argv-style string arguments.
    """
    # FDR_CUTOFF_T3/T4 are conditionally reassigned from --fdr-t3 / --fdr-t4
    # below, so they need to be rebound at module scope rather than shadowed
    # as locals (otherwise helper functions reading the module-level value
    # hit UnboundLocalError).
    global FDR_CUTOFF_T3, FDR_CUTOFF_T4, MIN_LATENCY_JUNCTION_READS
    args = parser.parse_args(argv)

    if args.cohort is None and args.config is None:
        parser.error("Either --cohort or --config is required")

    BASE = args.base or os.environ.get('EBV_BASE', './data/ebv')
    if args.fdr_t3 is not None:
        FDR_CUTOFF_T3 = args.fdr_t3
    FDR_CUTOFF_T4 = args.fdr_t4

    # COHORT_CONFIG: built-in named cohorts (use --cohort NAME). Empty here;
    # supply your own via --config <yaml> or extend this dict locally.
    COHORT_CONFIG = {}

    # --- Config resolution: --config (pipeline YAML) or --cohort (built-in) ---
    if args.config is not None:
        import yaml
        config_path = args.config
        if not os.path.isabs(config_path):
            config_path = os.path.abspath(config_path)
        with open(config_path) as _f:
            _yaml = yaml.safe_load(_f)
        # Keys that are misspelt, or accepted and read by nothing, are named
        # here: a setting that silently did not apply is worse than an error.
        from rebveal._config_keys import config_key_warnings
        for _line in config_key_warnings(_yaml, context='call'):
            print(f"WARNING: {_line}", file=sys.stderr)
        _pipe = _yaml.get('pipeline', {})
        _outdir = _yaml.get('output_dir', 'results')
        if not os.path.isabs(_outdir):
            _outdir = os.path.join(os.path.dirname(config_path), _outdir)
        COHORT = 'config'
        CFG = {
            'pickles': [{'path': os.path.join(_outdir, 'rebveal_cell_genes.pkl'), 'key_map': {}}],
            'ncount_csv': os.path.join(_outdir, 'rebveal_ncount.csv'),
            'metadata_csv': os.path.join(_outdir, 'rebveal_metadata.csv'),
            'splice_pergene_csv': os.path.join(_outdir, 'splice', 'splice_pergene.csv'),
            'splice_scanner_csv': os.path.join(_outdir, 'splice', 'splice_scanner.csv'),
            'splice_junction_csv': os.path.join(_outdir, 'splice', 'junction_freq.csv'),
            'samples': [s['name'] for s in _yaml['samples']],
            # The substrate `_run` resolved from the BAM headers. Without it
            # the splice classifier falls back to NC_007605 patterns, which
            # match essentially nothing on a V01555.2 alignment (22 of 23
            # patterns differ) and silently blank the latency flags. `_run`
            # writes this key; forgetting to READ it left the handoff dead.
            'ebv_contigs': _yaml.get('ebv_contigs') or [],
            'barcode_suffix': '',
            'latency_genes': _yaml.get('latency_genes', _DEFAULT_CONFIG_LATENCY_GENES),
            'lytic_genes': _yaml.get('lytic_genes', ['BZLF1', 'BRLF1']),
            'paired': _pipe.get('paired', False),
        }
        if 'patient_groups' in _pipe:
            CFG['patient_groups'] = _pipe['patient_groups']
        # Every sample name of the study, when this call covers only one of
        # them (`rebveal run --sample`). Decides whether a bare barcode in a
        # per-cell table may be assigned to "the" sample.
        CFG['cohort_samples'] = [str(x) for x in (_yaml.get('cohort_samples') or [])]
        # {sample: matrix dir of its paired GEX run}; the barcodes there are
        # what that sample's metadata rows are checked against.
        CFG['metadata_reference_dirs'] = dict(
            _yaml.get('metadata_reference_dirs') or {})
        CFG['metadata_allow_unmatched'] = bool(
            _pipe.get('metadata_allow_unmatched', False))
        if (_pipe.get('eber_policy') is not None
                and _yaml.get('eber_policy') is not None
                and _pipe['eber_policy'] != _yaml['eber_policy']):
            sys.exit(
                f"ERROR: eber_policy is set twice and the values differ: "
                f"eber_policy: {_yaml['eber_policy']!r} at the top level and "
                f"pipeline.eber_policy: {_pipe['eber_policy']!r}. Keep one.")
        CFG['eber_policy'] = _pipe.get('eber_policy', _yaml.get('eber_policy'))
        # How `_run` verified that policy, if at all. 'unverifiable' means
        # the per-library EBER detector could not run (enriched / Solo.out
        # builds carry no per-UMI read support), so an `exclude` here was
        # never checked against the data. That has to reach the answer file.
        CFG['eber_policy_check'] = _pipe.get(
            'eber_policy_check', _yaml.get('eber_policy_check'))
        # Molecule floor. `load_pickle` has accepted `min_reads` for a while but
        # nothing could SET it: no config key, no flag, so the caller always ran
        # at 1 while a separate cluster-side adapter applied >=2. Two
        # paths, two different floors, and the resolved value was never written
        # down -- and a call set whose molecule floor is not recorded is not
        # reproducible. Default stays 1 so no historical number moves silently.
        CFG['min_reads_per_umi'] = int(
            _pipe.get('min_reads_per_umi', _yaml.get('min_reads_per_umi', 1)))
        if CFG['min_reads_per_umi'] < 1:
            raise ValueError(
                f"pipeline.min_reads_per_umi must be >= 1, got "
                f"{CFG['min_reads_per_umi']}")
        CFG['precision_filter'] = _pipe.get('precision_filter',
                                            _yaml.get('precision_filter'))
        CFG[_ATTEST_KEY] = _pipe.get(_ATTEST_KEY, _yaml.get(_ATTEST_KEY))
        _mljr = _pipe.get('min_latency_junction_reads',
                          _yaml.get('min_latency_junction_reads'))
        if _mljr is not None:
            if not isinstance(_mljr, int) or isinstance(_mljr, bool) or _mljr < 1:
                sys.exit(
                    f"ERROR: pipeline.min_latency_junction_reads must be a "
                    f"whole number >= 1, got {_mljr!r}.")
            MIN_LATENCY_JUNCTION_READS = _mljr
        CFG['min_latency_junction_reads'] = MIN_LATENCY_JUNCTION_READS
        CFG['eber_candidates'] = _pipe.get('eber_candidates')
        if not isinstance(CFG['eber_candidates'], (bool, type(None))):
            sys.exit(
                f"ERROR: pipeline.eber_candidates must be true or false, got "
                f"{CFG['eber_candidates']!r}.")
        # Set by `rebveal run`: whether the policy was written by the user or
        # defaulted from the library prep, the prep, and the libraries whose
        # EBER reads look like a bulk amplicon under an include policy.
        CFG['eber_policy_source'] = _yaml.get('eber_policy_source')
        CFG['library_prep'] = _yaml.get('library_prep')
        CFG['eber_policy_check_libraries'] = list(
            _yaml.get('eber_policy_check_libraries') or [])
        CFG['precision_min_latency_umi'] = _pipe.get(
            'precision_min_latency_umi', _yaml.get('precision_min_latency_umi'))
        CFG['precision_lytic_programme_umi'] = _pipe.get(
            'precision_lytic_programme_umi',
            _yaml.get('precision_lytic_programme_umi'))
        FDR_CUTOFF_T3 = args.fdr_t3 if args.fdr_t3 is not None else _pipe.get('fdr_t3', FDR_CUTOFF_T3)
        FDR_CUTOFF_T4 = _pipe.get('fdr_t4', FDR_CUTOFF_T4)
        if args.outdir is None:
            args.outdir = _outdir
        print(f"Config mode: {config_path}")
    else:
        COHORT = args.cohort
        if COHORT not in COHORT_CONFIG:
            print(f"ERROR: Unknown cohort '{COHORT}'. Available: {list(COHORT_CONFIG.keys())}")
            sys.exit(1)
        CFG = COHORT_CONFIG[COHORT]

    ALL_SAMPLES = CFG['samples']
    COHORT_SAMPLES = CFG.get('cohort_samples') or list(ALL_SAMPLES)
    METADATA_ALLOW_UNMATCHED = bool(CFG.get('metadata_allow_unmatched', False))
    METADATA_REFERENCE = {}
    for _s, _dir in (CFG.get('metadata_reference_dirs') or {}).items():
        if _s not in ALL_SAMPLES:
            continue
        from rebveal._capture_mode import read_cell_barcodes
        try:
            METADATA_REFERENCE[_s] = set(read_cell_barcodes(str(_dir)))
        except OSError as _exc:
            print(f"WARNING: could not read the paired GEX barcodes for {_s} "
                  f"from {_dir} ({_exc}); its metadata is checked against its "
                  f"own depth table instead", file=sys.stderr)
    JOIN_CAVEATS = []
    BARCODE_SUFFIX = CFG.get('barcode_suffix', '')
    GENE_NAME_MAP = CFG.get('gene_name_map', {})
    IS_PAIRED = CFG.get('paired', False)

    # --- EBER policy (see the EBER block in PARAMETERS) ---
    # CLI beats config beats the default. Applied to the latency panel BEFORE
    # anything derives from it, so EBER never becomes per-cell evidence under
    # the default policy. `_DEFAULT_CONFIG_LATENCY_GENES` itself is untouched --
    # it has to keep matching `_run._DEF_LATENCY` (tests/test_run.py).
    EBER_POLICY = resolve_eber_policy(args.eber_policy or CFG.get('eber_policy'))
    EBER_POLICY_CHECK = CFG.get('eber_policy_check')
    # Where the policy came from: a flag, the config, or a default. `rebveal
    # run` records its own answer; a bare `rebveal call` works it out here.
    if args.eber_policy:
        EBER_POLICY_SOURCE = 'cli'
    elif CFG.get('eber_policy_source') in ('default', 'config'):
        EBER_POLICY_SOURCE = CFG['eber_policy_source']
    else:
        EBER_POLICY_SOURCE = 'config' if CFG.get('eber_policy') else 'default'
    LATENCY_GENES_REQUESTED = list(CFG['latency_genes'])
    LATENCY_GENES = apply_eber_policy_to_genes(LATENCY_GENES_REQUESTED, EBER_POLICY)
    EBER_DROPPED = [g for g in LATENCY_GENES_REQUESTED if g not in LATENCY_GENES]
    PROGRAM_PROFILES = apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, EBER_POLICY)
    print(f"  EBER policy: {EBER_POLICY}"
          + (f" (dropped from latency panel: {EBER_DROPPED})" if EBER_DROPPED else ""))

    # --- eber_candidate tier (answer file only; see rebveal._eber_candidates) ---
    # On by default. It relabels untested B cells in ebv_positive_cells.csv
    # and never touches the tested set, so it is resolved here only so that
    # every EBER switch sits in one place.
    EBER_CANDIDATES_ENABLED = (
        _eber_candidates_setting(CFG.get('eber_candidates'))
        and not args.no_eber_candidates)
    EBER_ON_PANEL = [g for g in _EBER_CANDIDATE_GENES if g in LATENCY_GENES]

    # --- Read-support attestation (see rebveal._read_support) ---
    # A user's statement that an older count file holds 1 record per read
    # pair. CLI beats config. It lifts a stop, changes no count, and is
    # written into the answer file and summary.json.
    try:
        READ_SUPPORT_ATTESTED = _validate_attestation(
            args.read_support_attested or CFG.get(_ATTEST_KEY))
    except ValueError as _exc:
        sys.exit(f"ERROR: {_exc}")

    # --- Precision filter (STEP 5c) ---
    # CLI beats config beats the default (ON). Resolved here, next to the EBER
    # policy, so a reader sees every evidence-policy switch in one place.
    _pf_enabled = True
    _pf_cfg_val = CFG.get('precision_filter')
    if _pf_cfg_val is not None:
        _pf_enabled = bool(_pf_cfg_val)
    if args.no_precision_filter:
        _pf_enabled = False
    _pf_floor = CFG.get('precision_min_latency_umi')
    if args.precision_min_latency_umi is not None:
        _pf_floor = args.precision_min_latency_umi
    _pf_ie = CFG.get('precision_lytic_programme_umi')
    if args.precision_lytic_programme_umi is not None:
        _pf_ie = args.precision_lytic_programme_umi
    PRECISION_FILTER_CFG = PrecisionFilterConfig(
        enabled=_pf_enabled,
        min_latency_umi=int(_pf_floor) if _pf_floor is not None else 0,
        lytic_programme_umi=int(_pf_ie) if _pf_ie is not None else 0,
    )

    LYTIC_GENES = CFG['lytic_genes']
    ALL_TEST_GENES = LATENCY_GENES + LYTIC_GENES
    N_TEST_GENES = len(ALL_TEST_GENES)
    TEST_GENE_IDX = {g: i for i, g in enumerate(ALL_TEST_GENES)}

    DISPLAY = {
        'BYRF1_EBNA2': 'EBNA2', 'EBNA-LP_exon': 'EBNA-LP', 'EBNA-LP_locus': 'EBNA-LP',
        'EBNA3B': 'EBNA3B', 'EBNA3C': 'EBNA3C',
        'LMP1': 'LMP1', 'LMP2A': 'LMP2A', 'LMP2B': 'LMP2B',
        'EBER1': 'EBER1', 'EBER2': 'EBER2',
        'BALF5': 'BALF5', 'BOLF1': 'BOLF1', 'BNRF1': 'BNRF1', 'BXLF1': 'BXLF1',
        'BZLF1': 'BZLF1', 'BRLF1': 'BRLF1',
    }

    OUTDIR = args.outdir or f"{BASE}/results/rebveal/{COHORT}"
    os.makedirs(OUTDIR, exist_ok=True)

    # Patient groups for paired cohorts
    if IS_PAIRED:
        if 'patient_groups' in CFG:
            patient_groups = CFG['patient_groups']
        else:
            patient_groups = {}
            for _s in ALL_SAMPLES:
                _p = _s.rsplit('_', 1)
                if len(_p) == 2 and _p[1] in ('PRE', 'POST'):
                    patient_groups.setdefault(_p[0], []).append(_s)
                else:
                    patient_groups.setdefault(_s, []).append(_s)
    else:
        patient_groups = {s: [s] for s in ALL_SAMPLES}

    sample_to_group = {}
    for _grp, _samps in patient_groups.items():
        for _s in _samps:
            sample_to_group[_s] = _grp


    # ============================================================================
    # HELPER FUNCTIONS
    # ============================================================================
    def parse_cell(cell_str, all_samples):
        """Parse cell identifier into (sample, barcode_clean).

        Handles multi-underscore sample names (C_1_PRE_BARCODE-1) and
        double-prefix names (183_183_BARCODE-1) by trying longest sample
        prefix first. Falls back to rsplit for simple SAMPLE_BARCODE format.
        """
        cell = cell_str.strip('"')
        for s in sorted(all_samples, key=len, reverse=True):
            prefix2 = f"{s}_{s}_"
            if cell.startswith(prefix2):
                bc = cell[len(prefix2):]
                return (s, bc.replace('-1', '') if BARCODE_SUFFIX else bc)
            prefix1 = f"{s}_"
            if cell.startswith(prefix1):
                bc = cell[len(prefix1):]
                return (s, bc.replace('-1', '') if BARCODE_SUFFIX else bc)
        parts = cell.rsplit('_', 1)
        bc = parts[1] if len(parts) > 1 else cell
        return (parts[0], bc.replace('-1', '') if BARCODE_SUFFIX else bc)


    def key_to_splice_cellkey(key):
        """Convert internal key (sample, bc_clean) to splice scanner cell_key format."""
        sample, bc_clean = key
        if BARCODE_SUFFIX:
            return f"{sample}_{bc_clean}-1"
        return f"{sample}_{bc_clean}"




    # Splice classifier is loaded once per process from
    # rebveal/splice/references/nc_007605.yaml (default reference NC_007605.1;
    # legacy V01555.2 remains selectable via
    # JunctionClassifier.from_reference("V01555.2")). The YAML defines
    # anchor-wobble patterns (e.g. EBNA2 acceptor anchors at NC_007605
    # 36097, 36216, 36844, 36981, 37095, 37113 -- lifted from V01555.2
    # 48385, 48504, 49132, 49269, 49383, 49401 -- with tol=10-30) rather than
    # bounding-box ranges. This structurally excludes the EBNA2 polyproline
    # polyC zone (NC_007605 36401-36522; V01555.2 48689-48810) from any
    # pattern, preventing the chimera class that Fix A targeted.
    # See src/rebveal/splice/ for module docs.
    from rebveal.splice import get_classifier_for_contigs
    # Pick the pattern set matching the substrate these reads are on. 22 of the
    # 23 patterns differ between the bundled references, so defaulting to
    # NC_007605 on a V01555.2 alignment matches essentially nothing and blanks
    # the latency flags silently. `_run` records the resolved contigs in
    # call_config.yaml; falls back to the NC default when absent.
    _splice_classifier = get_classifier_for_contigs(CFG.get('ebv_contigs') or [])
    print(f"  Splice patterns: {_splice_classifier.reference}")
    # The latency-composition tier runs in its own module and must classify
    # against the same substrate, or the two tiers disagree about the genome.
    import rebveal._latency_composition as _latcomp
    _latcomp.SUBSTRATE_CONTIGS = list(CFG.get('ebv_contigs') or [])

    def classify_junction_latency(junction_coords_str):
        """Classify latency program from splice junction coordinates.

        Delegates to rebveal.splice.JunctionClassifier (NC_007605 patterns by
        default; legacy V01555.2 patterns selectable via from_reference).
        Returns a flat dict compatible with the legacy interface, plus new
        flags for ebna1_active, bzlf1_active, qp_ebna1_active, bmlf1_active,
        brlf1_active, btrf1_active, rpms1_active, bart_antisense_active.
        """
        cell_result = _splice_classifier.classify_cell(junction_coords_str)
        # Legacy interface expects all flags present (False default), so
        # populate any missing ones from the canonical flag list.
        legacy_flags = (
            "ebna2_active", "ebna_lp_active", "ebna3b_active", "ebna3c_active",
            "ebna1_active", "lmp1_active", "lmp2a_active", "bart_active",
            "bzlf1_active",
        )
        for f in legacy_flags:
            cell_result.flags.setdefault(f, False)
        # Extended flags newly exposed by the classifier
        extended_flags = (
            "qp_ebna1_active", "bmlf1_active", "brlf1_active", "btrf1_active",
            "rpms1_active", "bart_antisense_active",
        )
        for f in extended_flags:
            cell_result.flags.setdefault(f, False)
        return cell_result.to_dict()



    # ============================================================================
    # STEP 0: LOAD DATA
    # ============================================================================
    print("=" * 80)
    print(f"rEBVeal EBV CALLING {elapsed()}")
    print(f"  Cohort: {COHORT}")
    print(f"  FDR: T3={FDR_CUTOFF_T3}, T4(comparison)={FDR_CUTOFF_T4}")
    print(f"  Paired: {IS_PAIRED}")
    print(f"  Output: {OUTDIR}")
    print("=" * 80)

    print(f"\nLoading pickle(s)... {elapsed()}")
    pkl = {}
    # Unit and substrate of each pickle's read support, for summary.json and
    # the answer file's header. Reporting only.
    _pickle_read_support = []
    for pkl_cfg in CFG['pickles']:
        pkl_path = pkl_cfg['path']
        key_map = pkl_cfg['key_map']
        print(f"  {pkl_path}")
        # One read of the file serves every summary below; a cohort pickle is
        # large, and each of them used to unpickle it again.
        try:
            from rebveal._pickle_compat import load_raw as _load_raw
            _raw_once = _load_raw(pkl_path)
        except Exception:                                        # noqa: BLE001
            _raw_once = None     # each reader below reports its own error
        from rebveal._run_provenance import (
            pickle_read_support as _pickle_read_support_of)
        _pickle_read_support.append(
            _pickle_read_support_of(pkl_path, _raw_once))
        try:
            fmt = detect_format_version(pkl_path, raw=_raw_once)
            print(f"    format version: v{fmt}")
        except ValueError as _exc:
            # A v1 pickle (a count per gene, no UMIs) cannot be read by
            # anything below; say so in one line.
            if 'legacy v1' in str(_exc):
                sys.exit(f"ERROR: {_exc}")
            fmt = None
        except FileNotFoundError:
            fmt = None
        _min_reads = int(CFG.get('min_reads_per_umi', 1) or 1)
        # A matrix-built pickle stores exactly 1 read per molecule, so a floor
        # above 1 would drop every molecule and the sample would read as empty.
        if _min_reads > 1 and not _carries_read_support(pkl_path, raw=_raw_once):
            sys.exit(
                f"ERROR: pipeline.min_reads_per_umi={_min_reads} cannot be "
                f"applied to {pkl_path}. It was built from a STARsolo matrix "
                "(count_substrate: matrix), which is already UMI-collapsed and "
                "records no per-molecule read support, so every molecule would "
                "be dropped and the sample would read as empty. Set "
                "min_reads_per_umi: 1, or count from the BAM "
                "(count_substrate: bam) to apply a read-support floor.")
        # A pickle built before 1.18.0 counted the 2 alignments of one read
        # pair as 2 reads. Its numbers must not meet a read-support floor
        # unless the user attests they equal read-pair counts. A pickle with
        # no sidecar is treated the same: removing provenance opens nothing.
        _floor_reasons = []
        if _min_reads > 1:
            _floor_reasons.append(f"min_reads_per_umi is {_min_reads}")
        if EBER_CANDIDATES_ENABLED and EBER_POLICY == 'include':
            _floor_reasons.append(
                "the eber_candidate tier is on (it needs 2 read pairs)")
        if _raw_once is not None:
            _rs_check = _check_read_support(
                pkl_path, _raw_once,
                _carries_read_support(pkl_path, raw=_raw_once),
                floor_reasons=_floor_reasons, attested=READ_SUPPORT_ATTESTED)
            if _rs_check.error:
                sys.exit(f"ERROR: {_rs_check.error}")
            for _note in _rs_check.notes:
                print(f"    {'WARNING' if _rs_check.source == _SOURCE_ATTESTED else 'NOTE'}"
                      f": {_note}")
            READ_SUPPORT_CHECKS.append(_rs_check)
        raw_pkl = _load_pickle_compat(pkl_path, min_reads=_min_reads,
                                     raw=_raw_once)
        # Molecules counted ACROSS genes, for REPORTING only. Summing the
        # per-gene vector counts (gene, UMI) pairs, so a molecule landing on two
        # overlapping features (EBV_DEL_region/LF2, BALF4/A73) is counted twice
        # -- ~5-6% inflation on the 20260829 cohort. The per-gene vectors that
        # the GLM and the deviance tests consume are deliberately untouched.
        try:
            from rebveal._pickle_compat import distinct_umi_counts
            _dist = distinct_umi_counts(pkl_path, min_reads=_min_reads,
                                        raw=_raw_once)
            for _rk, _tm in _dist.items():
                _ik = key_map.get(_rk, _rk) if key_map else _rk
                for _th, _bcs in _tm.items():
                    for _bc, _n in _bcs.items():
                        DISTINCT_UMI[(_ik, _th, _bc)] = _n
            from rebveal._pickle_compat import distinct_umi_counts_for_genes
            _lat_names = set(LATENCY_GENES) | {
                _raw for _raw, _canon in (GENE_NAME_MAP or {}).items()
                if _canon in LATENCY_GENES}
            for _rk, _tm in distinct_umi_counts_for_genes(
                    pkl_path, _lat_names, min_reads=_min_reads,
                    raw=_raw_once).items():
                _ik = key_map.get(_rk, _rk) if key_map else _rk
                for _th, _bcs in _tm.items():
                    for _bc, _n in _bcs.items():
                        DISTINCT_LATENCY_UMI[(_ik, _th, _bc)] = _n
            DISTINCT_LATENCY_READY.append(pkl_path)
        except Exception as _exc:                                # noqa: BLE001
            print(f"    WARNING: distinct-UMI map unavailable ({_exc}); "
                  f"molecule counts will be gene-UMI pairs")
        # The eber_candidate tier needs each EBER molecule's UMI and read
        # count, which only the raw pickle holds. A failure here switches the
        # tier off for these samples; it cannot touch a call.
        try:
            # Read support is a property of each sample, not of the file: a
            # pickle can hold a BAM-counted sample beside a matrix-built one.
            for _rk in (_raw_once or {}):
                _one = {_rk: _raw_once[_rk]}
                _ok = fmt == 2 and _carries_read_support(pkl_path, raw=_one)
                EBER_SCREENABLE[key_map.get(_rk, _rk) if key_map else _rk] = _ok
                if _ok and EBER_CANDIDATES_ENABLED and EBER_POLICY == 'include':
                    EBER_MOLECULES.update(_collect_eber_molecules(
                        _one, _min_reads, GENE_NAME_MAP, key_map,
                        genes=EBER_ON_PANEL))
        except Exception as _exc:                                # noqa: BLE001
            print(f"    WARNING: could not screen EBER molecules ({_exc}); "
                  f"the eber_candidate tier is off for this pickle")
            for _rk in (_raw_once or {}):
                EBER_SCREENABLE[key_map.get(_rk, _rk) if key_map else _rk] = False
        _raw_once = None
        if _min_reads > 1:
            print(f"    molecule floor: >={_min_reads} read pairs per UMI")
        for raw_key, data in raw_pkl.items():
            internal_key = key_map.get(raw_key, raw_key) if key_map else raw_key
            if internal_key not in ALL_SAMPLES:
                continue
            if GENE_NAME_MAP:
                remapped = {}
                for thresh, barcodes in data.items():
                    rb = {}
                    for bc, genes in barcodes.items():
                        rg = {}
                        for gname, count in genes.items():
                            canonical = GENE_NAME_MAP.get(gname, gname)
                            if canonical in TEST_GENE_IDX:
                                rg[canonical] = rg.get(canonical, 0) + count
                        rb[bc] = rg
                    remapped[thresh] = rb
                pkl[internal_key] = remapped
            else:
                pkl[internal_key] = data
            print(f"    {internal_key}: loaded")
        del raw_pkl

    # Threshold selection deferred until after cell type metadata is loaded (needs bcell_set).
    # Use default threshold temporarily for gene discovery.
    FORCED_THRESHOLD = args.threshold
    sample_threshold = {}  # will be populated after metadata load
    threshold_reports = {}

    # Temporary: use most permissive threshold for gene discovery
    _temp_threshold = FORCED_THRESHOLD if FORCED_THRESHOLD is not None else THRESHOLD_OPTIONS[0]
    for sample in ALL_SAMPLES:
        if sample in pkl:
            sample_threshold[sample] = _temp_threshold

    # Gene discovery and threshold selection happen after cell type loading (below).

    # --- Load nCount ---
    print(f"\n  nCount: {CFG['ncount_csv']}")
    ncount = {}
    with open(CFG['ncount_csv'], newline='', encoding=CSV_ENCODING) as f:
        reader = csv.DictReader(f)
        nc_col = None
        for col in ['nCount_RNA', 'nCount']:
            if col in reader.fieldnames:
                nc_col = col
                break
        if nc_col is None:
            raise ValueError("nCount CSV needs 'nCount_RNA' or 'nCount' column")
        # Cell IDs go through one reader per table, so a GEM-well suffix or a
        # missing sample prefix is read the same way here and in the metadata.
        nc_ids = CellKeyReader(ALL_SAMPLES, 'depth table (nCount)',
                               cohort=COHORT_SAMPLES)
        try:
            nc_id_cols = find_id_columns(reader.fieldnames, 'depth table (nCount)')
        except CellJoinError as exc:
            sys.exit(f"ERROR: {exc}")
        if nc_id_cols.note:
            print(f"  {nc_id_cols.note}")
        for row in reader:
            key = nc_id_cols.key(row, nc_ids)
            val = row[nc_col].strip()
            if not val:
                continue
            ncount[key] = float(val)
    # Provisional. `ncount` has historically been a CellRanger filtered matrix,
    # i.e. cells only, so its keys doubled as the cell list. That conflates two
    # different things: host DEPTH (wanted for every barcode, cells and empty
    # droplets alike, because the ambient GLM regresses on it) and CELL
    # MEMBERSHIP (which the metadata is the authority on).
    #
    # Keeping them fused means supplying depths for empty droplets silently
    # reclassifies them as cells, and the ambient null loses the only
    # population that is guaranteed not to be under test. That is exactly what
    # happened on LCL2: giving 29,799 empties a depth turned them into "cells"
    # and the null fell back to the infected cells themselves.
    #
    # Re-derived from the metadata below, once cell types are known.
    cell_set = set(ncount.keys())
    ncount_keys_n = len(cell_set)

    # --- Load cell types ---
    bcell_set = set()
    tcell_set = set()
    nonbcell_set = set()
    # A cell the annotation cannot place. 1.17.1 had two buckets and no third
    # option: a doublet-flagged or evidence-poor barcode either joined the
    # cells under test or joined the non-B negative set -- the one population
    # that has to be clean, because it fits the ambient GLM, calibrates the
    # threshold and defines the false-positive rate. Dropping the row instead
    # is a different wrong answer: a barcode absent from the metadata but
    # present in `ncount` becomes an EMPTY DROPLET, i.e. ambient reference.
    # An excluded barcode is a real cell that is simply not scored: it is in
    # neither set, and it is NOT an empty droplet.
    excluded_set = set()

    with open(CFG['metadata_csv'], newline='', encoding=CSV_ENCODING) as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []

        bcell_col = None
        broad_celltype_col = None
        for col in ['is_b_cell', 'is_bcell']:
            if col in fields:
                bcell_col = col
                break
        if bcell_col is None:
            for col in ['broad_celltype', 'celltype']:
                if col in fields:
                    broad_celltype_col = col
                    break
        all_are_bcells = bcell_col is None and broad_celltype_col is None

        tcell_col = None
        for col in ['is_tcell', 'is_t_cell']:
            if col in fields:
                tcell_col = col
                break

        # Absent column, empty value, or anything but TRUE/1 means FALSE, so a
        # 1.17.1-shaped file behaves exactly as it did.
        exclude_col = 'exclude' if 'exclude' in fields else None

        md_ids = CellKeyReader(ALL_SAMPLES, 'metadata table',
                               cohort=COHORT_SAMPLES)
        try:
            md_id_cols = find_id_columns(fields, 'metadata table')
        except CellJoinError as exc:
            sys.exit(f"ERROR: {exc}")
        if md_id_cols.note:
            print(f"  {md_id_cols.note}")
        for row in reader:
            key = md_id_cols.key(row, md_ids)

            # `exclude` outranks every label on the row, including is_tcell:
            # a cell that cannot be placed cannot be a known negative either.
            if exclude_col and row[exclude_col].strip('"').strip().upper() in ('TRUE', '1'):
                excluded_set.add(key)
                continue

            if all_are_bcells:
                bcell_set.add(key)
            elif broad_celltype_col:
                ct = row[broad_celltype_col].strip('"')
                if ct in ('B_cell', 'Plasma_cell', 'Plasma'):
                    bcell_set.add(key)
                else:
                    nonbcell_set.add(key)
                    if ct == 'T_cell':
                        tcell_set.add(key)
            else:
                is_b = row[bcell_col].strip('"').upper() in ('TRUE', '1')
                if is_b:
                    bcell_set.add(key)
                else:
                    nonbcell_set.add(key)

            if tcell_col:
                is_t = row[tcell_col].strip('"').upper() in ('TRUE', '1')
                if is_t:
                    tcell_set.add(key)

        if all_are_bcells:
            for key in cell_set:
                if (key not in bcell_set and key not in excluded_set
                        and key[0] in set(ALL_SAMPLES)):
                    nonbcell_set.add(key)

    # Exclusion is authoritative even when a barcode also appears on a
    # non-excluded row. Duplicate rows are undefined behaviour otherwise, and
    # the entire point of the column is that these two sets stay clean.
    if excluded_set:
        bcell_set -= excluded_set
        nonbcell_set -= excluded_set
        tcell_set -= excluded_set

    # A table whose IDs do not line up does not raise on its own: it matches
    # nothing, every real cell falls out of the cell set, and the run ends with
    # a believable B-cell count and zero calls. Stop instead, before any
    # number is written.
    try:
        _pkl_keys = {(s, bc) for s in ALL_SAMPLES if s in pkl
                     for inner in pkl[s].values() for bc in inner}
        _annotated = bcell_set | nonbcell_set | tcell_set | excluded_set
        for _line in check_depth_join(nc_ids, ncount, _pkl_keys,
                                      'the count pickle', annotated=_annotated):
            print(f"  WARNING: {_line}")
        check_conflicting_labels(md_ids, bcell_set, nonbcell_set)
        # What a sample's metadata rows must line up with: its depth table, or
        # the barcodes of a paired GEX run when the config names one. An
        # enriched library calls few of its own cells, so its own depth table
        # is the wrong yardstick for labels that came from the paired GEX.
        _reference = {k for k in ncount if k[0] not in METADATA_REFERENCE}
        for _s, _bcs in METADATA_REFERENCE.items():
            _reference.update((_s, _bc) for _bc in _bcs)
        _ref_name = (f"the depth table ({CFG['ncount_csv']})"
                     if not METADATA_REFERENCE else
                     "the reference barcodes (paired GEX run, else the depth table)")
        JOIN_CAVEATS = check_table_join(
            md_ids, _annotated, _reference, _ref_name,
            allow_unmatched=METADATA_ALLOW_UNMATCHED)
        for _line in JOIN_CAVEATS:
            print(f"  WARNING: {_line}")
    except CellJoinError as exc:
        sys.exit(f"ERROR: {exc}")

    # Zero B cells in the samples of this run leaves nothing to test. Say so
    # here; further down it surfaces as an index error on an empty matrix.
    _run_samples = set(ALL_SAMPLES)
    if _annotated and not any(k[0] in _run_samples for k in bcell_set):
        sys.exit(
            "ERROR: the metadata table labels 0 B cells in "
            f"{', '.join(ALL_SAMPLES)}, so there is no cell to call. Check "
            "that the `is_b_cell` column holds TRUE/FALSE (or that the cell "
            "type labels name B or plasma cells) and that the cell IDs carry "
            "the sample names of this config.")

    print(f"  B cells: {len(bcell_set):,}")
    print(f"  Non-B cells: {len(nonbcell_set):,}")
    print(f"  T cells: {len(tcell_set):,}")
    if excluded_set:
        print(f"  Excluded cells: {len(excluded_set):,} (metadata `exclude`; "
              f"in neither the B set nor the non-B negative set, and NOT "
              f"treated as empty droplets)")

    # The metadata is the authority on what is a cell; `ncount` is only depth.
    # Separating them is what lets a depth be supplied for empty droplets --
    # the one population guaranteed not to be under test -- without those
    # droplets being counted as cells.
    # Excluded cells belong in `cell_set`: that is what keeps them OUT of the
    # empty-droplet ambient reference (STEP 1 routes `key not in cell_set` to
    # `empty_vec`) without putting them into either scored population.
    annotated_cells = bcell_set | nonbcell_set | tcell_set | excluded_set
    if annotated_cells:
        extra_in_ncount = ncount_keys_n - len(annotated_cells & set(ncount))
        cell_set = annotated_cells
        if extra_in_ncount > 0:
            print(f"  nCount carries {extra_in_ncount:,} barcode(s) the metadata does "
                  f"not annotate as cells; treating them as ambient (empty droplets). "
                  f"If they are really cells, add them to the metadata.")
    else:
        print("  metadata annotates no cells; falling back to nCount keys as the "
              "cell list, so no empty-droplet ambient reference is available.")

    # --- Adaptive threshold selection (now that cell types are loaded) ---
    # First pass: discover all genes across all thresholds
    _all_genes_discovery = set()
    for sample in ALL_SAMPLES:
        if sample not in pkl:
            continue
        for t in THRESHOLD_OPTIONS:
            for bc, genes in pkl[sample].get(t, {}).items():
                _all_genes_discovery.update(genes.keys())
    _all_genes_sorted = sorted(_all_genes_discovery)
    _all_gene_idx = {g: i for i, g in enumerate(_all_genes_sorted)}
    _test_idx_calib = [_all_gene_idx[g] for g in LATENCY_GENES if g in _all_gene_idx]

    if FORCED_THRESHOLD is not None:
        print(f"\n  Threshold FORCED to {FORCED_THRESHOLD}")
        sample_threshold = {}
        for sample in ALL_SAMPLES:
            if sample not in pkl:
                print(f"    {sample}: not in pickle, skipping")
                continue
            data = pkl[sample].get(FORCED_THRESHOLD, {})
            if len(data) > 0:
                total_umi = sum(sum(g.values()) for g in data.values())
                print(f"    {sample}: T={FORCED_THRESHOLD} (mean={total_umi/len(data):.1f}, {len(data)} bcs)")
                sample_threshold[sample] = FORCED_THRESHOLD
            else:
                print(f"    {sample}: no data at T={FORCED_THRESHOLD}, skipping")
    else:
        print(f"\n  Adaptive threshold selection (non-B FP calibration, target={CALIBRATION_FDR_TARGET}):")
        sample_threshold = {}
        for sample in ALL_SAMPLES:
            if sample not in pkl:
                print(f"    {sample}: not in pickle, skipping")
                continue

            # Build barcode sets for this sample (just barcodes, no sample prefix)
            bcell_bcs = {bc for (s, bc) in bcell_set if s == sample}
            nonbcell_bcs = {bc for (s, bc) in nonbcell_set if s == sample}
            cell_bcs = {bc for (s, bc) in cell_set if s == sample}

            selected, report = calibrate_threshold(
                pkl[sample], THRESHOLD_OPTIONS,
                bcell_bcs, nonbcell_bcs, cell_bcs,
                _all_genes_sorted, _test_idx_calib,
                ncount, sample,
                CALIBRATION_FDR_TARGET, MIN_NONB_FOR_CALIBRATION,
            )
            sample_threshold[sample] = selected
            threshold_reports[sample] = report

            # Print report
            r = report.get(selected, {})
            fp_str = f"FP={r.get('n_fp', '?')}/{r.get('n_nonb', '?')}" if r.get('status') == 'calibrated' else r.get('status', 'unknown')
            print(f"    {sample}: T={selected} ({fp_str})")

            _how = report.get('_selection', {}).get('how')
            if _how and _how != 'calibrated':
                print(f"    *** WARNING [{sample}]: threshold was NOT calibrated "
                      f"(reason: {_how}).")
                if _how == 'fallback_uncalibrated_no_nonb_signal':
                    print(f"    *** No threshold could be calibrated: too few non-B cells "
                          f"carry any EBV signal to estimate a false-positive rate from.")
                    print(f"    *** Defaulting to the MOST PERMISSIVE threshold "
                          f"({selected}), because an uncalibratable sample is evidence "
                          f"of GOOD specificity, not bad.")
                    print(f"    *** Sanity-check the non-B call count in the output; if it "
                          f"is not ~0, re-run with --threshold set explicitly.")

            for t in THRESHOLD_OPTIONS:
                rt = report.get(t, {})
                if rt.get('status') == 'calibrated':
                    marker = " <-- SELECTED" if t == selected else ""
                    tested = rt.get('n_nonb_tested', '?')
                    print(f"      t={t}: FP={rt['n_fp']}/{rt['n_nonb']} "
                          f"(tested={tested}, rate={rt['fp_rate']:.4f}, "
                          f"GLM a={rt.get('glm_a', 0):.2f} b={rt.get('glm_b', 0):.2f}, "
                          f"{'PASS' if rt['passes'] else 'FAIL'}){marker}")
                elif rt.get('status'):
                    print(f"      t={t}: {rt['status']}")

    # Re-discover genes with selected thresholds
    all_genes_set = set()
    for sample in ALL_SAMPLES:
        if sample not in pkl or sample not in sample_threshold:
            continue
        for bc, genes in pkl[sample].get(sample_threshold[sample], {}).items():
            all_genes_set.update(genes.keys())

    ALL_GENES = sorted(all_genes_set)
    N_ALL_GENES = len(ALL_GENES)
    ALL_GENE_IDX = {g: i for i, g in enumerate(ALL_GENES)}
    print(f"\n  {N_ALL_GENES} EBV genes discovered (at selected thresholds)")

    # Test gene indices within ALL_GENES
    TEST_GENES = [g for g in LATENCY_GENES if g in ALL_GENE_IDX]
    N_LATENCY = len(TEST_GENES)
    TEST_IDX = [ALL_GENE_IDX[g] for g in TEST_GENES]
    LYTIC_FOUND = [g for g in LYTIC_GENES if g in ALL_GENE_IDX]
    LYTIC_IDX = [ALL_GENE_IDX[g] for g in LYTIC_FOUND]
    print(f"  {N_LATENCY} latency genes: {TEST_GENES}")
    print(f"  {len(LYTIC_FOUND)} lytic genes: {LYTIC_FOUND}")

    # Latency-gene-only indices
    LATENCY_ONLY_IDX = {g: i for i, g in enumerate(TEST_GENES)}
    N_LAT_GENES = len(TEST_GENES)

    # --- Load splice data (both formats) ---
    # v8-style splice scanner (for T1/T2)
    HAS_SPLICE_SCANNER = False
    splice_scanner_data = {}
    repro_junctions = set()

    scanner_csv = CFG.get('splice_scanner_csv', '')
    junction_csv = CFG.get('splice_junction_csv', '')

    if scanner_csv and os.path.exists(scanner_csv):
        print(f"\n  Splice scanner: {scanner_csv}")
        if junction_csv and os.path.exists(junction_csv):
            with open(junction_csv) as f:
                for row in csv.DictReader(f):
                    if row['splice_type'] != 'non-canonical' and int(row['n_barcodes']) >= 2:
                        repro_junctions.add(row['junction_start'] + '-' + row['junction_end'])
            print(f"  Reproducible canonical junctions: {len(repro_junctions):,}")

        with open(scanner_csv) as f:
            for row in csv.DictReader(f):
                n_can = int(row['canonical_spliced'])
                jcoords = row.get('junction_coords', '').split('|') if row.get('junction_coords') else []
                has_repro = any(j in repro_junctions for j in jcoords)
                jc_raw = row.get('junction_coords', '')
                splice_scanner_data[row['cell_key']] = {
                    'canonical': n_can,
                    'mapq255_canonical': int(row.get('mapq255_canonical', 0)),
                    'has_repro_junction': has_repro,
                    'genes': row.get('genes_canonical', ''),
                    'total_ebv_reads': int(row.get('total_ebv_reads', 0)),
                    'junction_coords': jc_raw,
                    'junction_read_counts': row.get('junction_read_counts', ''),
                    'canonical_spliced': n_can,
                    'junction_latency': classify_junction_latency(jc_raw),
                }
        # Dual-format alias: some scanner CSVs (e.g. LCL, Younis pre-Apr-22) write
        # cell_keys without the barcode_suffix (e.g. "SAMPLE_AAAC..." instead of
        # "SAMPLE_AAAC...-1"). Cohort cfgs with barcode_suffix='-1' build the suffixed
        # form in key_to_splice_cellkey(), so the lookup misses 100% of cells.
        # Register both forms here so the lookup hits regardless of CSV provenance.
        if BARCODE_SUFFIX:
            _aliases_added = 0
            for ck in list(splice_scanner_data.keys()):
                if not ck.endswith(BARCODE_SUFFIX):
                    alias = f"{ck}{BARCODE_SUFFIX}"
                    if alias not in splice_scanner_data:
                        splice_scanner_data[alias] = splice_scanner_data[ck]
                        _aliases_added += 1
            if _aliases_added > 0:
                print(f"  Registered {_aliases_added:,} '{BARCODE_SUFFIX}' suffix aliases (scanner CSV missing barcode_suffix)")
        n_with_can = sum(1 for v in splice_scanner_data.values() if v['canonical'] >= 1)
        print(f"  Scanner barcodes: {len(splice_scanner_data):,}, with canonical: {n_with_can:,}")
        HAS_SPLICE_SCANNER = True

    # v3-style splice per-gene (for characterization + fallback T2)
    HAS_SPLICE_PERGENE = False
    splice_pergene = defaultdict(dict)
    splice_total = defaultdict(int)
    splice_test_total = defaultdict(int)
    _test_set = set(ALL_TEST_GENES)

    pergene_csv = CFG.get('splice_pergene_csv', '')
    if pergene_csv and os.path.exists(pergene_csv):
        print(f"\n  Splice per-gene: {pergene_csv}")
        with open(pergene_csv) as f:
            reader = csv.DictReader(f)
            if 'n_spliced_umis' in reader.fieldnames and 'gene' in reader.fieldnames:
                for row in reader:
                    key = (row['sample'], row['barcode'])
                    gene = row['gene']
                    n_all = int(row['n_spliced_umis'])
                    splice_pergene[key][gene] = n_all
                    splice_total[key] += n_all
                    if gene in _test_set:
                        splice_test_total[key] += n_all
                HAS_SPLICE_PERGENE = True
        print(f"  Barcodes with splice: {len(splice_total):,}")


    # ============================================================================
    # STEP 1: BUILD CELL VECTORS
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 1: Build cell vectors {elapsed()}")
    print("=" * 80)

    bcell_vec = {}     # B cells (test targets)
    nonbcell_vec = {}  # non-B cells (ambient reference for T5)
    empty_vec = {}     # empty droplets (ambient reference for T3/T4)

    for sample in ALL_SAMPLES:
        if sample not in pkl or sample not in sample_threshold:
            continue
        data = pkl[sample].get(sample_threshold[sample], {})
        n_bc, n_nb, n_empty = 0, 0, 0
        for bc, genes in data.items():
            vec = np.array([genes.get(g, 0) for g in ALL_GENES], dtype=float)
            key = (sample, bc)
            if key in bcell_set:
                bcell_vec[key] = vec
                n_bc += 1
            elif key in nonbcell_set:
                nonbcell_vec[key] = vec
                n_nb += 1
            elif key not in cell_set:
                empty_vec[key] = vec
                n_empty += 1
        print(f"  {sample}: {n_bc} B, {n_nb} non-B, {n_empty} empty")

    # Zero-pad cells not in pickle
    for key in bcell_set:
        if key not in bcell_vec and key[0] in set(ALL_SAMPLES):
            bcell_vec[key] = np.zeros(N_ALL_GENES)
    for key in nonbcell_set:
        if key not in nonbcell_vec and key[0] in set(ALL_SAMPLES):
            nonbcell_vec[key] = np.zeros(N_ALL_GENES)

    # Empty droplets carrying NO viral molecule. `empty_vec` above is built by
    # walking the PICKLE, which only holds barcodes with a viral read, so every
    # empty in it carries EBV by construction. Fitting an ambient rate on that
    # population has a numerator and no denominator: on 62 ANCA libraries it
    # saw 56 empties where the depth tables hold 5,049,105 non-cell droplets,
    # of which 54 carry a molecule. Measured that way the ambient rate is
    # 1.1e-5 per droplet pooled, and about 1.1e-4 once matched to cell depth.
    #
    # These carry no vector (a zero adds nothing to a composition) and would
    # cost gigabytes if materialised, so they are kept as depths per sample
    # and fed to the ambient GLM as y = 0 at their own log depth. Without them
    # the GLM's empty arm is fit on an all-positive population, which
    # OVERSTATES ambient and makes real cells harder to call: the exact
    # failure the empty-droplet arm exists to prevent.
    _samples_set = set(ALL_SAMPLES)
    empty_zero_depth = {s: [] for s in ALL_SAMPLES}  # {sample: [host depth]}
    for key, _d in ncount.items():
        if key[0] in _samples_set and key not in cell_set and key not in empty_vec:
            empty_zero_depth[key[0]].append(_d)
    n_empty_zero = sum(len(v) for v in empty_zero_depth.values())
    if n_empty_zero:
        print(f"  Empty droplets with no viral molecule: {n_empty_zero:,} "
              f"(the ambient denominator; they enter the GLM at y=0)")

    n_nz_b = sum(1 for v in bcell_vec.values() if v.sum() > 0)
    n_nz_nb = sum(1 for v in nonbcell_vec.values() if v.sum() > 0)
    print(f"\n  B cells: {len(bcell_vec):,} ({n_nz_b:,} with EBV)")
    print(f"  Non-B cells: {len(nonbcell_vec):,} ({n_nz_nb:,} with EBV)")
    print(f"  Empty droplets: {len(empty_vec):,}")

    # Pre-extract strict-threshold latency sums for stability annotation (STEP 9c)
    # before freeing the pickle from memory
    strict_threshold_lat = {}  # {(sample, barcode): latency_umi_sum_at_strict_t}
    for sample in ALL_SAMPLES:
        if sample not in pkl or sample not in sample_threshold:
            continue
        t_selected = sample_threshold[sample]
        t_idx = THRESHOLD_OPTIONS.index(t_selected) if t_selected in THRESHOLD_OPTIONS else -1
        if t_idx < 0 or t_idx >= len(THRESHOLD_OPTIONS) - 1:
            continue
        t_strict = THRESHOLD_OPTIONS[t_idx + 1]
        strict_data = pkl[sample].get(t_strict, {})
        lat_genes_set = set(LATENCY_GENES)
        for bc, genes in strict_data.items():
            lat_sum = sum(v for g, v in genes.items() if g in lat_genes_set)
            if lat_sum > 0:
                strict_threshold_lat[(sample, bc)] = lat_sum

    print(f"\n  Pre-extracted {len(strict_threshold_lat):,} barcodes with latency UMI at strict threshold")

    del pkl


    # ============================================================================
    # STEP 2: AMBIENT MODEL (empty droplets for gene proportions)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 2: Ambient model {elapsed()}")
    print("=" * 80)

    pooled_empty = np.zeros(N_ALL_GENES)
    sample_empty_total = defaultdict(lambda: np.zeros(N_ALL_GENES))
    sample_empty_n = Counter()

    for k, v in empty_vec.items():
        pooled_empty += v
        sample_empty_total[k[0]] += v
        sample_empty_n[k[0]] += 1

    pooled_smoothed = pooled_empty + AMBIENT_PSEUDOCOUNT
    pooled_p = pooled_smoothed / pooled_smoothed.sum()

    # Latency-gene-only proportions (for T3 deviance test)
    pooled_lat_raw = pooled_empty[TEST_IDX]
    pooled_lat_smoothed = pooled_lat_raw + AMBIENT_PSEUDOCOUNT
    pooled_lat_p = pooled_lat_smoothed / pooled_lat_smoothed.sum()

    print(f"  Pooled: {len(empty_vec):,} empties, UMI={pooled_empty.sum():.0f}")

    sample_p = {}           # all-gene proportions
    sample_lat_p = {}       # latency-gene proportions
    sample_test_p = {}      # test-gene (latency+lytic) proportions

    for s in ALL_SAMPLES:
        raw = sample_empty_total[s]
        n_e = sample_empty_n[s]
        if n_e >= MIN_EMPTY_DROPLETS and raw.sum() > 0:
            sm = raw + AMBIENT_PSEUDOCOUNT
            sample_p[s] = sm / sm.sum()
            lat_raw = raw[TEST_IDX]
            lat_sm = lat_raw + AMBIENT_PSEUDOCOUNT
            sample_lat_p[s] = lat_sm / lat_sm.sum()
            # Test-gene proportions for composition LR
            test_raw = np.array([raw[ALL_GENE_IDX[g]] for g in ALL_TEST_GENES if g in ALL_GENE_IDX])
            test_sm = test_raw + AMBIENT_PSEUDOCOUNT
            sample_test_p[s] = test_sm / test_sm.sum()
            print(f"  {s}: {n_e:,} empties, UMI={raw.sum():.0f}")
        else:
            sample_p[s] = pooled_p
            sample_lat_p[s] = pooled_lat_p
            test_raw = np.array([pooled_empty[ALL_GENE_IDX[g]] for g in ALL_TEST_GENES if g in ALL_GENE_IDX])
            test_sm = test_raw + AMBIENT_PSEUDOCOUNT
            sample_test_p[s] = test_sm / test_sm.sum()
            print(f"  {s}: {n_e} empties (< {MIN_EMPTY_DROPLETS}), using pooled")


    # ============================================================================
    # STEP 3: POISSON GLMs (for T3/T4 expected counts)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 3: Poisson GLMs {elapsed()}")
    print("=" * 80)

    sample_glm_lat = {}
    sample_glm_all = {}

    # Every depth below is read with ncount.get(k, 0). A barcode the depth
    # table never mentions therefore enters the GLM at depth 0, log(0+1) = 0,
    # which drags the intercept down and flattens the slope. check_depth_join
    # only stops a TOTAL mismatch (no overlap, or barcodes spelled a different
    # way); a partial miss would otherwise bias the ambient null in silence.
    # Count it here, print it, and record it in summary.json.
    _glm_keys = set(bcell_vec) | set(nonbcell_vec) | set(empty_vec)
    depth_missing_n = sum(1 for k in _glm_keys if k not in ncount)
    depth_missing_frac = depth_missing_n / len(_glm_keys) if _glm_keys else 0.0
    if depth_missing_n:
        print(f"  WARNING: {depth_missing_n:,} of {len(_glm_keys):,} barcodes "
              f"({depth_missing_frac:.1%}) have no row in the depth table and "
              f"enter the ambient GLM at depth 0. The ambient null is biased "
              f"low for them. Check that {CFG['ncount_csv']} covers every "
              f"barcode in the metadata table.")

    keys_all = sorted(bcell_vec.keys())
    all_d = np.array([ncount.get(k, 0) for k in keys_all])
    all_y_lat = np.array([bcell_vec[k][TEST_IDX].sum() for k in keys_all])
    all_y_all = np.array([bcell_vec[k].sum() for k in keys_all])
    all_ld = np.log(all_d + 1)

    # --- DEFECT C1: the latency GLM is the ambient null, so fit it on the
    # cells that CANNOT be positive. Non-B cells cannot harbour EBV; whatever
    # latency UMIs they carry are ambient, which is exactly the quantity this
    # GLM is supposed to predict. Fitting on all B cells untrimmed (what this
    # did before) meant the positives set their own expectation: at 5% true
    # prevalence the predicted ambient inflates 5.6x, at 100% it inflates 96.8x,
    # and an obligate-positive line like LCL2 becomes nearly uncallable.
    # Fallback for B-cell-only cohorts is a TRIMMED B-cell fit -- worse, but
    # explicit, and recorded in summary.json as glm_latency_source.
    keys_nonb = sorted(nonbcell_vec.keys())
    nonb_y_lat = np.array([nonbcell_vec[k][TEST_IDX].sum() for k in keys_nonb])
    nonb_ld = np.log(np.array([ncount.get(k, 0) for k in keys_nonb]) + 1)

    # Empty droplets: pure ambient by definition, not under test, and present
    # in every droplet run -- including sorted or pure-cell-line samples with
    # no non-B cells at all. They are the null that lets an obligate-positive
    # line be called without asking it to define its own expectation.
    keys_empty = sorted(empty_vec.keys())
    empty_y_lat = np.array([empty_vec[k][TEST_IDX].sum() for k in keys_empty])
    empty_ld = np.log(np.array([ncount.get(k, 0) for k in keys_empty]) + 1)
    # The denominator: empties carrying no molecule, at y = 0.
    _zero_d = np.array([d for v in empty_zero_depth.values() for d in v],
                       dtype=float)
    if _zero_d.size:
        empty_y_lat = np.concatenate([empty_y_lat, np.zeros(_zero_d.size)])
        empty_ld = np.concatenate([empty_ld, np.log(_zero_d + 1)])

    global_glm_lat, glm_lat_source, glm_lat_n = fit_ambient_glm(
        nonb_y_lat, nonb_ld, all_y_lat, all_ld,
        y_empty=empty_y_lat, ld_empty=empty_ld,
        observed_test=all_y_lat)
    print(f"  Global latency GLM: a={global_glm_lat[0]:.4f}, b={global_glm_lat[1]:.4f} "
          f"(fit on {glm_lat_n:,} {glm_lat_source})")
    if glm_lat_source != 'non_b_cells':
        print(f"    NOTE: fewer than {MIN_NONB_FOR_GLM} non-B cells available.")
        if glm_lat_source == 'empty_droplets':
            print(f"      Ambient null fit on {glm_lat_n:,} EMPTY DROPLETS -- pure "
                  f"ambient, not under test. Weaker than non-B cells only because "
                  f"empties sit at lower host depth, so the fit extrapolates up.")
        else:
            print(f"      WARNING: ambient null is a q={GLM_TRIM_QUANTILE} trimmed fit "
                  f"on the cells UNDER TEST, which is biased towards under-calling. "
                  f"No non-B cells and no empty droplets were available.")

    # Stage 2 GLM: fit on cells with obs_latency <= 1 (exclude likely infected)
    mask_null = all_y_lat <= 1
    if mask_null.sum() > 100:
        global_glm_all = fit_poisson_glm(all_y_all[mask_null], all_ld[mask_null])
    else:
        global_glm_all = fit_poisson_glm(all_y_all, all_ld)
    print(f"  Global all-gene GLM: a={global_glm_all[0]:.4f}, b={global_glm_all[1]:.4f} "
          f"(fit on {mask_null.sum():,} cells with lat<=1)")

    glm_lat_source_by_sample = {}
    for s in ALL_SAMPLES:
        nk = [k for k in keys_all if k[0] == s]
        if len(nk) < MIN_CELLS_GLM:
            sample_glm_lat[s] = global_glm_lat
            sample_glm_all[s] = global_glm_all
            glm_lat_source_by_sample[s] = 'global'
            continue
        d = np.array([ncount.get(k, 0) for k in nk])
        y_lat = np.array([bcell_vec[k][TEST_IDX].sum() for k in nk])
        y_all = np.array([bcell_vec[k].sum() for k in nk])
        ld = np.log(d + 1)

        s_nonb = [k for k in keys_nonb if k[0] == s]
        if len(s_nonb) >= MIN_NONB_FOR_GLM:
            s_nb_y = np.array([nonbcell_vec[k][TEST_IDX].sum() for k in s_nonb])
            s_nb_ld = np.log(np.array([ncount.get(k, 0) for k in s_nonb]) + 1)
        else:
            s_nb_y, s_nb_ld = None, None

        # This sample's OWN empties. Ambient is per-run -- a different sample's
        # soup is a different soup -- so the per-sample null must not borrow.
        s_empty = [k for k in keys_empty if k[0] == s]
        s_zero_d = np.array(empty_zero_depth.get(s, ()), dtype=float)
        if len(s_empty) + s_zero_d.size >= MIN_EMPTY_FOR_GLM:
            s_e_y = np.array([empty_vec[k][TEST_IDX].sum() for k in s_empty])
            s_e_ld = np.log(np.array([ncount.get(k, 0) for k in s_empty]) + 1)
            if s_zero_d.size:
                s_e_y = np.concatenate([s_e_y, np.zeros(s_zero_d.size)])
                s_e_ld = np.concatenate([s_e_ld, np.log(s_zero_d + 1)])
        else:
            s_e_y, s_e_ld = None, None

        sample_glm_lat[s], _src, _n = fit_ambient_glm(
            s_nb_y, s_nb_ld, y_lat, ld,
            y_empty=s_e_y, ld_empty=s_e_ld, observed_test=y_lat)
        glm_lat_source_by_sample[s] = _src

        s_null = y_lat <= 1
        if s_null.sum() > 50:
            sample_glm_all[s] = fit_poisson_glm(y_all[s_null], ld[s_null])
        else:
            sample_glm_all[s] = global_glm_all

    # Overdispersion (Stage 1 / T3)
    print(f"\n  Overdispersion estimation (T3):")
    sample_phi_lat = {}
    keys_nonzero_lat = [k for k in keys_all if bcell_vec[k][TEST_IDX].sum() >= MIN_LATENCY_UMI]

    # Also include cells with splice evidence but below MIN_LATENCY_UMI (sf12 bypass)
    if HAS_SPLICE_PERGENE:
        _existing = set(keys_nonzero_lat)
        for k in keys_all:
            if k in _existing:
                continue
            if splice_total.get(k, 0) > 0 and bcell_vec[k][TEST_IDX].sum() > 0:
                keys_nonzero_lat.append(k)
        keys_nonzero_lat = sorted(set(keys_nonzero_lat))

    print(f"  T3 candidates: {len(keys_nonzero_lat):,}")

    # --- DEFECT C3: estimate phi from the data, over the full range of true
    # negatives. See the NB1 DISPERSION note in the statistical core for what
    # this replaces and why the old numbers ran backwards.
    def _nonb_arrays(keys, coef):
        """(y, mu) for a set of non-B cells under the ambient GLM `coef`.

        The FULL range of y -- no selection on the response. Selecting the
        cells whose y equals a constant is exactly the defect being replaced.
        """
        if not keys:
            return np.array([]), np.array([])
        y = np.array([nonbcell_vec[k][TEST_IDX].sum() for k in keys], dtype=float)
        a, b = coef
        mu = np.array([np.exp(a + b * np.log(ncount.get(k, 0) + 1)) for k in keys],
                      dtype=float)
        return y, mu

    if keys_nonb:
        pooled_disp = estimate_dispersion(*_nonb_arrays(keys_nonb, global_glm_lat),
                                          source='non_b_cells')
    else:
        # No negatives at all (sorted-B-cell cohort). Same honest fallback the
        # ambient GLM takes: a trimmed fit on the cells under test, which biases
        # phi UP (residual positives look like dispersion) and therefore towards
        # under-calling. Recorded as such.
        a_g, b_g = global_glm_lat
        trim = np.percentile(all_y_lat, GLM_TRIM_QUANTILE * 100) if len(all_y_lat) else 0
        m = all_y_lat <= trim
        pooled_disp = estimate_dispersion(
            all_y_lat[m], np.exp(a_g + b_g * all_ld[m]), source='b_cells_trimmed')

    sample_disp = {}
    for s in ALL_SAMPLES:
        s_nonb = [k for k in keys_nonb if k[0] == s]
        s_est = (estimate_dispersion(
                     *_nonb_arrays(s_nonb, sample_glm_lat.get(s, global_glm_lat)),
                     source='non_b_cells')
                 if s_nonb else None)
        sample_disp[s] = resolve_sample_dispersion(s_est, pooled_disp)
        sample_phi_lat[s] = sample_disp[s].phi

    global_phi_lat = pooled_disp.phi if pooled_disp.ok else MIN_PHI
    dispersion_source = pooled_disp.source

    print(f"  Cohort phi (latency): {global_phi_lat:.2f} "
          f"[{pooled_disp.method} on {pooled_disp.n_cells:,} {pooled_disp.source}, "
          f"{pooled_disp.expected_total:.0f} expected ambient UMIs]")
    if pooled_disp.clipped:
        print(f"    NOTE: raw estimate {pooled_disp.raw_phi:.2f} clipped to "
              f"MAX_PHI={MAX_PHI}")
    if not pooled_disp.ok:
        print(f"    WARNING: too little information to estimate overdispersion "
              f"({pooled_disp.n_cells:,} negatives, "
              f"{pooled_disp.expected_total:.1f} expected ambient UMIs; need "
              f"{MIN_NONB_FOR_DISPERSION} and {MIN_EXPECTED_FOR_DISPERSION}). "
              f"Falling back to Poisson (phi = 1). The T3 null is then an "
              f"ASSUMPTION, not a measurement, and is anti-conservative if the "
              f"ambient is in fact overdispersed. Recorded in summary.json as "
              f"dispersion_source = 'insufficient_data'.")
    _fellback = sorted(s for s, e in sample_disp.items() if e.source != 'non_b_cells')
    if _fellback:
        print(f"    {len(_fellback)} sample(s) used the cohort estimate or the "
              f"Poisson fallback: {', '.join(_fellback[:8])}"
              f"{' ...' if len(_fellback) > 8 else ''}")


    # ============================================================================
    # STEP 4: SPLICE TIERS (T1/T2)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 4: Splice tiers {elapsed()}")
    print("=" * 80)

    tier1_calls = set()
    tier2_calls = set()
    direct_splice_calls = set()
    splice_info = {}

    if HAS_SPLICE_SCANNER:
        # STATISTICAL DECISION: Per-sample ambient splice fraction
        # Rationale: Samples vary wildly in ambient EBV load (e.g. one sample has massive
        # lytic reactivation flooding empties with spliced reads, while most others
        # are near-zero). A global pool dilutes high-ambient samples (too permissive)
        # and inflates low-ambient baselines (too conservative). Per-sample fractions
        # match the per-sample GLM logic used for UMI counts.
        # Alternatives: global pooled fraction (v9.0, biased by sample composition).
        amb_splice_frac_by_sample = {}
        for samp in ALL_SAMPLES:
            samp_empty_ebv = 0
            samp_empty_can = 0
            for k, v in empty_vec.items():
                if k[0] != samp:
                    continue
                samp_empty_ebv += int(v.sum())
                ck = key_to_splice_cellkey(k)
                if ck in splice_scanner_data:
                    samp_empty_can += splice_scanner_data[ck]['canonical']
            # Laplace smoothing (uniform Beta(1,1) prior) prevents degenerate zero
            # ambient fractions in clean samples, which would otherwise let any splice-
            # containing cell auto-pass the Poisson test.
            amb_splice_frac_by_sample[samp] = (samp_empty_can + 1) / (samp_empty_ebv + 1)
        # Also keep global as fallback for samples with 0 empties
        global_empty_ebv = sum(int(v.sum()) for v in empty_vec.values())
        global_empty_can = sum(splice_scanner_data.get(key_to_splice_cellkey(k), {}).get('canonical', 0)
                              for k in empty_vec)
        amb_splice_frac_global = (global_empty_can + 1) / (global_empty_ebv + 1)

        for samp in ALL_SAMPLES:
            frac = amb_splice_frac_by_sample[samp]
            print(f"  Ambient splice fraction [{samp}]: {frac:.6f}")
        print(f"  Ambient splice fraction [global]: {amb_splice_frac_global:.6f}")

        # STATISTICAL DECISION: Stratified BH FDR on splice Poisson p-values.
        # Rationale: MAPQ255 cells (uniquely mapping canonical splice reads) have
        # a much higher prior probability of being true positives than non-MAPQ255
        # cells. Pooling them into one BH correction dilutes the discovery rate
        # for MAPQ255 cells while being too permissive for non-MAPQ255 cells.
        # Stratified FDR (separate BH on each group) is standard practice when
        # the groups have different null/alternative mixing proportions.
        # References: Storey 2003 (stratified FDR), Efron 2008 (empirical Bayes).
        #
        # UMI gate: splice calls also require EBV UMI > 0 at the adaptive
        # threshold. This prevents calling barcodes that only show splice reads
        # at permissive alignment (t=0.1 scanner) but have zero signal at the
        # calibrated stringency.

        # Pass 1: Poisson p-values for ALL cells with canonical splice
        splice_pval_keys = []
        splice_pval_vals = []
        splice_pval_data = {}
        splice_pval_mapq = []  # whether each cell has MAPQ255

        for key in keys_all:
            ck = key_to_splice_cellkey(key)
            if ck not in splice_scanner_data:
                continue
            sd = splice_scanner_data[ck]
            if sd["canonical"] < 1:
                continue
            samp = key[0]
            amb_splice_frac = amb_splice_frac_by_sample.get(samp, amb_splice_frac_global)
            obs_ebv = max(float(bcell_vec[key].sum()), sd["total_ebv_reads"])
            exp_spliced = obs_ebv * amb_splice_frac
            if exp_spliced > 0:
                sp_pval = float(sp_stats.poisson.sf(sd["canonical"] - 1, exp_spliced))
            else:
                sp_pval = 0.0

            splice_pval_keys.append(key)
            splice_pval_vals.append(sp_pval)
            splice_pval_data[key] = (sd, sp_pval)
            splice_pval_mapq.append(sd["mapq255_canonical"] >= 1)

        pval_arr = np.array(splice_pval_vals) if splice_pval_vals else np.array([])
        mapq_arr = np.array(splice_pval_mapq) if splice_pval_mapq else np.array([], dtype=bool)

        # Pass 2: Stratified BH FDR -- separate correction for MAPQ255 vs non-MAPQ255
        splice_fdrs = np.ones(len(pval_arr))
        if len(pval_arr) > 0:
            idx_mapq = np.where(mapq_arr)[0]
            if len(idx_mapq) > 0:
                splice_fdrs[idx_mapq] = bh_fdr(pval_arr[idx_mapq])
            idx_nomapq = np.where(~mapq_arr)[0]
            if len(idx_nomapq) > 0:
                splice_fdrs[idx_nomapq] = bh_fdr(pval_arr[idx_nomapq])

        # UMI gate: cell must have EBV UMI > 0 at the selected alignment threshold
        n_tested = len(splice_pval_keys)
        n_mapq_tested = int(mapq_arr.sum()) if len(mapq_arr) > 0 else 0
        n_nomapq_tested = n_tested - n_mapq_tested
        n_t1, n_t2, n_umi_gated = 0, 0, 0
        direct_splice_calls = set()

        for i, key in enumerate(splice_pval_keys):
            sd, sp_pval = splice_pval_data[key]
            above = splice_fdrs[i] < SPLICE_PVAL_CUTOFF
            has_mapq = mapq_arr[i]

            # UMI gate: require EBV signal at selected threshold
            has_umi = float(bcell_vec[key].sum()) > 0
            if above and not has_umi:
                n_umi_gated += 1
                above = False

            if above:
                # T1: latency-diagnostic junction (donor-anchored classification)
                # replaces MAPQ255 requirement - biologically motivated, handles
                # W repeat multi-mapping which always has MAPQ=0
                jl = sd.get('junction_latency', {})
                n_lat_junc = jl.get('n_latency_junctions', 0) if isinstance(jl, dict) else 0
                if n_lat_junc >= 1 or has_mapq:
                    tier1_calls.add(key)
                    direct_splice_calls.add(key)
                    n_t1 += 1
                tier2_calls.add(key)
                n_t2 += 1

            splice_info[key] = {
                "canonical_spliced": sd["canonical"],
                "mapq255_canonical": sd["mapq255_canonical"],
                "has_repro_junction": sd["has_repro_junction"],
                "splice_genes": sd["genes"],
                "splice_pval": splice_fdrs[i],
                "above_ambient": above,
                "junction_latency": sd.get("junction_latency", {}),
                # Both carried for the splice-certain read gate, which needs
                # the support of the ONE junction it would promote on.
                "junction_coords": sd.get("junction_coords", ""),
                "junction_read_counts": sd.get("junction_read_counts", ""),
            }

        print(f"  Poisson-tested: {n_tested:,} (MAPQ255: {n_mapq_tested:,}, other: {n_nomapq_tested:,})")
        print(f"  Stratified BH FDR < {SPLICE_PVAL_CUTOFF}:")
        print(f"    MAPQ255 stratum: {n_t1:,} pass")
        print(f"    Non-MAPQ255 stratum: {n_t2 - n_t1:,} pass")
        print(f"  UMI-gated (no EBV at selected threshold): {n_umi_gated:,}")
        print(f"  T1 (MAPQ255 + FDR + UMI): {len(tier1_calls):,}")
        print(f"  T2 (any canonical + FDR + UMI): {len(tier2_calls):,}")

    elif HAS_SPLICE_PERGENE:
        # Fallback: use per-gene splice with ambient comparison
        # Statistical decision: per-sample ambient splice fraction (see scanner path).
        print("  No splice scanner; using per-gene splice for T2-equivalent")

        # Per-sample ambient splice fraction from empty droplets
        amb_splice_frac_pg_by_sample = {}
        for samp in ALL_SAMPLES:
            samp_empty_ebv = sum(int(v.sum()) for k, v in empty_vec.items() if k[0] == samp)
            samp_empty_spl = sum(splice_test_total.get(k, 0) for k in empty_vec if k[0] == samp)
            # Laplace smoothing, same rationale as scanner path
            amb_splice_frac_pg_by_sample[samp] = (samp_empty_spl + 1) / (samp_empty_ebv + 1)
        global_empty_ebv_pg = sum(int(v.sum()) for v in empty_vec.values())
        global_empty_spl_pg = sum(splice_test_total.get(k, 0) for k in empty_vec)
        amb_splice_frac_pg_global = (global_empty_spl_pg + 1) / (global_empty_ebv_pg + 1)

        for samp in ALL_SAMPLES:
            frac = amb_splice_frac_pg_by_sample[samp]
            print(f"  Ambient splice fraction (pergene) [{samp}]: {frac:.6f}")
        print(f"  Ambient splice fraction (pergene) [global]: {amb_splice_frac_pg_global:.6f}")

        # Pass 1: compute Poisson p-values
        pg_pval_keys = []
        pg_pval_vals = []
        pg_pval_data = {}

        for key in keys_all:
            st = splice_test_total.get(key, 0)
            if st < 1:
                continue
            samp = key[0]
            amb_splice_frac_pg = amb_splice_frac_pg_by_sample.get(samp, amb_splice_frac_pg_global)
            obs_ebv = float(bcell_vec[key].sum())
            exp_spliced = obs_ebv * amb_splice_frac_pg
            if exp_spliced > 0:
                sp_pval = float(sp_stats.poisson.sf(st - 1, exp_spliced))
            else:
                sp_pval = 0.0

            pg_pval_keys.append(key)
            pg_pval_vals.append(sp_pval)
            pg_pval_data[key] = (st, sp_pval)

        # Pass 2: BH FDR correction
        pg_fdrs = bh_fdr(np.array(pg_pval_vals)) if pg_pval_vals else np.array([])

        n_tested_pg = len(pg_pval_keys)
        n_above_pg = 0
        for i, key in enumerate(pg_pval_keys):
            st, sp_pval = pg_pval_data[key]
            above = pg_fdrs[i] < SPLICE_PVAL_CUTOFF
            if above:
                n_above_pg += 1
                tier2_calls.add(key)

            splice_info[key] = {
                'canonical_spliced': st,
                'mapq255_canonical': 0,
                'has_repro_junction': False,
                'splice_genes': '|'.join(f"{g}:{c}" for g, c in splice_pergene.get(key, {}).items()
                                         if g in _test_set),
                'splice_pval': pg_fdrs[i],
                'above_ambient': above,
            }

        print(f"  B cells with pergene splice: {n_tested_pg:,}")
        print(f"  Above ambient (FDR < {SPLICE_PVAL_CUTOFF}): {n_above_pg:,}")
        print(f"  T2 (per-gene splice): {len(tier2_calls):,}")
    else:
        print("  No splice data available")

    splice_called = tier1_calls | tier2_calls


    # ============================================================================
    # STEP 4b: BCR RESCUE -- empty-but-BCR+ barcodes with splice evidence
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 4b: BCR rescue {elapsed()}")
    print("=" * 80)

    # For cohorts with VDJ-B data, find barcodes that:
    # 1. Have canonical splice evidence in the scanner
    # 2. Are NOT in the GEX cell matrix (CellRanger dropped them)
    # 3. Have productive BCR contigs in all_contig_annotations.csv
    # These are confirmed EBV+ B cells that were lost due to GEX filtering.
    vdj_csv = CFG.get('vdj_csv', '')
    rescued_cells = set()
    rescued_info = {}

    if vdj_csv and os.path.exists(vdj_csv) and HAS_SPLICE_SCANNER:
        print(f"  VDJ annotations: {vdj_csv}")

        # Load productive BCR barcodes
        bcr_barcodes = set()  # (sample, barcode_clean)
        with open(vdj_csv) as f:
            reader = csv.DictReader(f)
            for row in reader:
                if row.get('productive', '').lower() != 'true':
                    continue
                if row.get('chain', '') not in ('IGH', 'IGK', 'IGL'):
                    continue
                bc_raw = row.get('barcode', '')
                key = parse_cell(bc_raw, ALL_SAMPLES)
                bcr_barcodes.add(key)

        print(f"  Productive BCR barcodes: {len(bcr_barcodes):,}")

        # Find scanner barcodes NOT in GEX matrix but WITH productive BCR
        n_scanner_not_gex = 0
        n_rescued = 0
        for cell_key_str, sd in splice_scanner_data.items():
            if sd['canonical'] < 1 or sd['mapq255_canonical'] < 1:
                continue
            # Parse scanner cell_key back to internal key
            key = parse_cell(cell_key_str, ALL_SAMPLES)
            if key in cell_set:
                continue  # already in GEX matrix
            n_scanner_not_gex += 1
            if key in bcr_barcodes:
                rescued_cells.add(key)
                n_rescued += 1
                # Create minimal cell data for rescued barcode
                rescued_info[key] = {
                    'source': 'bcr_rescue',
                    'canonical_spliced': sd['canonical'],
                    'mapq255_canonical': sd['mapq255_canonical'],
                    'total_ebv_reads': sd['total_ebv_reads'],
                    'junction_latency': sd.get('junction_latency', {}),
                    'splice_genes': sd.get('genes', ''),
                }

        print(f"  Scanner barcodes NOT in GEX: {n_scanner_not_gex:,}")
        print(f"  Rescued (BCR+ with splice evidence): {n_rescued:,}")

        # Add rescued cells to bcell_vec with zero gene vector
        # (they have no GEX counts, but have splice + BCR evidence)
        for key in rescued_cells:
            if key not in bcell_vec:
                bcell_vec[key] = np.zeros(N_ALL_GENES)
                ncount[key] = 0  # no GEX library size
            # Add to splice tracking
            tier1_calls.add(key)
            tier2_calls.add(key)
            direct_splice_calls.add(key)
            ri = rescued_info[key]
            splice_info[key] = {
                'canonical_spliced': ri['canonical_spliced'],
                'mapq255_canonical': ri['mapq255_canonical'],
                'has_repro_junction': False,
                'splice_genes': ri['splice_genes'],
                'splice_pval': 0.0,
                'above_ambient': True,
                'junction_latency': ri['junction_latency'],
                'junction_coords': ri.get('junction_coords', ''),
                'junction_read_counts': ri.get('junction_read_counts', ''),
            }

        splice_called = tier1_calls | tier2_calls
    else:
        if vdj_csv:
            print(f"  VDJ CSV not found: {vdj_csv}")
        else:
            print("  No VDJ data configured (vdj_csv not set)")


    # ============================================================================
    # STEP 5: TIER 3 -- DEVIANCE DECOMPOSITION (v8 approach)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 5: T3 deviance decomposition {elapsed()}")
    print("=" * 80)

    np.random.seed(SEED)

    # Compute predictions and observed deviance for all candidates.
    #
    # The bin key now carries the CONDITIONING LEVEL as well as the sample and
    # the predicted rate, because the null has to be conditioned on the same
    # event that selected the cell (defect C2). Almost every cell is selected at
    # obs_lat >= MIN_LATENCY_UMI; the splice bypass in STEP 3 admits a handful
    # at obs_lat == 1, and those get their own null rather than being tested
    # against one they were never drawn from.
    #
    # Binning is geometric now (see PRED_BIN_RATIO): the observed deviance is
    # computed at the cell's raw lambda but the null is simulated per bin, so
    # a linear 0.25-wide bin was testing a cell with pred = 0.01 against a null
    # simulated at 0.25 -- 25x too generous, and the C1 fix makes small
    # predictions much more common.
    cell_pred_lat = {}
    cell_bin_lat = {}
    cell_cond_lat = {}

    for key in keys_nonzero_lat:
        s = key[0]
        nc = ncount.get(key, 0)
        a, b = sample_glm_lat.get(s, global_glm_lat)
        pred = max(float(np.exp(a + b * np.log(nc + 1))), PRED_LAT_FLOOR)
        cell_pred_lat[key] = pred
        obs_lat_here = float(bcell_vec[key][TEST_IDX].sum())
        cond = int(min(MIN_LATENCY_UMI, max(obs_lat_here, 1)))
        cell_cond_lat[key] = cond
        cell_bin_lat[key] = (s, pred_to_bin(pred), cond)

    unique_bins_lat = sorted(set(cell_bin_lat.values()))
    print(f"  Unique (sample, pred_bin, cond) groups: {len(unique_bins_lat)}")

    # Compute observed deviance + decomposition
    stage1_results = {}
    for key in keys_nonzero_lat:
        y_full = bcell_vec[key]
        y_lat = y_full[TEST_IDX]
        s = key[0]
        pred_lat = cell_pred_lat[key]
        lam_lat = pred_lat * sample_lat_p.get(s, pooled_lat_p)
        total_dev, deltas_lat = compute_deviance_vec(y_lat, lam_lat, N_LAT_GENES)

        a_t, b_t = sample_glm_all.get(s, global_glm_all)
        nc = ncount.get(key, 0)
        pred_total = np.exp(a_t + b_t * np.log(nc + 1))

        obs_lat_val = float(y_lat.sum())
        d_enrich = compute_enrichment_deviance(obs_lat_val, pred_lat)
        d_comp = compute_composition_deviance(
            y_lat, obs_lat_val, sample_lat_p.get(s, pooled_lat_p), N_LAT_GENES)

        stage1_results[key] = {
            'deviance': total_dev, 'd_enrich': d_enrich, 'd_comp': d_comp,
            'pred_lat': pred_lat, 'pred_total': pred_total,
            'obs_total': y_full.sum(), 'obs_latency': obs_lat_val,
            'y': y_full,
        }

    # --- Empirical null calibration ---
    print(f"\n  Empirical null calibration...")
    confident_null_keys = [k for k in keys_nonzero_lat
                           if stage1_results[k]['obs_latency']
                           < CALIB_FOLD_MAX * stage1_results[k]['pred_lat']]
    print(f"  Confident nulls (fold < {CALIB_FOLD_MAX}x): {len(confident_null_keys):,}")

    CAN_CALIBRATE = len(confident_null_keys) >= 50
    if CAN_CALIBRATE:
        if len(confident_null_keys) > CALIB_SUBSAMPLE:
            np.random.shuffle(confident_null_keys)
            calib_keys = confident_null_keys[:CALIB_SUBSAMPLE]
        else:
            calib_keys = confident_null_keys
        calib_bins = sorted(set(cell_bin_lat[k] for k in calib_keys))
    else:
        calib_keys = []
        calib_bins = []
        print("  Too few confident nulls for calibration, using phi_mult=1.0")

    def _calibrate_test(phi_mult, test_type='combined'):
        """Inflation ratio P(p < CALIB_TARGET_Q) / CALIB_TARGET_Q on confident nulls.

        The enrichment arm is analytic now (defect C5), so it needs no
        simulation at all; the combined arm still simulates, and its null is
        conditioned at the same level as the cell (defect C2).
        """
        if test_type != 'combined':
            pv = np.array([
                nb_conditional_sf(stage1_results[k]['obs_latency'],
                                  stage1_results[k]['pred_lat'],
                                  np.clip(sample_phi_lat.get(k[0], global_phi_lat) * phi_mult,
                                          MIN_PHI, MAX_PHI * 5),
                                  cell_cond_lat[k])
                for k in calib_keys])
            return float(np.mean(pv < CALIB_TARGET_Q)) / CALIB_TARGET_Q if CALIB_TARGET_Q > 0 else 0

        null_dists = {}
        for bin_key in calib_bins:
            s_bin, pb, cond = bin_key
            base_phi = sample_phi_lat.get(s_bin, global_phi_lat)
            phi_cal = np.clip(base_phi * phi_mult, MIN_PHI, MAX_PHI * 5)
            p_lat = sample_lat_p.get(s_bin, pooled_lat_p)
            null_dists[bin_key] = simulate_null_batch(
                pb * p_lat, CALIB_N_SIM, N_LAT_GENES, phi=phi_cal, min_total=cond)
        pvals = {}
        for key in calib_keys:
            null = null_dists[cell_bin_lat[key]]
            rank = np.searchsorted(null, stage1_results[key]['deviance'], side='left')
            pvals[key] = max(1.0 - rank / len(null), 0.5 / CALIB_N_SIM)
        pv = np.array(list(pvals.values()))
        obs_frac = np.mean(pv < CALIB_TARGET_Q)
        ratio = obs_frac / CALIB_TARGET_Q if CALIB_TARGET_Q > 0 else 0
        return ratio

    if CAN_CALIBRATE:
        # Calibrate combined D_total
        print(f"  Calibrating combined D_total...")
        ratio_1x = _calibrate_test(1.0, 'combined')
        print(f"    phi_mult=1.0: inflation={ratio_1x:.2f}x")

        if np.isnan(ratio_1x) or ratio_1x <= 1.0 + CALIB_TOLERANCE:
            phi_mult_combined = 1.0
        else:
            lo, hi = 1.0, max(ratio_1x * 3, 20.0)
            for it in range(CALIB_MAX_ITER):
                mid = (lo + hi) / 2
                r_mid = _calibrate_test(mid, 'combined')
                if np.isnan(r_mid) or abs(r_mid - 1.0) < CALIB_TOLERANCE:
                    break
                if r_mid > 1.0:
                    lo = mid
                else:
                    hi = mid
            phi_mult_combined = (lo + hi) / 2
        print(f"    Final phi_mult (combined): {phi_mult_combined:.2f}")

        # Calibrate enrichment
        print(f"  Calibrating enrichment...")
        ratio_1x_e = _calibrate_test(1.0, 'enrichment')
        if np.isnan(ratio_1x_e) or ratio_1x_e <= 1.0 + CALIB_TOLERANCE:
            phi_mult_enrich = 1.0
        else:
            lo, hi = 1.0, max(ratio_1x_e * 3, 20.0)
            for it in range(CALIB_MAX_ITER):
                mid = (lo + hi) / 2
                r_mid = _calibrate_test(mid, 'enrichment')
                if np.isnan(r_mid) or abs(r_mid - 1.0) < CALIB_TOLERANCE:
                    break
                if r_mid > 1.0:
                    lo = mid
                else:
                    hi = mid
            phi_mult_enrich = (lo + hi) / 2
        print(f"    Final phi_mult (enrichment): {phi_mult_enrich:.2f}")
    else:
        phi_mult_combined = 1.0
        phi_mult_enrich = 1.0
        print(f"  Skipping calibration (too few confident nulls)")
        print(f"    phi_mult_combined = 1.0, phi_mult_enrich = 1.0")

    # --- Final null simulation ---
    print(f"\n  Final null simulations... {elapsed()}")

    # Combined D_total nulls, conditioned at each cell's own selection level.
    null_dists_lat = {}
    for i, bin_key in enumerate(unique_bins_lat):
        s, pb, cond = bin_key
        lam = pb * sample_lat_p.get(s, pooled_lat_p)
        raw_phi = sample_phi_lat.get(s, global_phi_lat) * phi_mult_combined
        phi = np.clip(raw_phi if np.isfinite(raw_phi) else 1.0, MIN_PHI, MAX_PHI * 5)
        null_dists_lat[bin_key] = simulate_null_batch(
            lam, N_SIM, N_LAT_GENES, phi=phi, min_total=cond)
        if (i + 1) % 50 == 0:
            print(f"    Combined: {i+1}/{len(unique_bins_lat)}...")

    # Combined p-values. `mc_pvalue` extrapolates past the 0.5/N_SIM grid with
    # a GPD tail fit (defect C5) instead of flooring at 5e-6.
    for key in keys_nonzero_lat:
        null = null_dists_lat[cell_bin_lat[key]]
        stage1_results[key]['pval_combined'] = mc_pvalue(
            null, stage1_results[key]['deviance'])

    # Enrichment p-values: ANALYTIC (defect C5).
    # The enrichment statistic is a function of the total alone, and the total
    # is NB1(pred_lat, phi) under the null, so its exact one-sided upper-tail
    # probability is a survival function -- there is nothing to simulate, no
    # Monte-Carlo floor, and no grid to fall off. `nb_sf` had been sitting in
    # this file uncalled since it was written. Conditioning on the selection
    # event (defect C2) is the ratio of two survival functions; note the
    # consequence that a cell sitting exactly at MIN_LATENCY_UMI gets p = 1
    # from this test, which is correct -- all it has demonstrated is that it
    # was selected. Such cells are called, if at all, through the combined
    # D_total path, which retains the composition information.
    for key in keys_nonzero_lat:
        s = key[0]
        phi = float(np.clip(sample_phi_lat.get(s, global_phi_lat) * phi_mult_enrich,
                            MIN_PHI, MAX_PHI * 5))
        stage1_results[key]['pval_enrich'] = nb_conditional_sf(
            stage1_results[key]['obs_latency'], stage1_results[key]['pred_lat'],
            phi, cell_cond_lat[key])

    # Composition nulls (multinomial, no phi). Already conditional on the
    # observed total by construction, so C2 does not apply here; C5 does.
    cell_bin_comp = {}
    for key in keys_nonzero_lat:
        cell_bin_comp[key] = (key[0], obs_lat_to_bin(stage1_results[key]['obs_latency']))

    unique_bins_comp = sorted(set(cell_bin_comp.values()))
    null_dists_comp = {}
    for i, (s, ob) in enumerate(unique_bins_comp):
        null_dists_comp[(s, ob)] = simulate_composition_null(ob, N_SIM, sample_lat_p.get(s, pooled_lat_p))
        if (i + 1) % 100 == 0:
            print(f"    Composition: {i+1}/{len(unique_bins_comp)}...")

    for key in keys_nonzero_lat:
        null = null_dists_comp[cell_bin_comp[key]]
        stage1_results[key]['pval_comp'] = mc_pvalue(
            null, stage1_results[key]['d_comp'])

    # STATISTICAL DECISION: Per-sample BH FDR correction
    # Rationale: Each sample has its own GLM, phi, and ambient profile. Pooling
    # p-values across samples with different null regimes (e.g. near-zero TWIST
    # vs high-ambient 10x) violates the BH assumption that tests share a common
    # null. A noisy sample contributes thousands of small p-values that shift the
    # BH step function, inflating calls in quieter samples.
    # Alternatives: global BH (v9.0, biased by sample composition).
    for samp in ALL_SAMPLES:
        samp_keys = [k for k in keys_nonzero_lat if k[0] == samp]
        if not samp_keys:
            continue
        s1_pvals = np.array([stage1_results[k]['pval_combined'] for k in samp_keys])
        s1_fdrs = bh_fdr(s1_pvals)
        enrich_pvals = np.array([stage1_results[k]['pval_enrich'] for k in samp_keys])
        enrich_fdrs = bh_fdr(enrich_pvals)
        comp_pvals = np.array([stage1_results[k]['pval_comp'] for k in samp_keys])
        comp_fdrs = bh_fdr(comp_pvals)
        for i, k in enumerate(samp_keys):
            stage1_results[k]['fdr_combined'] = s1_fdrs[i]
            stage1_results[k]['fdr_enrich'] = enrich_fdrs[i]
            stage1_results[k]['fdr_comp'] = comp_fdrs[i]

    # T3 calls: decomposed test
    COMP_MIN_COUNT = 2 * N_LAT_GENES
    t3_called = set()
    n_decomposed, n_combined = 0, 0

    # 1.16.0: decide every cell on combined deviance.
    #
    # WAS: cells with obs_latency >= COMP_MIN_COUNT (= 2 * N_LAT_GENES) also had
    # to clear fdr_comp. N_LAT_GENES counts latency genes OBSERVED in the library,
    # not the configured panel, so the cutoff is library-dependent (1 observed
    # gene -> cutoff 2; 4 -> cutoff 8). The composition test asks whether a cell's
    # EBV gene mix differs from the AMBIENT EBV gene mix -- but in an
    # EBER-dominated library the ambient IS EBER, so fdr_comp == 1.000 by
    # construction. With ONE observed latency gene the multinomial is degenerate
    # and pval_comp is identically 1.0, making such libraries uncallable at ANY
    # FDR. Measured on the 20260829 EBER cohort: the decomposed branch called
    # 0/19 candidates, the combined branch 10/17. A cell with fdr_enrich=3.9e-118
    # was rejected on fdr_comp alone.
    #
    # The decomposed statistics are still computed and written to
    # positive_cells.csv; they are diagnostics, not a gate.
    for k in keys_nonzero_lat:
        r = stage1_results[k]
        if t3_decision(r, FDR_CUTOFF_T3, MIN_FOLD_ENRICHMENT):
            t3_called.add(k)
            # Counters only: which branch this cell WOULD have taken before
            # 1.16.0. They no longer influence the call.
            if r['obs_latency'] >= COMP_MIN_COUNT:
                n_decomposed += 1
            else:
                n_combined += 1

    print(f"\n  T3 calls: {len(t3_called):,}")
    print(f"    Decomposed (obs >= {COMP_MIN_COUNT}): {n_decomposed:,}")
    print(f"    Combined (obs < {COMP_MIN_COUNT}): {n_combined:,}")


    # ============================================================================
    # STEP 5b: LONE-EBNA2 GUARD (Task 3.1)
    # ============================================================================
    # STATISTICAL DECISION: BYRF1_EBNA2 (EBNA2) is this caller's one
    # CHIMERA_PRONE latency gene (rebveal._latency_composition.
    # CHIMERA_PRONE_LATENCY). Its polyproline transactivation-domain tract is
    # encoded as a polyC low-complexity DNA island (NC_007605 36401-36522;
    # V01555.2 48689-48810, see _lowcomplexity_mask.py) with no competing EBV
    # locus to out-compete it, so low-complexity host reads (polyA/polyC/GGC)
    # pile up there as a sequence-composition artifact rather than real EBV
    # signal. Biologically, EBNA2 is the Cp/Wp-driven master transactivator
    # of Latency II/III (Kempkes & Ling 2015, PMID 26428371): a genuinely
    # EBNA2+ cell transcribes it as part of the EBNA polycistron alongside
    # other latency genes, or -- in a newly infected cell still in the
    # transient prelatent phase -- alongside the promiscuous burst of
    # lytic-cycle mRNAs, concomitant with Wp-driven transcription of the
    # first latency proteins, that precedes stable latency establishment
    # (Price & Luftig 2015, PMID 25790223). A T3-called cell whose ONLY
    # latency evidence is a raw BYRF1_EBNA2 UMI hit -- no other clean
    # latency/lytic gene, no canonical EBNA2 splice junction -- is therefore
    # more consistent with a chimeric artifact than a real infection and
    # must not reach positive_cells.csv.
    # Corroboration is either of:
    #   1. A canonical EBNA2 splice junction (`ebna2_active`, set by the
    #      SHARED splice classifier's anchored, chimera-free patterns --
    #      rebveal.splice / nc_007605.yaml W_to_EBNA2_acceptor and related --
    #      which structurally exclude the polyC island; reused here, not
    #      hand-rolled).
    #   2. A second clean latency or lytic gene (any TEST_GENES/LYTIC_FOUND
    #      hit other than the CHIMERA_PRONE_LATENCY / MARGINAL_LATENCY genes
    #      themselves -- EBNA1 does not count as "clean" for this purpose
    #      either, see rebveal._latency_composition).
    print(f"\n{'='*80}")
    print(f"STEP 5b: Lone-EBNA2 guard {elapsed()}")
    print("=" * 80)

    from rebveal._latency_composition import CHIMERA_PRONE_LATENCY, MARGINAL_LATENCY

    n_ebna2_guard_excluded = 0
    for key in list(t3_called):
        y_full = bcell_vec[key]
        lat_present = {g for g in TEST_GENES if y_full[ALL_GENE_IDX[g]] > 0}
        if not (lat_present & CHIMERA_PRONE_LATENCY):
            continue  # not an EBNA2-driven call at all

        other_clean_lat = lat_present - CHIMERA_PRONE_LATENCY - MARGINAL_LATENCY
        if other_clean_lat:
            continue  # corroborated by another clean latency gene already

        lytic_present = any(y_full[ALL_GENE_IDX[g]] > 0 for g in LYTIC_FOUND)

        jl = splice_info.get(key, {}).get('junction_latency', {})
        has_ebna2_splice = bool(jl.get('ebna2_active', False)) if isinstance(jl, dict) else False

        if not has_ebna2_splice and not lytic_present:
            t3_called.discard(key)
            n_ebna2_guard_excluded += 1

    print(f"  Excluded (lone BYRF1_EBNA2, no splice, no 2nd gene): {n_ebna2_guard_excluded:,}")
    print(f"  T3 calls after guard: {len(t3_called):,}")


    # ============================================================================
    # STEP 5c: COMPOSITION PRECISION FILTER
    # ============================================================================
    # STATISTICAL DECISION: this caller had no measured false-positive rate at
    # all until the in-silico spike-in ladder (`tools/make_spikein_ladder.py`,
    # 4 x 20,000 barcodes; positives = the EBV profile of a real infected LCL2
    # cell, negatives = the profile of a real EMPTY DROPLET given a real cell's
    # host depth). On that ladder the v10 FPR is 13.96 per 10,000 B cells,
    # against an expected biological prevalence of 1-30 per 10,000. At real
    # prevalence the false positives MATCH OR EXCEED the true ones: precision
    # at the 0.1% rung -- the only rung near a patient sample -- was 28.6%.
    #
    # The false positives are not bulk ambient. They are a second,
    # compositionally distinct ambient mode: late/structural lytic debris from
    # burst cells (BLLF1 10.4%, BKRF3 7.1%, BLRF2 4.1%, BMRF1, BALF2) with
    # near-zero EBNA-LP (0.6% vs 16.7% in bulk ambient), EBNA2 (0.4% vs 6.1%),
    # EBNA1 (0.3% vs 3.4%) and BART (0.6% vs 3.4%). Cosine to the bulk-ambient
    # composition the null is fitted on is only 0.386, so this debris reads as
    # "different from the null" and gets called. STEP 2's null is wrong for it,
    # and no threshold on that null can fix it -- every monotone AMOUNT axis is
    # INVERTED here (AUC 0.42 for total molecules, 0.40 for total reads and for
    # fold-over-expected; the false positives are LARGER than the true ones).
    #
    # So the discriminator is a ratio. Measured over the 785 baseline calls
    # (675 TP / 110 FP), median late/structural-lytic UMIs are 21 in a false
    # positive against 3 in a true positive, while latency UMIs are 7 against
    # 10. The rule is two clauses (rebveal._precision_filter):
    #   1. log2((latency + 0.5) / (late_lytic + 0.5)) >= 0
    #   2. >= 2 distinct latency loci, BART's three ORFs counted ONCE
    #
    #   rule                       TP    FP   recall   FPR/10k
    #   baseline, no filter       675   110    55.3%     13.96
    #   clause 1 only             627    43    51.4%      5.46
    #   BOTH (shipped default)    593    22    48.6%      2.79
    #
    # MOVED-THRESHOLD CONTROL: capped at this rule's own FPR (2.793/10k), the
    # best recall a SINGLE axis can buy on the same calls is obs_latency 7.6%,
    # obs_total 2.1%, latency UMIs 2.9%, fold_over_expected 1.9%, n loci 1.2%,
    # frac_latency 21.0%, log2(lat/late) alone 34.7% -- against 48.6% here.
    # FPR falls 5.0x while recall falls 1.14x. That is a real gain, not a
    # moved threshold.
    #
    # LIMITS, so a later reader can tell whether this still holds. The 22
    # surviving false positives are the measured floor: 8 are 3-4 UMI droplets
    # whose evidence is 100% latency across 2 loci, and nothing in a UMI pickle
    # separates those from a real latency-I cell -- only splice-junction or
    # TR-episome evidence can. And a FULLY LYTIC cell shuts down host
    # transcription, so it would look like a low-depth droplet carrying a
    # lytic-heavy profile; some of the 24 late-lytic "false positives" could be
    # real lytic infections that Seurat QC discarded. This ladder cannot settle
    # that. If your question is lytic reactivation rather than the latent
    # reservoir, run with `--no-precision-filter`.
    #
    # DEGRADES SAFELY: `reference_supports_filter` fails OPEN. A TWIST capture
    # panel annotates a handful of latency genes and no structural ORFs, so the
    # ratio is undefined there; rather than silently zeroing such a sample --
    # the failure mode that has already cost this project a cohort -- the
    # filter stands down and records why in summary.json. Splice-only calls
    # (`splice_certain_calls`, unioned in at STEP 8) never pass through here,
    # and any called barcode with no UMI entry at all is kept untouched.
    print(f"\n{'='*80}")
    print(f"STEP 5c: Composition precision filter {elapsed()}")
    print("=" * 80)

    def _precision_counts(key):
        """{gene: umi_count} for a called barcode, or None if it has none.

        Reads `bcell_vec`, i.e. the pickle's own exon-level, strand-aware,
        smallest-containing-feature gene assignments. Nothing here re-derives a
        gene from a coordinate span: LMP2A's min/max span is 166,556 bp because
        its exons wrap the terminal repeat.
        """
        vec = bcell_vec.get(key)
        if vec is None:
            return None
        nz = np.nonzero(vec)[0]
        if nz.size == 0:
            return None
        return {ALL_GENES[i]: float(vec[i]) for i in nz}

    t3_called, precision_report = apply_precision_filter(
        t3_called, _precision_counts, PRECISION_FILTER_CFG, ALL_GENES)

    if precision_report.applied:
        print(f"  Reference: {precision_report.reason}")
        print(f"  Examined: {precision_report.n_examined:,}")
        print(f"  Removed (late-lytic-dominant or single-locus): "
              f"{precision_report.n_removed:,}")
        if precision_report.n_skipped_no_counts:
            print(f"  Kept, no UMI evidence to judge: "
                  f"{precision_report.n_skipped_no_counts:,}")
        for _s in sorted(precision_report.per_sample_before):
            print(f"    {_s}: {precision_report.per_sample_before[_s]:,} -> "
                  f"{precision_report.per_sample_after.get(_s, 0):,}")
        for _s in precision_report.samples_zeroed:
            print(f"    *** WARNING [{_s}]: the precision filter removed EVERY "
                  f"call in this sample.")
            print(f"    *** Re-run with --no-precision-filter to see them. A "
                  f"sample whose entire EBV signal is late/structural lytic is "
                  f"either burst debris or a lytic reactivation this filter "
                  f"cannot tell apart.")
    else:
        print(f"  NOT APPLIED: {precision_report.reason}")
    print(f"  T3 calls after precision filter: {len(t3_called):,}")


    # ============================================================================
    # STEP 6: TIER 4
    # ============================================================================
    print(f"\n{'='*80}")
    t4_comparison = set()  # v10: comparison only, not a calling tier
    t4_results = {}

    print(f"STEP 6: T4 total deviance -- COMPARISON ONLY (not a calling tier) {elapsed()}")
    print("=" * 80)

    # Robust phi estimation (exclude T3 calls)
    sample_phi_all = {}
    for s in ALL_SAMPLES:
        s_keys = [k for k in keys_all if k[0] == s and k not in t3_called]
        if len(s_keys) < 50:
            sample_phi_all[s] = STAGE2_PHI_FLOOR
            continue
        obs = np.array([bcell_vec[k].sum() for k in s_keys])
        pred = np.array([np.exp(sample_glm_all.get(s, global_glm_all)[0]
                        + sample_glm_all.get(s, global_glm_all)[1]
                        * np.log(ncount.get(k, 0) + 1)) for k in s_keys])
        pred_safe = np.maximum(pred, 1e-6)
        pearson_sq = (obs - pred)**2 / pred_safe
        phi_robust = float(np.median(pearson_sq) / 0.4549)
        sample_phi_all[s] = np.clip(phi_robust, STAGE2_PHI_FLOOR, STAGE2_PHI_MAX)

    global_phi_all = np.median(list(sample_phi_all.values())) if sample_phi_all else STAGE2_PHI_FLOOR
    print(f"  Global median phi (all genes): {global_phi_all:.2f}")

    keys_t4 = [k for k in keys_all if k not in t3_called
                and bcell_vec[k].sum() >= STAGE2_MIN_TOTAL_UMI]
    print(f"  T4 candidates: {len(keys_t4):,}")

    for key in keys_t4:
        y = bcell_vec[key]
        s = key[0]
        nc = ncount.get(key, 0)
        obs_total = float(y.sum())
        a_t, b_t = sample_glm_all.get(s, global_glm_all)
        pred_total = np.exp(a_t + b_t * np.log(nc + 1))
        pred_safe = max(pred_total, 1e-10)

        if obs_total > 0:
            dev = max(2 * (obs_total * np.log(obs_total / pred_safe)
                          - (obs_total - pred_safe)), 0.0)
        else:
            dev = 2 * pred_safe

        phi = sample_phi_all.get(s, global_phi_all)
        scaled = dev / max(phi, 1.0)
        pval = float(sp_stats.chi2.sf(scaled, 1)) if obs_total > pred_safe else 1.0

        t4_results[key] = {
            'deviance_t4': dev, 'pval_t4': pval,
            'pred_total': pred_total, 'obs_total': obs_total,
        }

    # Per-sample BH FDR
    for samp in ALL_SAMPLES:
        samp_keys = [k for k in keys_t4 if k[0] == samp]
        if not samp_keys:
            continue
        samp_pvals = np.array([t4_results[k]['pval_t4'] for k in samp_keys])
        samp_fdrs = bh_fdr(samp_pvals)
        n_called_samp = 0
        for i, k in enumerate(samp_keys):
            t4_results[k]['fdr_t4'] = samp_fdrs[i]
            if samp_fdrs[i] < FDR_CUTOFF_T4:
                t4_comparison.add(k)
                n_called_samp += 1
        print(f"    {samp}: {n_called_samp:,}/{len(samp_keys):,} T4 calls")

    print(f"  T4 comparison hits (NOT calls): {len(t4_comparison):,}")


    # ============================================================================
    # STEP 7: T5 REMOVED IN v10 (see DECISIONS.md entry 2)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 7: T5 removed in v10 {elapsed()}")
    print("=" * 80)
    print("  Shared-model excess (T5) cut from calling pipeline.")
    print("  See DECISIONS.md entry 2 for rationale.")


    # ============================================================================
    # STEP 8: UNION + TIER ASSIGNMENT (v10: T3 primary, T1/T2 as annotations)
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 8: Union + tier assignment {elapsed()}")
    print("=" * 80)

    # v10: T3 is the sole statistical test. T1/T2 are confidence annotations.
    # STATISTICAL DECISION: Splice evidence alone is not sufficient for calling
    # when the scanner runs at a different threshold than the adaptive selection.
    # At t=0.1, ambient contains spliced mRNA (including MAPQ255 reads) at rates
    # that make single-read signals indistinguishable from noise. Once the scanner
    # runs at the adaptive threshold, stratified BH on MAPQ255-canonical counts
    # can promote splice to an independent calling criterion.
    # T4 is comparison-only. T5 is removed.
    #
    # Task 3.3: SPLICE-CERTAIN is now a standalone positive tier, unioned with
    # T3. Previously a cell with a rock-solid canonical splice junction but no
    # T3 gene evidence was demoted to annotation-only and never reached
    # positive_cells.csv -- a real sensitivity loss, since a clean anchored
    # splice junction is strong evidence of EBV latency on its own.
    # "Splice-certain" reuses the SAME shared classifier Task 3.1 reused for
    # the lone-EBNA2 corroboration check (rebveal.splice.JunctionClassifier via
    # classify_junction_latency above), not a hand-rolled test: a cell is
    # splice-certain iff >=1 of its canonical splice-scanner junctions matches
    # a latency-diagnostic anchor/range pattern (n_latency_junctions >= 1).
    # Every coordinate reaching that classifier already cleared two structural
    # guards upstream in rebveal._splice_scan.extract_splice_junctions: a
    # canonical (GT-AG/GC-AG) splice motif, and >=MIN_M_BP(20)bp of real
    # aligned (M) sequence anchoring BOTH sides of the junction -- never a
    # single-base sliver dangling off ambient noise. The classifier's anchor/
    # range patterns additionally structurally exclude the EBNA2 polyproline
    # polyC low-complexity island (NC_007605 36401-36522): no pattern's donor/
    # acceptor window overlaps that interval (see nc_007605.yaml provenance
    # notes + test_splice_classifier.py's TestPolyprolineExclusion), so a
    # junction landing inside it classifies "no_latency_junctions" and never
    # counts here. Unlike tier1_calls/tier2_calls (T1/T2), this does NOT also
    # require passing the per-sample ambient-Poisson FDR test: splice-
    # certainty is a structural claim about the read itself (anchored,
    # canonical, pattern-matched), not a statistical claim about its rarity
    # relative to ambient noise, so it stands independent of that test.
    #
    # 1.18.0 adds a READ-SUPPORT GATE on top of all of that, because the
    # structural argument above has a hole: it proves the MOLECULE is genuine
    # EBV latency mRNA, not that the molecule was transcribed in this
    # droplet's cell. Ambient is genuine mRNA in the wrong droplet, so a cell
    # promoted on a SINGLE spliced read is promoted on evidence ambient can
    # supply. Measured on two cohorts, every doubtful splice-certain call was
    # the single-read one: see rebveal._splice_certain and
    # docs/validation_results.md. `min_latency_junction_reads: 1` restores the
    # pre-1.18.0 behaviour.
    splice_certain_calls = set()
    splice_read_gate_blocked = {}
    for key, si in splice_info.items():
        jl = si.get('junction_latency', {})
        if not (isinstance(jl, dict) and jl.get('n_latency_junctions', 0) >= 1):
            continue
        ok, why = _splice_passes_read_gate(
            si, _splice_classifier, MIN_LATENCY_JUNCTION_READS)
        if ok:
            splice_certain_calls.add(key)
        else:
            splice_read_gate_blocked[key] = why
    if splice_read_gate_blocked:
        print(f"\n  Splice read gate (min_latency_junction_reads: "
              f"{MIN_LATENCY_JUNCTION_READS}) held back "
              f"{len(splice_read_gate_blocked):,} structurally splice-certain "
              f"cell(s):")
        for key, why in sorted(splice_read_gate_blocked.items(),
                               key=lambda kv: str(kv[0]))[:10]:
            name = "_".join(str(p) for p in key) if isinstance(key, tuple) \
                else str(key)
            print(f"    {name}: {why}")

    all_called = t3_called | splice_certain_calls
    n_splice_certain_only = len(splice_certain_calls - t3_called)
    print(f"\n  Splice-certain calls: {len(splice_certain_calls):,} "
          f"({n_splice_certain_only:,} T3-negative, newly unioned into positive_cells.csv)")

    # Splice-only cells for annotation: statistically-significant splice tier
    # (T1/T2, ambient-FDR-gated) that are neither T3-called nor already
    # promoted via the structural splice-certain tier above. Unchanged
    # semantics from pre-Task-3.3: still annotation-only, not written to
    # positive_cells.csv.
    splice_only = splice_called - all_called

    cell_tier = {}
    cell_splice_tier = {}
    cell_confidence = {}

    for key in all_called:
        cell_tier[key] = 'T3' if key in t3_called else 'splice'

        # Splice annotation
        if key in tier1_calls:
            cell_splice_tier[key] = 'T1'
        elif key in tier2_calls:
            cell_splice_tier[key] = 'T2'
        elif key in splice_certain_calls:
            cell_splice_tier[key] = 'splice_certain'
        else:
            cell_splice_tier[key] = None

        # Confidence
        has_splice = key in splice_called or splice_info.get(key, {}).get('above_ambient', False)
        has_splice_pg = splice_test_total.get(key, 0) > 0
        any_splice = has_splice or has_splice_pg or key in splice_certain_calls

        if any_splice:
            cell_confidence[key] = 'high'
        else:
            cell_confidence[key] = 'medium'

    # Splice-only cells: biological evidence but below statistical threshold
    for key in splice_only:
        cell_tier[key] = 'splice_only'
        if key in tier1_calls:
            cell_splice_tier[key] = 'T1'
        elif key in tier2_calls:
            cell_splice_tier[key] = 'T2'
        else:
            cell_splice_tier[key] = 'T2'  # must have splice to be in splice_called
        cell_confidence[key] = 'splice_only'

    # Concordance metric
    n_splice_validated = len(splice_called & t3_called)
    n_splice_total = len(splice_called)
    n_splice_only = len(splice_only)
    print(f"\n  Splice-T3 concordance: {n_splice_validated}/{n_splice_total} "
          f"splice-validated cells also pass T3")
    if n_splice_only > 0:
        print(f"  Splice-only (biological evidence, below T3 threshold): {n_splice_only}")

    conf_counts = Counter(cell_confidence[k] for k in all_called)

    print(f"\n  Total T3 calls: {len(all_called):,} / {len(bcell_vec):,} B cells "
          f"({100*len(all_called)/max(len(bcell_vec),1):.3f}%)")
    print(f"  T4 comparison hits (not calls): {len(t4_comparison):,}")
    print(f"  `confidence` column of positive_cells.csv (evidence strength "
          f"among the called cells; every one of them is call == high in "
          f"ebv_positive_cells.csv): high={conf_counts.get('high',0)}, "
          f"medium={conf_counts.get('medium',0)}")

    print(f"\n  Per-sample:")
    for s in ALL_SAMPLES:
        n_s = sum(1 for k in all_called if k[0] == s)
        n_b = sum(1 for k in bcell_vec if k[0] == s)
        rate = 100 * n_s / n_b if n_b > 0 else 0
        print(f"    {s}: {n_s:,} / {n_b:,} ({rate:.3f}%)")

    # T cell FP check
    tc_fp = sum(1 for k in all_called if k in tcell_set)
    print(f"\n  T cell FP: {tc_fp}")


    # ============================================================================
    # STEP 9: COMPOSITION TEST + LATENCY CLASSIFICATION
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 9: Classification {elapsed()}")
    print("=" * 80)

    # Build program probability vectors
    test_gene_list = [g for g in ALL_TEST_GENES if g in ALL_GENE_IDX]
    PROGRAM_PROB = {}
    for prog_name, profile in PROGRAM_PROFILES.items():
        vec = np.array([profile.get(g, 0.0) for g in test_gene_list])
        vec = np.maximum(vec, 1e-10)
        PROGRAM_PROB[prog_name] = vec / vec.sum()

    # Lytic profile
    lytic_profile = {g: 5.0 if g in set(LYTIC_GENES) else (1.0 if g in ('EBER1', 'EBER2') else 0.0)
                     for g in test_gene_list}
    lytic_vec = np.array([lytic_profile.get(g, 0.0) for g in test_gene_list])
    lytic_vec = np.maximum(lytic_vec, 1e-10)
    PROGRAM_PROB['Lytic'] = lytic_vec / lytic_vec.sum()

    # Composition + latency for all called cells
    for key in sorted(all_called):
        y_full = bcell_vec[key]
        y_test = np.array([y_full[ALL_GENE_IDX[g]] for g in test_gene_list if g in ALL_GENE_IDX])
        s = key[0]
        p_amb = sample_test_p.get(s, pooled_lat_p)[:len(y_test)]
        if len(p_amb) != len(y_test):
            p_amb = np.ones(len(y_test)) / len(y_test)

        lr, prog, mix, cos = multinomial_lr(y_test, p_amb, PROGRAM_PROB, MIX_FRACTIONS)

        # Per-gene elevated test for latency classification
        pred_lat = cell_pred_lat.get(key, 0.1)
        lam_lat = pred_lat * sample_lat_p.get(s, pooled_lat_p)
        elevated = set()
        for lg in TEST_GENES:
            idx = ALL_GENE_IDX.get(lg)
            if idx is None:
                continue
            y_g = y_full[idx]
            lam_g = max(lam_lat[TEST_GENES.index(lg)] if lg in TEST_GENES and TEST_GENES.index(lg) < len(lam_lat) else 1e-10, 1e-10)
            p_gene = sp_stats.poisson.sf(y_g - 1, lam_g) if y_g > 0 else 1.0
            if y_g > 0 and p_gene < 0.05:
                elevated.add(lg)

        lytic_elevated = set()
        for lg in LYTIC_FOUND:
            idx = ALL_GENE_IDX[lg]
            y_g = y_full[idx]
            if y_g > 0:
                lytic_elevated.add(lg)

        # STATISTICAL DECISION: Expanded gene-set latency classification
        # Rationale: The 11-gene classifier (9 latency + 2 lytic) leaves 64 EBV genes
        # unused, causing 82% of cells to be Latency_0 or Unclassifiable even when
        # they have clear lytic or structural gene expression. The expanded classifier
        # uses all detected genes grouped by biological function.
        # Alternatives: 11-gene classifier (too narrow), unsupervised clustering
        # (hard to interpret biologically).
        # References: Rickinson & Kieff (Fields Virology), Kenney & Mertz 2014.

        # Gene categories for expanded classification.
        # Note: BHLF1 (IE antisense), BFRF1A (late capsid), BDLF3.5 (late glycoprotein),
        # LF1 (minor lytic) added 2026-05-14 from the NC_007605 annotation
        # annotation (lifted to V01555.2). Existing pickles built pre-lift see 0 UMIs
        # for these genes; new pickles built against updated GTF will populate them.
        _IE_LYTIC = {'BZLF1', 'BRLF1', 'BHLF1'}
        _EARLY_LYTIC = {'BMRF1', 'BALF5', 'BALF2', 'BSLF2_BMLF1', 'BHRF1',
                        'BILF1', 'BGLF4', 'BXLF1', 'BORF2', 'BBLF4'}
        _LATE_LYTIC = {'BLLF1', 'BALF4', 'BXLF2', 'BKRF2', 'BDLF3', 'BFRF3',
                       'BNRF1', 'BcLF1', 'BILF2', 'BLLF3', 'BMRF2', 'BOLF1',
                       'BDLF3.5', 'BFRF1A', 'LF1'}
        _STRUCTURAL = {'BPLF1', 'BFRF2', 'BGLF1', 'BGLF2', 'BGLF5', 'BVLF1',
                       'BWRF1', 'BORF1', 'BXRF1', 'BDLF1', 'BDLF4', 'BBRF1',
                       'BFLF1', 'BKRF4', 'BCRF2', 'BTRF1', 'BFRF1', 'BDLF2',
                       'BGLF3', 'BGLF3.5', 'BNLF2a', 'BARF1', 'BBLF2_BBLF3'}
        _LATENT_ALL = {'BYRF1_EBNA2', 'EBNA-LP_exon', 'EBNA-LP_locus', 'EBNA3B', 'EBNA3C',
                       'LMP1', 'LMP2A', 'LMP2B', 'EBER1', 'EBER2'}

        def _g(gene):
            idx = ALL_GENE_IDX.get(gene)
            return int(y_full[idx]) if idx is not None else 0

        has_ebna2 = _g('BYRF1_EBNA2') > 0
        has_ebna3 = _g('EBNA3B') > 0 or _g('EBNA3C') > 0
        # LMP evidence = LMP1 OR LMP2A (Task 3.2 fix-pass): the YAML cascade's
        # III/IIb discriminator already treats lmp1_active OR lmp2a_active as
        # "LMP present" (nc_007605.yaml Latency_III/Latency_IIb rules), and
        # _latency_composition.py's classify_latency_program already pools
        # LMP1/LMP2A/LMP2B the same way. This Python hard-rule was LMP2A-blind
        # (LMP1-only), so an EBNA2/3-active + LMP2A-only cell disagreed with
        # the YAML path (mislabeled Latency_IIb instead of Latency_III).
        has_lmp = _g('LMP1') > 0 or _g('LMP2A') > 0
        has_eber = _g('EBER1') > 0 or _g('EBER2') > 0
        # Latency I is Qp-driven EBNA1 (Rowe 1992; Tierney 1994). EBER
        # abundance is a hallmark of latency in situ but is NOT a per-cell
        # measurement in this data -- the EBER reads arrive as a bulk amplicon
        # carrying EBER1's own first 16bp where the cell barcode belongs, so an
        # "EBER+ barcode" reports the amplicon, not the cell. EBNA1 is what
        # distinguishes a Latency I cell here.
        has_ebna1 = _g('EBNA1') > 0
        has_ie = any(_g(g) > 0 for g in _IE_LYTIC)
        n_early = sum(1 for g in _EARLY_LYTIC if _g(g) > 0)
        n_late = sum(1 for g in _LATE_LYTIC if _g(g) > 0)
        n_struct = sum(1 for g in _STRUCTURAL if _g(g) > 0)
        n_latent = sum(1 for g in _LATENT_ALL if _g(g) > 0)
        n_lytic = sum(1 for g in (_IE_LYTIC | _EARLY_LYTIC | _LATE_LYTIC) if _g(g) > 0)
        has_sig_lytic = has_ie or n_early >= 2
        obs_total = float(y_full.sum())

        # EBNA2/EBNA3-active premise (Task 3.2): either family member is
        # sufficient evidence of Cp/Wp-driven transcription (Kempkes & Ling
        # 2015, PMID 26428371) -- single-cell UMI capture is sparse enough
        # that requiring BOTH EBNA2 and an EBNA3 detected in the same cell
        # under-calls the program. What actually discriminates Latency III
        # from Latency IIb is LMP1/NFkB status, not which EBNA-family member
        # got captured (Messinger et al. 2019, mBio, PMID 31266868): III is
        # LMP-positive, IIb is the same EBNA2/3-active premise but
        # LMP-negative -- a distinct, biologically real program, not a
        # weaker version of III (previously mislabeled Latency_III here).
        has_ebna23_active = has_ebna2 or has_ebna3

        if has_ebna23_active and has_sig_lytic:
            latency = 'Lat_III_Lytic'
        elif has_ebna23_active and has_lmp:
            latency = 'Latency_III'
        elif has_ebna23_active:
            latency = 'Latency_IIb'
        elif has_lmp and not has_ebna2:
            latency = 'Latency_II'
        elif has_sig_lytic:
            # IE or >=2 early lytic genes without >=3 late genes: immediate-early
            # and/or early lytic transcripts detected without the late structural
            # signature. This is the "abortive lytic" state (Kenney 2014,
            # Münz 2019) where the lytic cascade is triggered but collapses
            # before virion production -- increasingly recognized as a driver of
            # autoimmune inflammation in SLE, MS, and CIDP.
            latency = 'Abortive_lytic'
        elif n_late >= 3:
            latency = 'Lytic_late'
        elif has_ebna1 and not has_ebna2 and not has_lmp and n_lytic == 0:
            # Latency I: Qp-driven EBNA1, no EBNA2/LMP, no lytic. EBER may or
            # may not accompany it; it is never sufficient on its own.
            latency = 'Latency_I'
        elif has_eber and not has_ebna1 and not has_ebna2 and not has_lmp and n_lytic == 0:
            # EBER-ONLY. This used to return Latency_I -- the single most
            # consequential mislabel in the classifier, because EBER1/EBER2
            # were also the top-weighted genes in every program profile
            # (weight 10), so the bulk-amplicon artifact both drove the call
            # and named the program. Labelled honestly instead; see the EBER
            # policy block in PARAMETERS. Unreachable under the default
            # eber_policy='exclude', which keeps EBER out of the panel entirely.
            latency = 'EBER_only'
        elif n_latent > 0 and n_lytic > 0:
            latency = 'Mixed_latent_lytic'
        elif n_struct >= 2 and n_latent == 0 and n_lytic == 0:
            latency = 'Structural_only'
        elif obs_total <= 3 and n_latent == 0 and n_lytic == 0:
            latency = 'Low_signal'
        elif obs_total > 0:
            latency = 'Unresolved'
        else:
            latency = 'No_signal'

        # Junction-based latency (from splice scanner coordinates, Fix 1)
        si = splice_info.get(key, {})
        jl = si.get('junction_latency', {})
        junction_latency = jl.get('junction_latency', 'no_data') if isinstance(jl, dict) else 'no_data'

        # For splice-validated cells, prefer junction-based classification when it's
        # informative (not "no_junctions" / "no_latency_junctions" / "no_data").
        # Task 3.3: also apply to splice_certain_calls -- a T3-negative,
        # splice-certain-only cell has no UMI-based evidence at all (the hard-
        # rule ladder above falls through to 'No_signal'/'Low_signal' for it),
        # so the junction classifier's label is the ONLY informative signal
        # available and must not be dropped on the floor.
        _informative_jl = junction_latency not in ('no_junctions', 'no_latency_junctions', 'no_data')
        if _informative_jl and key in (tier1_calls | tier2_calls | splice_certain_calls):
            # Map junction classifications to the same vocabulary as UMI-based.
            # New labels added in splice classifier rewrite (May 2026):
            #   Lat_III_Lytic - EBNA2 + lytic immediate-early (BZLF1/BMLF1/BRLF1/BTRF1)
            #   Latency_I     - Qp-driven EBNA1 only (Lat I diagnostic)
            #   Lytic_IE      - BZLF1/BMLF1/BRLF1 without latency markers
            #   RPMS1_only    - RPMS1 ncRNA alone (rare; expressed across programs)
            # Latency_IIb added Task 3.2 (2026-07): EBNA2/EBNA3-active,
            # LMP-negative -- III requires LMP (Messinger 2019, PMID 31266868).
            _jl_map = {
                'Lat_III_Lytic': 'Lat_III_Lytic',
                'Latency_III': 'Latency_III',
                'Latency_IIb': 'Latency_IIb',
                'Latency_II': 'Latency_II',
                'Latency_I': 'Latency_I',
                'Wp_restricted': 'Wp_restricted',
                # Task 3.2: EBNA2 donor active with no EBNA3/LMP junction evidence
                # is Latency IIb, not III -- III requires LMP (Messinger et al.
                # 2019, mBio, PMID 31266868). Previously mapped to Latency_III.
                'EBNA2_only': 'Latency_IIb',
                'EBNA_LP_only': 'Wp_restricted',
                'LMP_only': 'Latency_II',
                'Lytic_IE': 'Abortive_lytic',
                'BART_only': 'BART_only',
                'RPMS1_only': 'BART_only',
            }
            latency = _jl_map.get(junction_latency, latency)

        # Store
        if key not in stage1_results:
            stage1_results[key] = {'pred_lat': pred_lat, 'obs_latency': 0, 'obs_total': 0,
                                    'y': y_full, 'deviance': 0, 'd_enrich': 0, 'd_comp': 0}
        stage1_results[key]['comp_lr'] = lr
        stage1_results[key]['comp_program'] = prog
        stage1_results[key]['comp_mix'] = mix
        stage1_results[key]['cosine_ambient'] = cos
        stage1_results[key]['latency_program'] = latency
        stage1_results[key]['junction_latency'] = junction_latency
        stage1_results[key]['elevated_genes'] = elevated

    prog_counts = Counter(stage1_results[k].get('latency_program', 'unknown') for k in all_called)
    print(f"\n  Latency breakdown:")
    for p in ['Lat_III_Lytic', 'Latency_III', 'Latency_IIb', 'Latency_II', 'Latency_I',
              'Abortive_lytic', 'Lytic_late', 'Mixed_latent_lytic', 'EBER_only',
              'Structural_only', 'Low_signal', 'Unresolved', 'No_signal']:
        if prog_counts.get(p, 0) > 0:
            print(f"    {p}: {prog_counts[p]}")


    # ============================================================================
    # STEP 9b: COMPOSITION GATE (post-classification filter)
    # ============================================================================
    # v10: GOF test replaces cosine gate. Test each T3 call against ambient multinomial.
    # Cells that fail to reject H0 (profile indistinguishable from ambient) are labeled
    # "composition_unresolved" rather than removed. Old cosine gate logged for comparison.
    cell_composition_status = {}
    n_gof_unresolved = 0
    n_cosine_would_gate = 0  # comparison: how many the old gate would have removed

    for key in list(all_called):
        if cell_tier.get(key) != 'T3':
            cell_composition_status[key] = 'N/A'
            continue

        s = key[0]
        y = bcell_vec[key]
        amb_p = sample_p.get(s, pooled_p)
        r1 = stage1_results.get(key, {})
        cos = r1.get('cosine_ambient', 0.0)

        # GOF test against ambient
        gof_pval, rejects_ambient = test_ambient_gof(y, amb_p, GOF_ALPHA)
        stage1_results[key]['gof_pval'] = gof_pval
        stage1_results[key]['gof_rejects_ambient'] = rejects_ambient

        if rejects_ambient:
            cell_composition_status[key] = 'composition_significant'
        else:
            cell_composition_status[key] = 'composition_unresolved'
            n_gof_unresolved += 1

        # Log what old cosine gate would have done (for comparison)
        if cos > COSINE_AMBIENT_GATE:
            n_cosine_would_gate += 1

    n_gof_significant = sum(1 for k in all_called
                            if cell_composition_status.get(k) == 'composition_significant')

    print(f"\n  GOF composition test (alpha={GOF_ALPHA}):")
    print(f"    Significant (rejects ambient H0): {n_gof_significant}")
    print(f"    Unresolved (fails to reject): {n_gof_unresolved}")
    print(f"    Old cosine gate would have removed: {n_cosine_would_gate} (comparison only)")


    # ============================================================================
    # STEP 9c: THRESHOLD STABILITY ANNOTATION
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 9c: Threshold stability {elapsed()}")
    print("=" * 80)

    cell_stability = {}
    n_stable = 0
    n_fragile = 0
    n_stability_na = 0

    for key in all_called:
        if cell_tier.get(key) != 'T3':
            cell_stability[key] = 'N/A'
            n_stability_na += 1
            continue

        s = key[0]
        bc = key[1]
        t_selected = sample_threshold.get(s)
        if t_selected is None:
            cell_stability[key] = 'N/A'
            n_stability_na += 1
            continue

        # Check if stricter threshold exists
        t_idx = THRESHOLD_OPTIONS.index(t_selected) if t_selected in THRESHOLD_OPTIONS else -1
        if t_idx < 0 or t_idx >= len(THRESHOLD_OPTIONS) - 1:
            cell_stability[key] = 'N/A'
            n_stability_na += 1
            continue

        # Check if cell survives at next stricter threshold
        # (pre-extracted in strict_threshold_lat before pickle was freed)
        strict_lat_sum = strict_threshold_lat.get(key, 0)

        if strict_lat_sum >= MIN_LATENCY_UMI:
            cell_stability[key] = 'stable'
            n_stable += 1
        else:
            cell_stability[key] = 'fragile'
            n_fragile += 1

    print(f"  Stable (survives stricter threshold): {n_stable}")
    print(f"  Fragile (lost at stricter threshold): {n_fragile}")
    print(f"  N/A (no stricter threshold or splice-only): {n_stability_na}")


    # ============================================================================
    # STEP 10: OUTPUT
    # ============================================================================
    print(f"\n{'='*80}")
    print(f"STEP 10: Write output {elapsed()}")
    print("=" * 80)

    # Positive cells CSV
    csv_fields = [
        'sample', 'barcode', 'tier', 'splice_tier', 'confidence', 'stability',
        'latency_program',       # primary hard-rule latency classification
        'latency_program_soft',  # soft multinomial posterior from composition test
        'obs_total', 'obs_latency', 'ncount', 'pred_lat', 'pred_total',
        'fold_over_expected',
        'fdr_combined', 'fdr_enrich', 'fdr_comp', 'fdr_t4_comparison',
        'composition_status', 'gof_pval',
        'comp_lr', 'comp_program', 'comp_mix', 'cosine_ambient',
        'canonical_spliced', 'mapq255_canonical', 'has_repro_junction',
        'splice_genes', 'splice_pval',
        'splice_pergene_total',
        'junction_latency',
        'ebna2_active', 'ebna_lp_active', 'ebna1_active',
        'ebna3b_active', 'ebna3c_active',
        'lmp1_active', 'lmp2a_active',
        'bzlf1_active', 'bmlf1_active', 'brlf1_active', 'btrf1_active',
        'qp_ebna1_active', 'rpms1_active', 'bart_active', 'bart_antisense_active',
        'n_w_junctions', 'n_polycistronic', 'n_latency_junctions',
        'n_lytic_junctions', 'n_bart_junctions', 'n_rpms1_junctions',
        'n_unclassified',
        'bcr_rescued',
        'group',
    ]
    for g in ALL_TEST_GENES:
        if f"umi_{DISPLAY.get(g, g)}" not in csv_fields:
            csv_fields.append(f"umi_{DISPLAY.get(g, g)}")

    csv_path = os.path.join(OUTDIR, "positive_cells.csv")
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=csv_fields)
        writer.writeheader()
        for key in sorted(all_called):
            s, bc = key
            y = bcell_vec[key]
            r1 = stage1_results.get(key, {})
            r4 = t4_results.get(key, {})
            si = splice_info.get(key, {})
            nc = ncount.get(key, 0)

            pred_lat = r1.get('pred_lat', 0)
            pred_total = r4.get('pred_total', r1.get('pred_total', 0))
            obs_total = float(y.sum())
            fold = obs_total / max(pred_total, 0.1) if pred_total > 0 else obs_total

            row = {
                'sample': s, 'barcode': bc,
                'tier': cell_tier[key],
                'splice_tier': cell_splice_tier.get(key, ''),
                'confidence': cell_confidence[key],
                'stability': cell_stability.get(key, ''),
                'latency_program': r1.get('latency_program', ''),
                'latency_program_soft': r1.get('comp_program', ''),
                'obs_total': int(obs_total),
                'obs_latency': int(r1.get('obs_latency', y[TEST_IDX].sum())),
                'ncount': int(nc),
                'pred_lat': f"{pred_lat:.4f}",
                'pred_total': f"{pred_total:.4f}",
                'fold_over_expected': f"{fold:.2f}",
                'fdr_combined': f"{r1.get('fdr_combined', 1.0):.6f}",
                'fdr_enrich': f"{r1.get('fdr_enrich', 1.0):.6f}",
                'fdr_comp': f"{r1.get('fdr_comp', 1.0):.6f}",
                'fdr_t4_comparison': f"{r4.get('fdr_t4', 1.0):.6f}",
                'composition_status': cell_composition_status.get(key, ''),
                'gof_pval': f"{r1.get('gof_pval', 1.0):.6f}",
                'comp_lr': f"{r1.get('comp_lr', 0):.4f}",
                'comp_program': r1.get('comp_program', ''),
                'comp_mix': f"{r1.get('comp_mix', 0):.2f}",
                'cosine_ambient': f"{r1.get('cosine_ambient', 1.0):.4f}",
                'canonical_spliced': si.get('canonical_spliced', 0),
                'mapq255_canonical': si.get('mapq255_canonical', 0),
                'has_repro_junction': si.get('has_repro_junction', False),
                'splice_genes': si.get('splice_genes', ''),
                'splice_pval': f"{si.get('splice_pval', 1.0):.6f}",
                'splice_pergene_total': splice_test_total.get(key, 0),
                'junction_latency': r1.get('junction_latency', ''),
                # `rescued_cells` is bound unconditionally at function-body
                # level well above this point, so the old
                # `if 'rescued_cells' in dir()` guard could never fire. It was
                # dead code of the same shape as the one that silently blanked
                # `latency_program` for every high call -- see
                # tests/test_no_undefined_names.py.
                'bcr_rescued': key in rescued_cells,
                'group': sample_to_group.get(s, ''),
            }
            # Splice classifier flags + counters from the per-cell junction_latency dict
            _jl = si.get('junction_latency') if isinstance(si.get('junction_latency'), dict) else {}
            for _flag in ('ebna2_active', 'ebna_lp_active', 'ebna1_active',
                          'ebna3b_active', 'ebna3c_active',
                          'lmp1_active', 'lmp2a_active',
                          'bzlf1_active', 'bmlf1_active', 'brlf1_active', 'btrf1_active',
                          'qp_ebna1_active', 'rpms1_active', 'bart_active',
                          'bart_antisense_active'):
                row[_flag] = _jl.get(_flag, '')
            for _ctr in ('n_w_junctions', 'n_polycistronic', 'n_latency_junctions',
                         'n_lytic_junctions', 'n_bart_junctions', 'n_rpms1_junctions',
                         'n_unclassified'):
                row[_ctr] = _jl.get(_ctr, '')
            # Two spellings of one gene (`EBNA-LP_exon` / `EBNA-LP_locus`)
            # display under one name: one column, holding their sum. Only one
            # spelling exists in any reference, so the sum is that one's count.
            for g in ALL_TEST_GENES:
                idx = ALL_GENE_IDX.get(g, -1)
                col = f"umi_{DISPLAY.get(g, g)}"
                row[col] = row.get(col, 0) + (int(y[idx]) if idx >= 0 else 0)
            writer.writerow(row)

    print(f"  Positive cells: {csv_path}")

    # ------------------------------------------------------------------
    # THE eber_candidate TIER (rebveal._eber_candidates).
    #
    # Reads the finished call set and relabels answer-file rows; it runs after
    # every test and every FDR, and nothing below feeds back into them. A
    # failure leaves the tier empty and says so in the header.
    # ------------------------------------------------------------------
    eber_candidates = {}        # (sample, barcode) -> EberMolecules
    eber_screen_rejected = {}   # same, for cells whose EBER was all rejected
    eber_tier = {'status': 'error', 'min_latency_umi': MIN_LATENCY_UMI,
                 'eber_policy': EBER_POLICY, 'unscreened_samples': [],
                 'ambient': None}
    try:
        _tier_off = {
            s: _eber_tier_off_reason(
                eber_policy=EBER_POLICY, enabled=EBER_CANDIDATES_ENABLED,
                has_read_support=bool(EBER_SCREENABLE.get(s)),
                eber_on_panel=bool(EBER_ON_PANEL))
            for s in ALL_SAMPLES if s in sample_threshold}
        _tier_on = sorted(s for s, why in _tier_off.items() if why is None)
        _reasons = sorted({why for why in _tier_off.values() if why})
        eber_tier['status'] = ('on' if _tier_on else
                               _reasons[0] if _reasons else 'no_samples')
        eber_tier['unscreened_samples'] = sorted(
            s for s, why in _tier_off.items()
            if why == 'no_read_support') if _tier_on else []
        _tested = set(keys_nonzero_lat)
        _settled = set(all_called) | {
            tuple(_k) for _k, _why in getattr(precision_report, 'removed', [])}
        for _k, _y in bcell_vec.items():
            _found = EBER_MOLECULES.get((_k[0], sample_threshold.get(_k[0]), _k[1]))
            if _found is None or _y.sum() <= 0:
                continue
            _clauses = dict(
                is_b_cell=_k in bcell_vec, already_called=_k in _settled,
                eber_policy=EBER_POLICY,
                has_read_support=bool(EBER_SCREENABLE.get(_k[0])),
                was_tested=_k in _tested,
                n_latency=int(_y[TEST_IDX].sum()),
                min_latency_umi=MIN_LATENCY_UMI,
                enabled=EBER_CANDIDATES_ENABLED and bool(EBER_ON_PANEL))
            if _is_eber_candidate(n_eber_pass=_found.n_pass, **_clauses):
                eber_candidates[_k] = _found
            elif (_found.n_pass == 0 and _found.rejected
                  and _is_eber_candidate(n_eber_pass=1, **_clauses)):
                eber_screen_rejected[_k] = _found
        # Ambient context (rebveal._eber_ambient). `empty_vec` holds only the
        # empty droplets that carry an EBV molecule, so it cannot be the
        # denominator; the depth table can, under a strict per-sample rule
        # that keeps out cells the metadata simply left unannotated.
        eber_tier['ambient'] = _eber_ambient_context(
            _tier_on, ncount, cell_set, excluded_set, bcell_vec,
            EBER_MOLECULES, sample_threshold)
        print(f"  eber_candidate tier: {eber_tier['status']}, "
              f"{len(eber_candidates):,} candidate(s)")
    except Exception as _exc:                                    # noqa: BLE001
        eber_candidates, eber_screen_rejected = {}, {}
        eber_tier['status'] = 'error'
        print(f"  WARNING: the eber_candidate tier could not run: {_exc}")

    # ------------------------------------------------------------------
    # THE ANSWER FILE.
    #
    # The tiered outputs above are for someone who knows the tiering scheme.
    # This is for someone who does not: one row per candidate, `call` says how
    # much to trust it, `why` says on what grounds. Crucially it INCLUDES the
    # cells the precision filter removed -- on one hybrid-capture library that was most of the
    # FDR-passing calls, previously recorded only as a count and recoverable
    # only by re-running the whole library.
    # ------------------------------------------------------------------
    try:
        from rebveal._primary_output import write_primary_output

        from rebveal._precision_filter import barcode_composition

        def _answer_loci(_key):
            """Latency loci with >=1 molecule, as the composition filter counts them."""
            _counts = _precision_counts(_key)
            return barcode_composition(_counts).n_latency_loci if _counts else 0

        _primary_rows = []
        for key in sorted(all_called):
            s, bc = key
            y = bcell_vec[key]
            si = splice_info.get(key, {})
            r1 = stage1_results.get(key, {})
            # Distinct molecules, like `n_ebv_umi` beside it. The per-gene sum
            # (what `obs_latency` in positive_cells.csv holds, and what was
            # tested) counts a molecule shared by LMP2A and LMP2B twice.
            _lat = reported_latency_molecules(
                s, sample_threshold.get(s), bc,
                sum(float(y[ALL_GENE_IDX[g]]) for g in LATENCY_GENES
                    if g in ALL_GENE_IDX))
            _why = []
            # Membership in `splice_certain_calls` is what makes a cell
            # splice-certain. This used to test `si.get('n_canonical')`, a key
            # `splice_info` never carries, so the reason was never written and
            # a cell called on its junction alone read "passed T3
            # significance", which it had not.
            if key in splice_certain_calls:
                _why.append('splice-certain')
            if _lat:
                _why.append(f"{_lat:.0f} latency UMI")
            _primary_rows.append({
                "cell_id": f"{s}_{bc}", "sample": s, "barcode": bc,
                "call": "high",
                # `stage1_results[key]['latency_program']` is set above and `r1`
                # already holds it; the sibling writer at the `filtered` block
                # reads it the same way.
                #
                # This used to read `latency_program_by_key`, a name that is
                # defined NOWHERE in this file, guarded by
                # `if 'latency_program_by_key' in dir()`. Bare `dir()` lists the
                # LOCAL scope, so the guard was always False, the NameError
                # never surfaced, and every high call in the answer file shipped
                # a blank programme -- including LCL1 cells carrying 1,140
                # latency UMI, which are unambiguously latency III. A guard that
                # hides the error it is guarding against is worse than no guard.
                "latency_program": r1.get('latency_program', ''),
                "why": "; ".join(_why) or "passed T3 significance",
                "n_ebv_umi": reported_molecules(
                    s, sample_threshold.get(s), bc, y.sum()),
                "n_latency_umi": int(_lat),
                "n_latency_loci": _answer_loci(key),
                "fdr": r1.get('fdr_combined', ''),
                # The tier the cell was actually called on, as in
                # positive_cells.csv. This was the literal "T3", which
                # mislabelled every cell that failed T3 and was called on a
                # splice junction alone.
                "tier": cell_tier.get(key, "T3"),
            })

        # Cells the composition filter removed: significant, but not a coherent
        # latency programme. Shipped as `filtered` WITH the reason, because
        # ambient lytic debris and real lytic reactivation are indistinguishable
        # here and only the reader knows which question they are asking.
        _high_rows = {(r["sample"], r["barcode"]): r for r in _primary_rows}
        for (_s, _bc), _reason in getattr(precision_report, 'removed', []):
            _k = (_s, _bc)
            # A cell the filter removed can still be called on its splice
            # junction, and is then already listed above as `high`. One cell
            # gets one row: keep the call, and say on that row what the
            # filter decided, instead of writing a second, contradicting row.
            if _k in _high_rows:
                _high_rows[_k]["why"] += (
                    f"; composition filter removed its T3 call ({_reason})")
                continue
            _y = bcell_vec.get(_k)
            _primary_rows.append({
                "cell_id": f"{_s}_{_bc}", "sample": _s, "barcode": _bc,
                "call": "filtered", "latency_program": "",
                "why": _reason,
                "n_ebv_umi": (reported_molecules(
                    _s, sample_threshold.get(_s), _bc, _y.sum())
                    if _y is not None else ""),
                "n_latency_umi": "",
                "n_latency_loci": _answer_loci(_k) if _y is not None else "",
                "fdr": "", "tier": "T3 (composition-filtered)",
            })

        # EVERY remaining barcode carrying any EBV molecule. These are not
        # calls -- `call=evidence_only` says so -- but they are the top rungs of
        # the evidence ladder in the header, and without them that ladder is
        # silently truncated to the called set: on one hybrid-capture library it would read
        # a third of the true count at ">=1 EBV UMI", understating the upper bound
        # by 3x. They also let a reader choose their own bar rather than
        # inheriting ours.
        _already = {(r["sample"], r["barcode"]) for r in _primary_rows}
        for _k, _y in bcell_vec.items():
            if _k in _already:
                continue
            _n = int(_y.sum())
            if _n <= 0:
                continue
            _s, _bc = _k
            if _k in eber_candidates:
                # An untested B cell holding EBER below the floor. Not a call:
                # no fdr, no tier, and not a row of positive_cells.csv.
                _n_all = reported_molecules(
                    _s, sample_threshold.get(_s), _bc, _n)
                _n_lat = reported_latency_molecules(
                    _s, sample_threshold.get(_s), _bc, _y[TEST_IDX].sum())
                _primary_rows.append({
                    "cell_id": f"{_s}_{_bc}", "sample": _s, "barcode": _bc,
                    "call": "eber_candidate", "latency_program": "",
                    "why": _eber_candidate_why(
                        eber_candidates[_k], MIN_LATENCY_UMI,
                        n_off_panel=max(0, int(_n_all) - int(_n_lat))),
                    "n_ebv_umi": _n_all,
                    "n_latency_umi": _n_lat,
                    "n_latency_loci": _answer_loci(_k),
                    "fdr": "", "tier": "",
                })
                continue
            _why = "carries EBV molecules but did not reach a call"
            if _k in eber_screen_rejected:
                _why += "; " + _eber_rejected_why(eber_screen_rejected[_k])
            _primary_rows.append({
                "cell_id": f"{_s}_{_bc}", "sample": _s, "barcode": _bc,
                "call": "evidence_only", "latency_program": "",
                "why": _why,
                "n_ebv_umi": reported_molecules(
                    _s, sample_threshold.get(_s), _bc, _n),
                "n_latency_umi": "", "n_latency_loci": _answer_loci(_k),
                "fdr": "", "tier": "",
            })

        # Caveats travel WITH the number. Built by a tested helper rather than
        # inline: the inline version referenced `threshold_report` (singular,
        # undefined) and the try/except below swallowed the NameError, so the
        # answer file silently never appeared on a real run.
        from rebveal._primary_output import (caveats_from_threshold_reports,
                                             decoy_from_threshold_reports,
                                             dispersion_caveats, eber_caveats)
        # The FP target is a module constant here, not part of the threshold
        # report, so the clamp caveat can only name the target it missed if the
        # call site hands it over. Optional on the helper, so every other
        # caller keeps working unchanged.
        _caveats = caveats_from_threshold_reports(
            threshold_reports, fdr_target=CALIBRATION_FDR_TARGET)
        _caveats += eber_caveats(
            EBER_POLICY, EBER_POLICY_CHECK,
            libraries=CFG.get('eber_policy_check_libraries'))
        _caveats += dispersion_caveats(dispersion_source, pooled_disp.phi)
        _caveats += list(JOIN_CAVEATS)
        _caveats += [_attestation_line(_c.pickle, _c.attested)
                     for _c in READ_SUPPORT_CHECKS
                     if _c.source == _SOURCE_ATTESTED]
        # A sample with no EBV read at all is undetermined, and this file is
        # where that has to be said: the build's warning and `run`'s log line
        # do not travel with the answer.
        from rebveal._primary_output import zero_ebv_caveats
        from rebveal._zero_ebv import zero_ebv_libraries
        _caveats += zero_ebv_caveats(
            zero_ebv_libraries(CFG['pickles'][0]['path'])
            if CFG.get('pickles') else None,
            list(ALL_SAMPLES))
        # The non-B cells are this run's own decoy: known negatives, scored at
        # the same operating point. Passing their result stops the header
        # quoting an imported cohort constant as though it were this run's.
        _decoy = decoy_from_threshold_reports(threshold_reports)
        # The read floor and whether the ambient null was measured. Both are
        # stated at the top of the answer file and again in summary.json.
        from rebveal._run_provenance import (ambient_null_record,
                                             read_floor_record)
        read_floor = read_floor_record(
            int(CFG.get('min_reads_per_umi', 1) or 1), MIN_LATENCY_UMI,
            _pickle_read_support)
        ambient_null = ambient_null_record(
            list(ALL_SAMPLES), threshold_reports,
            {s: e.as_dict() for s, e in sample_disp.items()},
            glm_lat_source_by_sample,
            {s: sum(1 for k in nonbcell_vec if k[0] == s) for s in ALL_SAMPLES},
            {s: sum(1 for k in empty_vec if k[0] == s)
            + len(empty_zero_depth.get(s, ())) for s in ALL_SAMPLES})
        write_primary_output(
            os.path.join(OUTDIR, "ebv_positive_cells.csv"),
            _primary_rows, n_bcells=len(bcell_vec) or None, caveats=_caveats,
            decoy=_decoy, eber_tier=eber_tier,
            read_floor=read_floor, ambient_null=ambient_null,
            eber_policy={'policy': EBER_POLICY, 'source': EBER_POLICY_SOURCE,
                         'library_prep': CFG.get('library_prep')})
        print(f"  >>> ANSWER: {os.path.join(OUTDIR, 'ebv_positive_cells.csv')}")
    except Exception as _exc:                                    # noqa: BLE001
        # Never let the answer file's failure discard a completed run's
        # tiered outputs.
        print(f"  WARNING: could not write ebv_positive_cells.csv: {_exc}")

    # ============================================================================
    # STEP 11: LATENCY COMPOSITION TIER (sensitivity rescue)
    # ============================================================================
    # The T3 Poisson deviance decomposition above is under-powered in sparse
    # regimes where per-cell EBV UMI counts are 3-9. The composition tier is the
    # complementary rescue tier: it classifies cells on latency-program
    # coherence (≥1 or ≥2 distinct CLEAN latency genes + ≥3 UMIs) rather than
    # composition-deviance significance. See rebveal._latency_composition for
    # the full rationale including the EBNA2 polyproline chimera exclusion and
    # the low-complexity gene panel.
    print(f"\n{'='*80}")
    print(f"STEP 11: Latency composition tier {elapsed()}")
    print("=" * 80)

    from rebveal._latency_composition import (
        score_cohort as _lc_score_cohort,
        write_cell_csv as _lc_write_cells,
        write_sample_tsv as _lc_write_samples,
    )

    # Build celltype map from the caller's already-loaded bcell_vec + nonbcell_vec
    _lc_celltype = {}
    for _k in bcell_vec:
        _lc_celltype[_k] = "B_cell"
    for _k in nonbcell_vec:
        _lc_celltype[_k] = "non_B"

    # Task 4A: thread splice-scanner junction coordinates through so a lone-
    # EBNA1 cell can be corroborated by an out-of-GAr splice anchor (the
    # `junction_coords` gate `score_cell` already implements -- see
    # rebveal._latency_composition.score_cell). Built from the SAME
    # `splice_scanner_data` HAS_SPLICE_SCANNER already loaded above (from
    # `scanner_csv` / `CFG['splice_scanner_csv']`), keyed the same way
    # T1/T2/T3 look it up (`key_to_splice_cellkey`). Cells absent from
    # `splice_scanner_data` (no splice evidence, or no scanner CSV at all)
    # simply get no entry here -- `score_cohort` treats that as "no splice
    # evidence", same as before this tier existed.
    _lc_junction_coords = {}
    if HAS_SPLICE_SCANNER:
        for _k in list(bcell_vec.keys()) + list(nonbcell_vec.keys()):
            _sd = splice_scanner_data.get(key_to_splice_cellkey(_k))
            if _sd and _sd.get('junction_coords'):
                _lc_junction_coords[_k] = _sd['junction_coords']

    # Use the primary pickle path; most cohorts have a single pickle
    from pathlib import Path as _LCPath
    _lc_pkl_path = _LCPath(CFG['pickles'][0]['path'])
    print(f"  Pickle: {_lc_pkl_path.name}")
    n_lc_b_total = sum(1 for v in _lc_celltype.values() if v == "B_cell")
    n_lc_nb_total = sum(1 for v in _lc_celltype.values() if v == "non_B")
    print(f"  Input: {n_lc_b_total:,} B cells / {n_lc_nb_total:,} non-B cells")

    try:
        _lc_result = _lc_score_cohort(
            pickle_path=_lc_pkl_path,
            celltype_by_sample_bc=_lc_celltype,
            threshold=0.1,  # most permissive bin; composition tier doesn't need adaptive
            junction_coords_by_sample_bc=_lc_junction_coords,
        )
        _lc_high_B = [c for c in _lc_result.high_confidence_cells if c.celltype == "B_cell"]
        _lc_med_B = [c for c in _lc_result.medium_confidence_cells if c.celltype == "B_cell"]
        _lc_high_nB = [c for c in _lc_result.high_confidence_cells if c.celltype == "non_B"]
        _lc_med_nB = [c for c in _lc_result.medium_confidence_cells if c.celltype == "non_B"]

        print(f"  HIGH composition   (B): {len(_lc_high_B):>6,}    (non-B FP baseline: {len(_lc_high_nB):,})")
        print(f"  MEDIUM composition (B): {len(_lc_med_B):>6,}    (non-B FP baseline: {len(_lc_med_nB):,})")

        _lc_out_root = _LCPath(OUTDIR)
        _lc_write_cells(_lc_result.high_confidence_cells,
                        _lc_out_root / "latency_composition_high.csv")
        _lc_write_cells(_lc_result.medium_confidence_cells,
                        _lc_out_root / "latency_composition_medium.csv")
        _lc_write_samples(_lc_result.per_sample_stats,
                          _lc_out_root / "latency_composition_per_sample.tsv")
        print(f"  Wrote latency_composition_{{high,medium,per_sample}}.{{csv,tsv}}")
        _lc_ok = True
    except Exception as _lc_err:
        print(f"  WARNING: composition tier failed: {_lc_err}")
        _lc_high_B = _lc_med_B = _lc_high_nB = _lc_med_nB = []
        _lc_result = None
        _lc_ok = False

    # --- Provenance ---
    # A number in a figure has to be traceable to the run that produced it.
    # `summary.json` used to carry a hardcoded 'version': 'v10' that had no
    # relationship to __version__ and told a reader nothing about the code,
    # inputs, or configuration behind the file.
    def _reference_block(cfg, default_gtf):
        """Reference identity from the sidecar beside the pickle that made these counts.

        This field used to report `ebv_nc007605.gtf` and md5-fingerprint it for
        EVERY run regardless of which GTF built the pickle. That is worse than a
        missing field: it looks auditable and is wrong. Falls back to the old
        behaviour, clearly marked, when no sidecar exists (pre-sidecar pickles).
        """
        block = {'gtf': str(default_gtf) if default_gtf else None,
                 'source': 'module default (NO sidecar found; may not be the GTF that ran)'}
        try:
            from pathlib import Path as _Path
            from rebveal._build_pickle import sidecar_path
            pk = cfg['pickles'][0]['path'] if cfg.get('pickles') else None
            if not pk:
                return block
            sc = sidecar_path(_Path(pk))
            if not sc.exists():
                return block
            sd = json.loads(sc.read_text())
        except (OSError, ValueError, KeyError, IndexError, ImportError) as exc:
            block['sidecar_error'] = str(exc)
            return block
        return {
            'source': 'sidecar', 'build': sd.get('build'), 'gtf': sd.get('gtf'),
            'gtf_md5': sd.get('gtf_md5'), 'contigs': sd.get('contigs'),
            # The unit the pickle's read support was counted in. A sidecar
            # without the key was written before 1.18.0: alignments.
            'read_support_unit': sd.get('read_support_unit') or 'alignment',
            'lowcomplexity_bed': sd.get('lowcomplexity_bed'),
            'panel_latency_missing': sd.get('panel_latency_missing'),
            'panel_lytic_missing': sd.get('panel_lytic_missing'),
            'libraries': sd.get('libraries'),
        }

    try:
        from rebveal._build_pickle import DEFAULT_GTF as _DEFAULT_GTF
    except Exception:
        _DEFAULT_GTF = None
    _prov_inputs = {
        'pickle': CFG['pickles'][0]['path'] if CFG.get('pickles') else None,
        'ncount_csv': CFG.get('ncount_csv'),
        'metadata_csv': CFG.get('metadata_csv'),
        'splice_scanner_csv': CFG.get('splice_scanner_csv'),
        'splice_junction_csv': CFG.get('splice_junction_csv'),
        'splice_pergene_csv': CFG.get('splice_pergene_csv'),
        'vdj_csv': CFG.get('vdj_csv'),
        'config_yaml': args.config,
    }
    if CFG.get('pickles') and len(CFG['pickles']) > 1:
        for _i, _pc in enumerate(CFG['pickles'][1:], start=2):
            _prov_inputs[f'pickle_{_i}'] = _pc['path']
    # Built here as well as beside the answer file: that block sits in a
    # try/except, and a failure there must not cost summary.json these fields.
    from rebveal._run_provenance import (
        ambient_null_record as _ambient_null_record,
        read_floor_record as _read_floor_record)
    _read_floor = _read_floor_record(
        int(CFG.get('min_reads_per_umi', 1) or 1), MIN_LATENCY_UMI,
        _pickle_read_support)
    _ambient_null = _ambient_null_record(
        list(ALL_SAMPLES), threshold_reports,
        {s: e.as_dict() for s, e in sample_disp.items()},
        glm_lat_source_by_sample,
        {s: sum(1 for k in nonbcell_vec if k[0] == s) for s in ALL_SAMPLES},
        {s: sum(1 for k in empty_vec if k[0] == s)
            + len(empty_zero_depth.get(s, ())) for s in ALL_SAMPLES})
    provenance = build_provenance(
        resolved_config={
            'cohort': COHORT,
            'fdr_t3': FDR_CUTOFF_T3,
            'fdr_t4_comparison': FDR_CUTOFF_T4,
            'threshold_forced': FORCED_THRESHOLD,
            'sample_thresholds': sample_threshold,
            'threshold_options': THRESHOLD_OPTIONS,
            'calibration_fdr_target': CALIBRATION_FDR_TARGET,
            'eber_policy': EBER_POLICY,
            'latency_genes_requested': LATENCY_GENES_REQUESTED,
            'latency_genes_used': LATENCY_GENES,
            'lytic_genes': LYTIC_GENES,
            'min_latency_umi': MIN_LATENCY_UMI,
            'min_reads_per_umi': _read_floor['min_reads_per_umi'],
            'read_support_unit': _read_floor['read_support_unit'],
            'count_substrate': _read_floor['count_substrate'],
            'eber_candidates': EBER_CANDIDATES_ENABLED,
            _ATTEST_KEY: READ_SUPPORT_ATTESTED,
            'n_sim': N_SIM,
            'pred_bin_ratio': PRED_BIN_RATIO,
            'pred_lat_floor': PRED_LAT_FLOOR,
            'min_phi': MIN_PHI,
            'max_phi': MAX_PHI,
            'dispersion_method': DISPERSION_METHOD,
            'min_nonb_for_dispersion': MIN_NONB_FOR_DISPERSION,
            'min_expected_for_dispersion': MIN_EXPECTED_FOR_DISPERSION,
            'gof_alpha': GOF_ALPHA,
            'precision_filter': precision_report.to_dict()['config'],
            'splice_pval_cutoff': SPLICE_PVAL_CUTOFF,
            'nb_parameterisation': 'NB1 (Var = phi * mu; phi >= 1, phi == 1 is Poisson)',
        },
        seed=SEED,
        inputs=_prov_inputs,
        reference=_reference_block(CFG, _DEFAULT_GTF),
        extra={
            'glm_latency_source': glm_lat_source,
            'glm_latency_n_fit': glm_lat_n,
            'glm_latency_source_by_sample': glm_lat_source_by_sample,
            # Defect C3: whether phi was measured or assumed, and from what.
            # 'insufficient_data' means the T3 null is Poisson by assumption --
            # a reader has to be able to see that without rerunning anything.
            'dispersion': pooled_disp.as_dict(),
            'dispersion_source': dispersion_source,
            'dispersion_by_sample': {s: e.as_dict() for s, e in sample_disp.items()},
            'read_floor': _read_floor,
        },
    )

    # Summary JSON
    # Imported here, next to its only use, in the style of the primary-output
    # block above: `_primary_output` is the module that owns the threshold
    # report's reader helpers, so the shape is parsed in one place.
    from rebveal._primary_output import nonb_tested_from_threshold_reports
    summary = {
        'provenance': provenance,
        # 'version' is the CALLER ALGORITHM label and always has been -- it is
        # kept only so existing readers of summary.json do not break. The
        # package version is 'rebveal_version'; everything else lives in
        # 'provenance'.
        'version': 'v10',
        'rebveal_version': __version__,
        'cohort': COHORT,
        'seed': SEED,
        'eber_policy': EBER_POLICY,
        # 'default', 'config' or 'cli': whether anyone chose that policy.
        'eber_policy_source': EBER_POLICY_SOURCE,
        'eber_policy_check': EBER_POLICY_CHECK,
        'eber_genes_dropped': EBER_DROPPED,
        'glm_latency_source': glm_lat_source,
        'dispersion_source': dispersion_source,
        'fdr_t3': FDR_CUTOFF_T3,
        'fdr_t4_comparison': FDR_CUTOFF_T4,
        'n_b_cells': len(bcell_vec),
        'n_nonb_cells': len(nonbcell_vec),
        'n_empty_droplets': len(empty_vec),
        # Cells the metadata set aside (`exclude` TRUE). They are in no
        # denominator: not tested, not negatives, not ambient. 0 for any
        # metadata file without the column.
        'n_excluded_cells': len(excluded_set),
        'per_sample_excluded_cells': {
            s: sum(1 for k in excluded_set if k[0] == s) for s in ALL_SAMPLES},
        'n_calls': len(all_called),
        # B cells written as call=eber_candidate in ebv_positive_cells.csv.
        # Not calls: never tested, in no FDR family, not part of n_calls.
        'n_eber_candidates': len(eber_candidates),
        'eber_candidate_tier': eber_tier,
        # The unit of each count file's read support, and whether the build
        # recorded it or the user attested it (`source: attested`). An
        # attested unit was never measured.
        'read_support_unit': [_c.to_dict() for _c in READ_SUPPORT_CHECKS],
        'call_rate': len(all_called) / max(len(bcell_vec), 1),
        'n_t3_calls': len(t3_called),
        # STEP 5c. `applied: false` is not a failure -- it is how the filter
        # refuses to run on a reference that cannot support it (see `reason`).
        'precision_filter': precision_report.to_dict(),
        # Task 3.3: splice-certainty as a standalone tier, unioned with T3.
        'n_splice_certain_calls': len(splice_certain_calls),
        'n_splice_certain_only': n_splice_certain_only,
        'n_t4_comparison': len(t4_comparison),
        'n_splice_only': len(splice_only),
        'splice_t3_concordance': f"{n_splice_validated}/{n_splice_total}",
        'confidence_counts': dict(conf_counts),
        'latency_counts': dict(prog_counts),
        'per_sample_calls': {s: sum(1 for k in all_called if k[0] == s) for s in ALL_SAMPLES},
        'per_sample_b_cells': {s: sum(1 for k in bcell_vec if k[0] == s) for s in ALL_SAMPLES},
        't_cell_fp': tc_fp,
        'phi_mult_combined': phi_mult_combined,
        'phi_mult_enrich': phi_mult_enrich,
        'global_phi_lat': global_phi_lat,
        'global_phi_all': global_phi_all,
        'has_splice_scanner': HAS_SPLICE_SCANNER,
        'has_splice_pergene': HAS_SPLICE_PERGENE,
        'n_direct_splice_calls': len(direct_splice_calls),
        'n_bcr_rescued': len(rescued_cells),
        'is_paired': IS_PAIRED,
        'sample_thresholds': sample_threshold,
        'threshold_forced': FORCED_THRESHOLD is not None,
        # Threshold PROVENANCE. `threshold_forced: false` alone reads as
        # "adaptively calibrated", which is not the same thing as "calibration
        # succeeded" -- calibration can silently fail and fall back. The
        # threshold decides which cells are called, so how it was chosen must
        # survive into the output rather than only into stdout.
        'threshold_provenance': {
            s: (threshold_reports.get(s, {}) or {}).get(
                '_selection', {'how': 'forced' if FORCED_THRESHOLD is not None else 'unknown'})
            for s in sample_threshold
        },
        'threshold_calibrated': {
            s: bool((threshold_reports.get(s, {}) or {})
                    .get('_selection', {}).get('calibrated', False))
            for s in sample_threshold
        },
        # `threshold_calibrated: true` says a threshold was SELECTED. It does
        # not say a known-negative cell was tested or that the dispersion was
        # estimated. `ambient_null_measured` does: true only when at least 1
        # non-B cell was tested at the chosen threshold and the dispersion
        # came from data. `ambient_null` holds the counts each rested on.
        'ambient_null_measured': {
            s: bool(r['measured']) for s, r in _ambient_null.items()},
        'ambient_null': _ambient_null,
        # The floor a molecule had to clear, its unit, and the substrate.
        'read_floor': _read_floor,
        'calibration_fdr_target': CALIBRATION_FDR_TARGET,
        # How many of the non-B cells in the calibration denominator carried
        # enough viral signal to be TESTED. `threshold_calibrated: true` with a
        # 0 here means the false-positive test never fired on a negative, so
        # that sample's `n_fp = 0` BOUNDS its rate without measuring it. None
        # where the sample did not calibrate. `threshold_calibrated` alone
        # cannot tell those apart, which is why this is its own field.
        'calibration_nonb_tested': nonb_tested_from_threshold_reports(
            threshold_reports),
        # Depth / confound diagnostic (Lump 4 integration -- v1.0).
        # Per-sample median host nCount_RNA for B cells, plus disease-group
        # imbalance flag. rebveal does NOT automatically correct for depth -
        # per-cell classification is self-contained -- but cross-sample rate
        # comparisons should check for systematic depth differences that might
        # reflect either technical variation or biological activation (e.g.,
        # plasmablast expansion in SLE). If `depth_imbalance_flag` is True,
        # run an orthogonal housekeeping diagnostic before computing a
        # depth-adjusted rate model.
        # Barcodes the depth table never mentions. They enter the ambient GLM
        # at depth 0, so anything above 0 here biases the null low.
        'depth_missing_barcodes': int(depth_missing_n),
        'depth_missing_fraction': float(depth_missing_frac),
        'per_sample_median_b_ncount': {
            s: float(np.median([
                ncount[k] for k in bcell_vec if k[0] == s and k in ncount
            ]) if any(k[0] == s for k in bcell_vec) else 0)
            for s in ALL_SAMPLES
        },
        'per_sample_median_nb_ncount': {
            s: float(np.median([
                ncount[k] for k in nonbcell_vec if k[0] == s and k in ncount
            ]) if any(k[0] == s for k in nonbcell_vec) else 0)
            for s in ALL_SAMPLES
        },
        # Composition tier (Lump 1 integration -- v1.0)
        'composition_tier_ok': _lc_ok,
        'n_composition_high_B': len(_lc_high_B),
        'n_composition_medium_B': len(_lc_med_B),
        'n_composition_high_nB': len(_lc_high_nB),
        'n_composition_medium_nB': len(_lc_med_nB),
        'per_sample_composition': {
            s: {
                'b_high': stats.b_high,
                'b_medium_raw': stats.b_medium_raw,
                'nonb_high': stats.nonb_high,
                'nonb_medium': stats.nonb_medium,
                'expected_b_ambient': stats.expected_b_ambient,
                'b_medium_real': stats.b_medium_real,
                'total_real': stats.total_real,
                'per_10k_b_real': stats.per_10k_b_real,
                'fisher_p_b_vs_nb': stats.fisher_p_b_vs_nb,
                'fisher_odds_ratio': stats.fisher_odds_ratio,
            }
            for s, stats in (_lc_result.per_sample_stats.items() if _lc_result else [])
        } if _lc_ok else {},
        # Cohort-level calibration (Lump 2 -- empirical specificity on non-B cells)
        'composition_calibration': {
            'n_b_total': _lc_result.calibration.n_b_total,
            'n_nb_total': _lc_result.calibration.n_nb_total,
            'b_high': _lc_result.calibration.b_high,
            'b_medium': _lc_result.calibration.b_medium,
            'nb_high': _lc_result.calibration.nb_high,
            'nb_medium': _lc_result.calibration.nb_medium,
            'nb_high_rate': _lc_result.calibration.nb_high_rate,
            'nb_medium_rate': _lc_result.calibration.nb_medium_rate,
            'nb_any_rate': _lc_result.calibration.nb_any_rate,
            'nb_high_rate_ci95_upper': _lc_result.calibration.nb_high_rate_ci95,
            'nb_medium_rate_ci95_upper': _lc_result.calibration.nb_medium_rate_ci95,
            'cohort_fisher_p_one_sided': _lc_result.calibration.cohort_fisher_p,
            'cohort_fisher_or': _lc_result.calibration.cohort_fisher_or,
        } if (_lc_ok and _lc_result and _lc_result.calibration) else {},
    }

    # Compute depth-imbalance flag across samples
    _b_medians = [v for v in summary['per_sample_median_b_ncount'].values() if v > 0]
    if len(_b_medians) >= 2:
        _ratio = max(_b_medians) / min(_b_medians)
        summary['depth_imbalance_ratio_max_min'] = round(_ratio, 2)
        summary['depth_imbalance_flag'] = _ratio > 1.5
        if _ratio > 1.5:
            print(f"  WARNING: per-sample B-cell nCount differs by {_ratio:.2f}x across samples.")
            print(f"           If comparing rates across disease groups, check for housekeeping")
            print(f"           vs Ig/ISG enrichment before depth-correcting (see Methods).")
    else:
        summary['depth_imbalance_ratio_max_min'] = 1.0
        summary['depth_imbalance_flag'] = False

    json_path = os.path.join(OUTDIR, "summary.json")
    with open(json_path, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"  Summary: {json_path}")

    # Calibration plot
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    if keys_nonzero_lat:
        pvalue_histogram(axes[0], s1_pvals, color='steelblue')
        axes[0].axhline(len(keys_nonzero_lat) / PVALUE_HIST_BINS, color='red', linestyle='--', lw=1)
        axes[0].set_xlabel('P-value')
        axes[0].set_ylabel('Count')
        axes[0].set_title(f'T3 combined p-values ({COHORT}, n={len(keys_nonzero_lat):,})')
    if keys_t4:
        t4_pv = np.array([t4_results[k]['pval_t4'] for k in keys_t4])
        pvalue_histogram(axes[1], t4_pv, color='darkorange')
        axes[1].axhline(len(keys_t4) / PVALUE_HIST_BINS, color='red', linestyle='--', lw=1)
        axes[1].set_xlabel('P-value')
        axes[1].set_ylabel('Count')
        axes[1].set_title(f'T4 p-values ({COHORT}, n={len(keys_t4):,})')
    plt.suptitle(f'{COHORT.upper()} v10 calibration')
    plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR, 'v10_calibration.png'), dpi=150)
    plt.close()

    print(f"\n{'='*80}")
    print(f"rEBVeal COMPLETE {elapsed()}")
    print(f"  Total T3 calls: {len(all_called):,}")
    print(f"  T4 comparison hits: {len(t4_comparison):,}")
    print(f"  Splice-only: {len(splice_only):,}")
    print(f"  Splice-T3 concordance: {n_splice_validated}/{n_splice_total}")
    print(f"  `confidence` column of positive_cells.csv (evidence strength "
          f"among the called cells): high={conf_counts.get('high',0)}, "
          f"medium={conf_counts.get('medium',0)}")
    print(f"  T cell FP: {tc_fp}")
    print("=" * 80)


if __name__ == "__main__":
    sys.exit(main() or 0)
