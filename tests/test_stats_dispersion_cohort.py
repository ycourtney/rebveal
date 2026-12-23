"""Defect C3, measured where it hurts: a clean cohort with planted positives.

The dispersion estimator's failure mode was backwards in ambient level, so the
cohorts it hurt most were the CLEAN ones -- the cohorts this tool exists to
report zeros on. This file runs the whole caller on a synthetic clean cohort
(ambient 0.09 latency UMIs per cell) carrying 12 unambiguously infected cells,
and requires that they come back.

Measured before the fix, same fixture: phi saturated at MAX_PHI = 10 and the
caller recovered **0 of 12**. A planted cell carrying 21 latency UMIs against
an ambient of 0.09 got p_enrich = 0.029.

Also here: the type-I error re-measurement. Fixing the estimator must not
loosen the null that C2's fix tightened.
"""
from __future__ import annotations

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import rebveal
from rebveal._call_internal import (
    MIN_LATENCY_UMI,
    estimate_dispersion,
    simulate_null_batch,
)

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

AMBIENT = 0.09
N_PLANTED = 12
PLANTED_UMIS = 21
# Large enough that ~75 B cells land on obs_lat == 2 exactly. That matters:
# the OLD estimator needed 50 such cells before it would compute anything, and
# below 20 it returned phi = 1.0 silently -- which is accidentally CORRECT on a
# Poisson ambient. A small fixture would therefore pass against the defect and
# prove nothing. At this size the old code takes its real path and saturates at
# MAX_PHI = 10 (verified: 0/12 recovered, see the module docstring).
N_B = 20_000
N_NONB = 5_000
LATENCY_GENES = ["EBNA1", "LMP1", "LMP2A", "EBNA-LP_exon", "EBNA3B", "EBNA3C",
                 "BYRF1_EBNA2", "LMP2B"]


# --------------------------------------------------------------------------
# fixture
# --------------------------------------------------------------------------
def _sprinkle(rng, n_umis, prefix):
    """n_umis ambient UMIs spread over the latency panel, one read each."""
    out = {}
    for i in range(int(n_umis)):
        g = LATENCY_GENES[rng.integers(len(LATENCY_GENES))]
        out.setdefault(g, {})[f"{prefix}{i}"] = 1
    return out


def _clean_cohort(out_dir: Path, seed=20260804, ambient=AMBIENT, phi_true=1.0,
                  n_b=N_B, n_nonb=N_NONB) -> tuple[Path, list[str]]:
    """One sample: N_B B cells at ambient AMBIENT, N_NONB non-B cells, 12 plants.

    The non-B cells are drawn from the SAME ambient process as the B cells, so
    they are honest negatives for both the C1 GLM and the C3 dispersion fit.
    The ambient is Poisson, so the correct phi here is 1 and any estimator that
    returns 10 is not reading the data.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    b_bcs = [f"B{i:05d}" for i in range(n_b)]
    nb_bcs = [f"N{i:05d}" for i in range(n_nonb)]
    planted = b_bcs[:N_PLANTED]

    depths = {}
    inner = {}
    for bc in b_bcs + nb_bcs:
        depths[bc] = int(rng.lognormal(8.3, 0.45))
        mu = ambient * depths[bc] / np.exp(8.3)
        n_umis = (rng.poisson(mu) if phi_true <= 1.0 + 1e-9
                  else rng.poisson(rng.gamma(mu / (phi_true - 1.0), phi_true - 1.0)))
        inner[bc] = _sprinkle(rng, n_umis, f"a{bc}")

    # 12 unambiguous positives: a Latency III profile at ~230x ambient
    for bc in planted:
        prof = {}
        for i in range(PLANTED_UMIS):
            g = LATENCY_GENES[i % 4]          # concentrated, not soup-shaped
            prof.setdefault(g, {})[f"p{bc}{i}"] = 3
        inner[bc] = prof

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)

    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        for bc in b_bcs + nb_bcs:
            w.writerow([f"S1_{bc}", depths[bc]])

    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for bc in b_bcs:
            w.writerow([f"S1_{bc}", "TRUE"])
        for bc in nb_bcs:
            w.writerow([f"S1_{bc}", "FALSE"])

    (out_dir / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n'
        f'latency_genes: [{", ".join(LATENCY_GENES)}]\nlytic_genes: [BZLF1]\n')
    return out_dir / "config.yaml", planted


@pytest.fixture(scope="module")
def clean_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("c3_clean")
    cfg, planted = _clean_cohort(out)
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                        "--threshold", "0.1"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-4000:]
    called = set()
    with open(out / "positive_cells.csv") as f:
        for row in csv.DictReader(f):
            called.add(row["barcode"])
    summary = json.loads((out / "summary.json").read_text())
    return summary, called, set(planted), r.stdout


# --------------------------------------------------------------------------
# the acceptance test
# --------------------------------------------------------------------------
def test_phi_is_not_saturated_on_a_clean_cohort(clean_run):
    """The ambient here is Poisson by construction. phi must say so.

    Before the fix this cohort produced phi = 10 (MAX_PHI) purely because its
    ambient was low.
    """
    summary, _, _, _ = clean_run
    phi = summary["global_phi_lat"]
    assert phi < 2.0, (
        f"phi = {phi:.2f} on a cohort whose ambient is exactly Poisson")
    assert summary["dispersion_source"] == "non_b_cells"


def test_planted_positives_are_recovered(clean_run):
    """0 of 12 before. Require most of them back.

    Each plant carries 21 latency UMIs concentrated on 4 of 8 panel genes,
    against an ambient of 0.09. If the caller cannot see these it cannot see
    anything, and no cohort zero it reports means anything.
    """
    _, called, planted, stdout = clean_run
    hits = len(called & planted)
    assert hits >= 10, (
        f"recovered {hits}/{N_PLANTED} planted positives\n"
        f"{stdout[-3000:]}")


def test_the_clean_cohort_is_not_swamped_with_false_positives(clean_run):
    """Sensitivity that comes from calling everything is not sensitivity."""
    _, called, planted, _ = clean_run
    false_pos = called - planted
    assert len(false_pos) <= 0.002 * N_B, (
        f"{len(false_pos)} false positives among {N_B:,} B cells")


def test_summary_records_how_phi_was_obtained(clean_run):
    """C3's audit trail. 'measured' and 'assumed' must be distinguishable."""
    summary, _, _, _ = clean_run
    d = summary["provenance"]["dispersion"]
    assert d["ok"] is True
    assert d["source"] == "non_b_cells"
    assert d["method"] == "nb1_mle"
    assert d["n_cells"] == N_NONB
    assert d["expected_total"] > 0
    assert summary["provenance"]["dispersion_by_sample"]["S1"]["source"] == "non_b_cells"
    cfg = summary["provenance"]["resolved_config"]
    assert cfg["dispersion_method"] == "mle"
    assert cfg["min_nonb_for_dispersion"] >= 1


# --------------------------------------------------------------------------
# no-negatives cohort: say "assumed", do not pretend
# --------------------------------------------------------------------------
@pytest.fixture(scope="module")
def bcell_only_run(tmp_path_factory):
    """Same cohort with every cell labelled a B cell -- no negatives at all."""
    out = tmp_path_factory.mktemp("c3_bonly")
    cfg, planted = _clean_cohort(out)
    meta = out / "rebveal_metadata.csv"
    rows = list(csv.reader(meta.open()))
    with meta.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(rows[0])
        for r in rows[1:]:
            w.writerow([r[0], "TRUE"])
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                        "--threshold", "0.1"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-4000:]
    return json.loads((out / "summary.json").read_text()), r.stdout


def test_no_negatives_is_reported_not_hidden(bcell_only_run):
    """With no true negatives the source must not claim 'non_b_cells'."""
    summary, _ = bcell_only_run
    src = summary["dispersion_source"]
    assert src in ("b_cells_trimmed", "insufficient_data"), src
    assert summary["provenance"]["dispersion"]["source"] == src


# --------------------------------------------------------------------------
# C4: is the empirical phi_mult calibration still doing anything?
# --------------------------------------------------------------------------
@pytest.fixture(scope="module")
def calibratable_runs(tmp_path_factory):
    """High-ambient cohorts -- the only regime where CAN_CALIBRATE is True.

    Confident nulls need `obs_lat < 1.5 * pred_lat` with `obs_lat >= 2`, so
    they only exist above pred_lat ~ 1.33. A clean cohort has none, which is
    C4's other documented problem: on the cohorts the tool is most needed for,
    the advertised calibration never ran at all.
    """
    results = {}
    for ambient, phi_true in ((2.0, 1.0), (5.0, 3.0)):
        out = tmp_path_factory.mktemp(f"c4_{ambient}_{phi_true}")
        cfg, planted = _clean_cohort(out, ambient=ambient, phi_true=phi_true,
                                     seed=7)
        r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                            "--threshold", "0.1"], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[-4000:]
        results[(ambient, phi_true)] = (
            json.loads((out / "summary.json").read_text()), r.stdout)
    return results


@pytest.mark.parametrize("ambient,phi_true", [(2.0, 1.0), (5.0, 3.0)])
def test_phi_mult_calibration_is_now_a_noop(calibratable_runs, ambient, phi_true):
    """C4 corrects nothing once C1/C2/C3 are fixed. Pinned so a regression shows.

    Measured (see the CALIB_FOLD_MAX note in _call_internal.py): inflation at
    phi_mult = 1.0 is 0.00-0.26x across ambient 2-5 and phi_true 1-3, so the
    binary search short-circuits and phi_mult comes out exactly 1.000. If this
    test ever fails, the calibration has started doing something again and
    something upstream has broken -- read the number, do not retune it.
    """
    summary, stdout = calibratable_runs[(ambient, phi_true)]
    assert "Confident nulls" in stdout and "CAN_CALIBRATE" not in stdout
    n_conf = int([ln for ln in stdout.splitlines() if "Confident nulls" in ln][0]
                 .split(":")[-1].strip().replace(",", ""))
    assert n_conf >= 50, "fixture is not in the calibratable regime"
    assert summary["phi_mult_combined"] == pytest.approx(1.0, abs=1e-6)
    assert summary["phi_mult_enrich"] == pytest.approx(1.0, abs=1e-6)


@pytest.mark.parametrize("ambient,phi_true", [(2.0, 1.0), (5.0, 3.0)])
def test_dispersion_is_recovered_at_high_ambient_too(calibratable_runs, ambient,
                                                     phi_true):
    """The old estimator returned ~1.0 at every ambient above 1. This must not."""
    summary, _ = calibratable_runs[(ambient, phi_true)]
    assert summary["global_phi_lat"] == pytest.approx(phi_true, rel=0.25), (
        f"phi_true={phi_true} at ambient {ambient} recovered as "
        f"{summary['global_phi_lat']:.2f}")


# --------------------------------------------------------------------------
# type-I error must not regress (C2's gain, re-measured under a real phi)
# --------------------------------------------------------------------------
ALPHA = 0.01
N_GENES = 8


def _type_i_rate(pred_lat, phi_true, seed, n_cells=200_000, n_sim=50_000):
    """Draw true nulls at `phi_true`, ESTIMATE phi from negatives, then test.

    This is the honest end-to-end version of the C2 harness: the phi used to
    build the null is the one the caller would have estimated, not the one the
    simulation was generated at.
    """
    rng = np.random.default_rng(seed)
    p = np.ones(N_GENES) / N_GENES
    lam = pred_lat * p

    def _draw(n):
        if phi_true <= 1.0 + 1e-6:
            return rng.poisson(lam, size=(n, N_GENES))
        G = rng.gamma(lam / (phi_true - 1.0), phi_true - 1.0, size=(n, N_GENES))
        return rng.poisson(G)

    # the "non-B cells" the estimator sees: full range, unconditioned
    neg = _draw(60_000).sum(axis=1).astype(float)
    est = estimate_dispersion(neg, np.full(len(neg), pred_lat))
    phi_hat = est.phi

    Y = _draw(n_cells)
    Y = Y[Y.sum(axis=1) >= MIN_LATENCY_UMI].astype(float)
    assert len(Y) > 500, "fixture must select enough cells to estimate a rate"

    np.random.seed(seed)
    null = simulate_null_batch(lam, n_sim, N_GENES, phi=phi_hat,
                               min_total=MIN_LATENCY_UMI)
    lam_s = np.maximum(lam, 1e-10)
    dev = np.maximum(
        np.where(Y > 0,
                 2 * (Y * np.log(np.maximum(Y, 1e-300) / lam_s) - (Y - lam_s)),
                 2 * lam_s), 0.0).sum(axis=1)
    rank = np.searchsorted(null, dev, side='left')
    pvals = np.maximum(1.0 - rank / len(null), 0.5 / len(null))
    return float(np.mean(pvals < ALPHA)) / ALPHA, phi_hat


@pytest.mark.parametrize("pred_lat", [0.1, 0.3, 1.0, 5.0])
def test_type_i_error_does_not_regress_with_an_estimated_phi(pred_lat):
    """<= nominal at every ambient level, using the ESTIMATED phi.

    The whole risk of this fix is that a smaller phi means a lighter null means
    more false positives. Measured here at a truly Poisson ambient, where the
    old estimator's phi was 10 and this one's is ~1 -- the case with the most
    to lose.
    """
    ratio, phi_hat = _type_i_rate(pred_lat, 1.0, seed=11)
    assert ratio <= 1.3, (
        f"type-I {ratio:.2f}x nominal at pred_lat={pred_lat}, phi_hat={phi_hat:.2f}")


@pytest.mark.parametrize("pred_lat", [0.3, 1.0])
def test_type_i_error_holds_when_the_ambient_really_is_overdispersed(pred_lat):
    """Same, at phi_true = 3. The estimator has to find the dispersion.

    If it under-estimated phi here the null would be too light and this would
    blow up -- which is the failure the old estimator would have produced at
    high ambient, where it returned 1.0 regardless.
    """
    ratio, phi_hat = _type_i_rate(pred_lat, 3.0, seed=13)
    assert phi_hat > 2.0, f"missed the overdispersion: phi_hat={phi_hat:.2f}"
    assert ratio <= 1.3, (
        f"type-I {ratio:.2f}x nominal at pred_lat={pred_lat}, phi_true=3, "
        f"phi_hat={phi_hat:.2f}")
