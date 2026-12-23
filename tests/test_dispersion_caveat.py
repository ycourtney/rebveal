"""A run that ASSUMED its null must say so on the answer file.

When too few negatives carry EBV signal, `estimate_dispersion` falls back to
`phi = MIN_PHI = 1.0` -- a Poisson null -- and records
`dispersion_source: 'insufficient_data'`. The caller prints a warning, but the
p-values then reach `positive_cells.csv` looking like measured ones. With
`pred_lat` at its 1e-6 floor the arithmetic reaches p = 1e-108, which states
the consequence of an assumption to 108 significant figures.

It differs between runs, which is the sharper problem: one EBER-enriched
cohort fell back to phi = 1.0 in every sample, while another cohort estimated
a phi multiplier around 299. Those p-values are not on the same footing.
"""
from pathlib import Path

import pytest

from rebveal._primary_output import dispersion_caveats, write_primary_output


def test_assumed_null_produces_a_caveat():
    c = dispersion_caveats("insufficient_data", 1.0)
    assert len(c) == 1
    assert "ASSUMED a Poisson background" in c[0]
    assert "every p-value and FDR below is too small" in c[0]


def test_the_forced_phi_is_named():
    assert "phi set to 1" in dispersion_caveats("insufficient_data", 1.0)[0]


def test_phi_may_be_omitted():
    c = dispersion_caveats("insufficient_data")
    assert len(c) == 1 and "phi forced" not in c[0]


@pytest.mark.parametrize("src", ["non_b_cells", "b_cells_trimmed", "pooled"])
def test_a_measured_dispersion_adds_no_caveat(src):
    assert dispersion_caveats(src, 3.4) == []


def test_it_warns_against_cross_run_comparison():
    """The cohort-to-cohort mismatch is the reason this exists."""
    c = dispersion_caveats("insufficient_data", 1.0)[0]
    assert "Do not compare" in c and "measured its own dispersion" in c


def test_the_number_itself_is_not_rewritten(tmp_path):
    """Silently shrinking a p-value would be its own kind of lie."""
    rows = [{"cell_id": "S_bc1", "sample": "S", "barcode": "bc1", "call": "high",
             "n_ebv_umi": 12, "n_latency_umi": 12, "fdr": "3.9e-118"}]
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(p, rows, n_bcells=20000,
                         caveats=dispersion_caveats("insufficient_data", 1.0))
    text = p.read_text()
    assert "3.9e-118" in text                      # untouched
    assert "# CAVEAT: overdispersion could NOT be measured" in text


def test_caveat_lands_on_the_answer_file(tmp_path):
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(p, [], n_bcells=1000,
                         caveats=dispersion_caveats("insufficient_data", 1.0))
    assert "ASSUMED a Poisson background" in p.read_text()
