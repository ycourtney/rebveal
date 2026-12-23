"""Rescue the real cells CellRanger drops, without readmitting ambient.

The case this exists for: one barcode in an EBER-enriched library carries 21
pooled EBV molecules with 16,003 GEX UMI, 3,665 genes and clean B markers, and was excluded
as an Antibody Capture aggregate (118,411 ADT UMI). A CSP artefact removed a real
EBV+ B cell and then used it as ambient reference against the survivors.
"""
import pytest

from rebveal._cell_rescue import RescueThresholds, judge_barcode, rescue


def _counts(**kw):
    return kw


def test_the_adt_aggregate_cell_is_rescued():
    """Counts shaped like the barcode this module exists for."""
    v = judge_barcode("ACGTACGTACGTACGT",
                      _counts(MS4A1=19, CD79A=29, CD79B=11, CD19=5, IGHM=11, IGHD=5),
                      gex_umi=16003, n_genes=3665)
    assert v.rescued is True
    assert v.b_marker_umi == 80 and v.not_b_umi == 0
    assert "real B cell" in v.reason


@pytest.mark.parametrize("umi,genes", [(2, 2), (30, 26), (62, 55)])
def test_the_ambient_droplets_from_the_same_audit_stay_out(umi, genes):
    v = judge_barcode("amb", _counts(MS4A1=1), gex_umi=umi, n_genes=genes)
    assert v.rescued is False
    assert "gex_umi" in v.reason or "n_genes" in v.reason


def test_a_doublet_is_refused_however_deep():
    v = judge_barcode("dbl", _counts(MS4A1=40, CD79A=30, CD3E=25),
                      gex_umi=20000, n_genes=4000)
    assert v.rescued is False
    assert "doublet" in v.reason


def test_a_deep_non_b_cell_is_refused():
    v = judge_barcode("tcell", _counts(CD3E=0, MS4A1=0),
                      gex_umi=20000, n_genes=4000)
    assert v.rescued is False
    assert "no B-cell markers" in v.reason


def test_the_marginal_lcb5_barcode_stays_out():
    """624 UMI / 474 genes -- below the floor on both counts, correctly."""
    v = judge_barcode("ATCCAACCAAGGACAC", _counts(MS4A1=2),
                      gex_umi=624, n_genes=474)
    assert v.rescued is False


def test_thresholds_sit_far_above_the_ambient_cloud():
    """Guard against anyone quietly loosening these toward the noise."""
    t = RescueThresholds()
    assert t.min_gex_umi >= 1000 and t.min_genes >= 500
    assert t.max_not_b_umi == 0


def test_rescue_reports_a_verdict_for_every_candidate():
    out = rescue(["a", "b"], lambda bc: ({"MS4A1": 5}, 16000, 3000) if bc == "a" else None)
    assert out["a"].rescued is True
    assert out["b"].rescued is False and "not in raw matrix" in out["b"].reason
