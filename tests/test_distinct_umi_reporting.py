"""Reported molecule counts must be molecules, not (gene, UMI) pairs.

`load_pickle` collapses each gene independently, so summing its per-gene vector
counts pairs. Where two annotated features overlap -- `EBV_DEL_region`/`LF2`,
`BALF4`/`A73` -- one molecule is assigned to both and counted twice. Measured
on one cohort: a library reports 30 gene-UMI pairs for 23 distinct UMIs,
another 168 for 159.

This is a REPORTING correction. The per-gene vectors the ambient GLM and the
deviance tests consume are deliberately untouched -- the model is fitted on
gene-level counts, and changing them would move every call.
"""
import pickle

import pytest

from rebveal._call_internal import DISTINCT_UMI, reported_molecules
from rebveal._pickle_compat import distinct_umi_counts, load_pickle


@pytest.fixture
def overlapping_pickle(tmp_path):
    """One cell, one molecule, landing on a real overlapping gene pair."""
    raw = {
        "S1": {
            0.5: {
                "CELL_OVERLAP": {
                    # the same UMI on both features of a real overlap
                    "EBV_DEL_region": {"UMI_AAA": 4},
                    "LF2":            {"UMI_AAA": 4},
                },
                "CELL_DISTINCT": {
                    "EBNA1": {"UMI_BBB": 3},
                    "LMP2A": {"UMI_CCC": 5},
                },
                "CELL_MIXED": {
                    "BALF4": {"UMI_DDD": 2, "UMI_EEE": 2},
                    "A73":   {"UMI_DDD": 2},          # DDD double-assigned
                },
                "CELL_SINGLETON": {
                    "EBNA1": {"UMI_FFF": 1},          # 1 read only
                },
            }
        }
    }
    p = tmp_path / "rebveal_cell_genes.pkl"
    p.write_bytes(pickle.dumps(raw))
    return p


def test_the_pair_sum_really_does_double_count(overlapping_pickle):
    """Establish the bug exists before asserting the fix removes it."""
    collapsed = load_pickle(overlapping_pickle)["S1"][0.5]
    assert sum(collapsed["CELL_OVERLAP"].values()) == 2   # 2 pairs...
    assert sum(collapsed["CELL_MIXED"].values()) == 3     # ...3 pairs


def test_distinct_counts_one_molecule_once(overlapping_pickle):
    d = distinct_umi_counts(overlapping_pickle)["S1"][0.5]
    assert d["CELL_OVERLAP"] == 1     # not 2
    assert d["CELL_MIXED"] == 2       # not 3
    assert d["CELL_DISTINCT"] == 2    # unaffected


def test_non_overlapping_cells_are_untouched(overlapping_pickle):
    """The fix must not quietly shrink cells that were already correct."""
    collapsed = load_pickle(overlapping_pickle)["S1"][0.5]
    d = distinct_umi_counts(overlapping_pickle)["S1"][0.5]
    assert d["CELL_DISTINCT"] == sum(collapsed["CELL_DISTINCT"].values())


def test_min_reads_is_honoured_the_same_way(overlapping_pickle):
    assert distinct_umi_counts(overlapping_pickle, min_reads=1)["S1"][0.5] \
        .get("CELL_SINGLETON") == 1
    assert "CELL_SINGLETON" not in distinct_umi_counts(
        overlapping_pickle, min_reads=2)["S1"][0.5]


def test_min_reads_below_one_raises(overlapping_pickle):
    with pytest.raises(ValueError, match="min_reads"):
        distinct_umi_counts(overlapping_pickle, min_reads=0)


def test_reported_molecules_prefers_the_distinct_map():
    DISTINCT_UMI.clear()
    DISTINCT_UMI[("S1", 0.5, "bc1")] = 7
    try:
        assert reported_molecules("S1", 0.5, "bc1", 99) == 7
    finally:
        DISTINCT_UMI.clear()


def test_reported_molecules_falls_back_to_the_historical_number():
    """Missing map must give the old (inflated) count, never a wrong smaller one."""
    DISTINCT_UMI.clear()
    assert reported_molecules("S1", 0.5, "absent", 12) == 12


def test_reported_molecules_is_a_dict_lookup_not_a_scan():
    """Guard against the O(N^2)-by-accident shape that cost 57.6h elsewhere."""
    DISTINCT_UMI.clear()
    for i in range(50_000):
        DISTINCT_UMI[("S1", 0.5, f"bc{i}")] = 1
    try:
        import time
        t0 = time.perf_counter()
        for i in range(0, 50_000, 500):
            reported_molecules("S1", 0.5, f"bc{i}", 0)
            reported_molecules("S1", 0.5, "missing", 0)
        assert time.perf_counter() - t0 < 0.5
    finally:
        DISTINCT_UMI.clear()
