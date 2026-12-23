"""Read support must be available to the caller, and its absence must be loud.

THE DEFECT
----------
The v2 pickle stores `{gene: {umi: read_count}}`. `_pickle_compat.load_pickle`
collapsed that with `len(umi_counts)`, counting every UMI regardless of how many
reads supported it -- so the caller never applied the >=2-read/molecule rule that
project standing orders require ("at 99.4% saturation singletons are UMI error;
that is what eliminated one library's calls, 100% singleton").

MEASURED on the Raji ground-truth fixture:

    >=1 read  : 1,149 molecules, 212 EBV+ cells   <- what rebveal did
    >=2 reads :   834 molecules, 197 EBV+ cells
    >=3 reads :   282 molecules, 115 EBV+ cells

27.4% of Raji's molecules are singletons. On a 100%-infected line the filter
costs 7% of calls; at a patient prevalence of 1-30/10K, where ambient singletons
dominate the numerator, the proportional effect is far larger. That is the whole
reason the rule exists.

DEFAULT IS UNCHANGED ON PURPOSE. Flipping it would move every number rebveal has
produced with nothing to signal it, so the threshold is a parameter and the
default preserves existing behaviour. What changes is that the choice is now
explicit and recorded instead of silent.
"""

from __future__ import annotations

import pickle

import pytest

from rebveal._pickle_compat import load_pickle


def _v2_pickle(tmp_path):
    """One cell, one gene, three UMIs with read support 1, 2 and 5."""
    raw = {"S1": {0.1: {"BC1": {"EBNA1": {"UMI_A": 1, "UMI_B": 2, "UMI_C": 5}}}}}
    p = tmp_path / "counts.pkl"
    with p.open("wb") as fh:
        pickle.dump(raw, fh)
    return p


class TestReadSupportThreshold:
    def test_default_counts_every_umi_preserving_historic_behaviour(self, tmp_path):
        got = load_pickle(_v2_pickle(tmp_path))
        assert got["S1"][0.1]["BC1"]["EBNA1"] == 3

    def test_min_reads_two_drops_the_singleton(self, tmp_path):
        got = load_pickle(_v2_pickle(tmp_path), min_reads=2)
        assert got["S1"][0.1]["BC1"]["EBNA1"] == 2

    def test_min_reads_three_keeps_only_the_deepest(self, tmp_path):
        got = load_pickle(_v2_pickle(tmp_path), min_reads=3)
        assert got["S1"][0.1]["BC1"]["EBNA1"] == 1

    def test_a_gene_left_with_no_molecules_is_dropped_entirely(self, tmp_path):
        got = load_pickle(_v2_pickle(tmp_path), min_reads=99)
        assert "BC1" not in got["S1"][0.1]

    def test_threshold_below_one_is_rejected(self, tmp_path):
        with pytest.raises(ValueError):
            load_pickle(_v2_pickle(tmp_path), min_reads=0)
