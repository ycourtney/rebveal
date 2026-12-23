"""The strand-purity probe must filter to its contigs BEFORE the O(N^2) scan.

`unambiguous_strand_intervals` is quadratic. `_probe_strand_purity` used to
apply the contig filter to its OUTPUT, so a combined host+EBV GTF put all
1,305,499 exons through the scan to produce ~145 EBV intervals -- 57.6 hours
per sample, measured, which silently exceeded a 48 h walltime and killed three
jobs with no output.

Filtering first is only safe if it cannot change the answer. It can't: the
clash test requires `other[3] == contig`, so intervals on different contigs
never interact. These tests pin that equivalence rather than the speedup,
because the equivalence is what makes the fix legitimate.
"""
import random

import pytest

from rebveal._build_pickle import unambiguous_strand_intervals


def _filter_after(intervals, contig_set):
    """The pre-1.16.0 order: scan everything, then filter."""
    return [iv for iv in unambiguous_strand_intervals(intervals)
            if iv[3] in contig_set]


def _filter_before(intervals, contig_set):
    """The 1.16.0 order: filter, then scan."""
    return unambiguous_strand_intervals(
        [iv for iv in intervals if len(iv) >= 5 and iv[3] in contig_set])


def test_cross_contig_intervals_never_clash():
    """An antisense overlap on another contig must not mask an EBV interval.

    Same coordinates, opposite strands, different contigs. If contig identity
    were ignored, the EBV interval would be dropped as clashing.
    """
    intervals = [
        (100, 200, "EBNA1", "V01555.2", "+"),
        (100, 200, "HOSTGENE", "chr1", "-"),
    ]
    kept = unambiguous_strand_intervals(intervals)
    assert (100, 200, "EBNA1", "V01555.2", "+") in kept


def test_same_contig_antisense_overlap_still_clashes():
    """The filter must not become a way to smuggle a genuine clash through."""
    intervals = [
        (100, 200, "BART", "V01555.2", "+"),
        (150, 250, "BALF", "V01555.2", "-"),
    ]
    assert unambiguous_strand_intervals(intervals) == []


def test_filter_before_equals_filter_after_on_a_handmade_case():
    intervals = [
        (100, 200, "EBNA1", "V01555.2", "+"),
        (150, 250, "EBNA2", "V01555.2", "+"),     # same strand: no clash
        (300, 400, "BART", "V01555.2", "+"),
        (350, 450, "BALF", "V01555.2", "-"),      # clashes with BART
        (100, 200, "HOST_A", "chr1", "-"),        # decoy on another contig
        (300, 400, "HOST_B", "chr7", "-"),        # decoy on another contig
    ]
    cs = frozenset({"V01555.2"})
    assert _filter_before(intervals, cs) == _filter_after(intervals, cs)
    # and the answer is the one biology expects
    assert [iv[2] for iv in _filter_before(intervals, cs)] == ["EBNA1", "EBNA2"]


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_filter_before_equals_filter_after_randomised(seed):
    """Randomised equivalence across many contigs, strands and overlaps."""
    rng = random.Random(seed)
    contigs = ["V01555.2", "EBV_DEL", "chr1", "chr2", "chr17"]
    intervals = []
    for i in range(400):
        start = rng.randrange(0, 5_000)
        intervals.append((
            start,
            start + rng.randrange(1, 400),
            f"g{i}",
            rng.choice(contigs),
            rng.choice("+-"),
        ))
    for cs in (frozenset({"V01555.2"}),
               frozenset({"V01555.2", "EBV_DEL"}),
               frozenset({"chr1"})):
        assert _filter_before(intervals, cs) == _filter_after(intervals, cs), cs


def test_short_intervals_are_dropped_the_same_way_by_both_orders():
    """`len(iv) >= 5` in the pre-filter must match the function's own check."""
    intervals = [
        (100, 200, "EBNA1", "V01555.2", "+"),
        (100, 200, "TRUNCATED", "V01555.2"),       # 4-tuple, no strand
    ]
    cs = frozenset({"V01555.2"})
    assert _filter_before(intervals, cs) == _filter_after(intervals, cs)


def test_probe_passes_an_already_filtered_list_to_the_quadratic_scan(monkeypatch):
    """Pin the ORDER, not just the equivalence.

    The equivalence tests above justify the fix but would still pass if someone
    restored the filter-after order, since both orders give the same answer --
    the whole problem was that the wrong one took 57.6 hours to give it. This
    test fails if the scan is ever handed the unfiltered annotation again.
    """
    import rebveal._build_pickle as bp

    seen = {}
    real = bp.unambiguous_strand_intervals

    def spy(intervals):
        seen["n"] = len(intervals)
        seen["contigs"] = {iv[3] for iv in intervals if len(iv) >= 4}
        return real(intervals)

    monkeypatch.setattr(bp, "unambiguous_strand_intervals", spy)

    intervals = [(100, 200, "EBNA1", "V01555.2", "+")]
    intervals += [(i * 10, i * 10 + 50, f"h{i}", "chr1", "-") for i in range(5_000)]

    # No BAM: the probe returns (0.0, 0) early, but only AFTER the scan it is
    # meant to have narrowed -- which is exactly the call we are inspecting.
    bp._probe_strand_purity("/nonexistent.bam", intervals,
                            frozenset({"V01555.2"}))

    assert seen["contigs"] == {"V01555.2"}, (
        f"the quadratic scan received contigs {seen['contigs']}; it must only "
        "ever see the contigs asked for")
    assert seen["n"] == 1, (
        f"the quadratic scan received {seen['n']} intervals out of "
        f"{len(intervals)}; the contig filter must run BEFORE it")
