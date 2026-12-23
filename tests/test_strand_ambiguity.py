"""Strand ambiguity must be represented, never guessed.

One library scored BALF3:25 and BARF0:23 from the SAME molecules, because BARF0
(159,579-160,994, +) sits inside BALF3 (159,309-161,366, -). Reading the splice
motifs gave 13 GT..AG and 0 CT..AC -- every canonical junction plus-strand, the
latency side. Crediting both genes was wrong twice.
"""
import pytest

from rebveal._strand_ambiguity import (ANTISENSE, INDETERMINATE, SENSE,
                                       UNSTRANDED, antisense_overlap_pairs,
                                       classify_strand, resolve_assignment,
                                       summarise)

# the real rescue-build geometry
RESCUE = [
    (153699, 156746, "BALF5", "V01555.2", "-"),
    (155725, 156010, "RPMS1", "V01555.2", "+"),
    (156749, 159322, "BALF4", "V01555.2", "-"),
    (157110, 157195, "A73",   "V01555.2", "+"),
    (159309, 161366, "BALF3", "V01555.2", "-"),
    (159579, 160994, "BARF0", "V01555.2", "+"),
    (847,    3621,   "LF3",   "V01555.2", "-"),
]


def test_the_real_overlap_pairs_are_found():
    p = antisense_overlap_pairs(RESCUE)
    assert p["BALF3"] == {"BARF0"} and p["BARF0"] == {"BALF3"}
    assert p["BALF4"] == {"A73"}
    assert p["BALF5"] == {"RPMS1"}
    assert "LF3" not in p           # no antisense partner


def test_same_strand_overlap_is_not_ambiguity():
    p = antisense_overlap_pairs([
        (100, 200, "X", "c", "+"), (150, 250, "Y", "c", "+")])
    assert p == {}


@pytest.mark.parametrize("purity,expect", [
    (0.99, ANTISENSE), (0.80, ANTISENSE),
    (0.01, SENSE), (0.10, SENSE),
    (0.489, INDETERMINATE), (0.496, INDETERMINATE), (0.50, INDETERMINATE),
])
def test_classify_strand(purity, expect):
    assert classify_strand(purity, 500) == expect


def test_the_measured_lc_values_are_indeterminate_not_unstranded():
    """0.4956 and 0.4891 were silently called 'unstranded'. They are not."""
    for p in (0.4955555555555556, 0.48906560636182905):
        assert classify_strand(p, 500) == INDETERMINATE
        assert classify_strand(p, 500) != UNSTRANDED


def test_too_few_observations_is_indeterminate():
    assert classify_strand(0.99, 10) == INDETERMINATE
    assert classify_strand(None, 10_000) == INDETERMINATE


def test_classify_never_infers_unstranded():
    """`unstranded` is an operator declaration, never a measurement."""
    for p in [i / 100 for i in range(101)]:
        assert classify_strand(p, 500) != UNSTRANDED


def test_known_strand_assigns_to_one_gene_only():
    p = antisense_overlap_pairs(RESCUE)
    a, amb = resolve_assignment([("BALF3", "-"), ("BARF0", "+")], "+", p)
    assert a == {"BARF0"} and amb == frozenset()
    a, amb = resolve_assignment([("BALF3", "-"), ("BARF0", "+")], "-", p)
    assert a == {"BALF3"} and amb == frozenset()


def test_indeterminate_strand_marks_ambiguous_rather_than_crediting_both():
    """The whole point. Neither gene gets the molecule."""
    p = antisense_overlap_pairs(RESCUE)
    a, amb = resolve_assignment([("BALF3", "-"), ("BARF0", "+")], None, p)
    assert a == frozenset()
    assert amb == {"BALF3", "BARF0"}


def test_indeterminate_strand_still_assigns_an_unambiguous_gene():
    p = antisense_overlap_pairs(RESCUE)
    a, amb = resolve_assignment([("LF3", "-")], None, p)
    assert a == {"LF3"} and amb == frozenset()


def test_a_partner_not_actually_overlapped_is_not_ambiguous():
    """BALF3's partner is BARF0; a read hitting only BALF3 is unambiguous."""
    p = antisense_overlap_pairs(RESCUE)
    a, amb = resolve_assignment([("BALF3", "-")], None, p)
    assert a == {"BALF3"} and amb == frozenset()


def test_summary_carries_the_ambiguous_fraction():
    s = summarise(75, 25, INDETERMINATE)
    assert s["ambiguous_fraction"] == 0.25
    assert "ambiguous" in s["note"]
    assert summarise(10, 0, ANTISENSE)["note"] == ""
