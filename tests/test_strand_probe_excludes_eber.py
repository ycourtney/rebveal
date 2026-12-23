"""EBER must not enter the strand-purity estimate.

EBERs are Pol III transcripts and carry no strand information, but in an
EBER-enriched library they dominate the read pool. Measured on one GEX BAM
per unambiguous exon: BART n=155 antisense 0.00 (a real mRNA, perfectly
stranded) against EBER1 n=88 at 0.25 and EBER2 n=58 at 0.67. Including EBER the
probe read 0.489 on the EBER arm and concluded "unstranded", which switched the
strand filter off and credited reads to BOTH members of every
antisense-overlapping pair.
"""
import pytest

from rebveal._build_pickle import _is_strand_uninformative
from rebveal._strand_ambiguity import INDETERMINATE, SENSE, classify_strand


@pytest.mark.parametrize("g", ["EBER1", "EBER2", "eber1", "EBER1_a"])
def test_eber_is_strand_uninformative(g):
    assert _is_strand_uninformative(g) is True


@pytest.mark.parametrize("g", ["BART", "BALF3", "EBNA1", "LMP2A", "BARF0", ""])
def test_real_transcripts_are_informative(g):
    assert _is_strand_uninformative(g) is False


def test_the_measured_lcb8_case_flips_verdict():
    """0.236 with EBER included, 0.117 without. Both SENSE here -- but on the
    EBER arm the same contamination reached 0.489, which is INDETERMINATE."""
    assert classify_strand(0.236, 369) == SENSE
    assert classify_strand(0.117, 223) == SENSE
    assert classify_strand(0.489, 503) == INDETERMINATE


def test_excluding_eber_cannot_invent_strand_where_there_is_none():
    """One library measures 0.470 over 19,637 NON-EBER reads -- genuinely unstranded
    (it looks like genomic DNA). Excluding EBER must not rescue that."""
    assert classify_strand(0.470, 19637) == INDETERMINATE
