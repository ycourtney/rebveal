"""The strand verdict must come from `classify_strand`, not an inline rule.

Before this, `_build_pickle` decided inline against MIN_STRAND_PURITY = 0.90,
so a library had to measure <= 10.0% antisense to count as sense-stranded.
Two GEX libraries measure 10.1% and 12.9% -- both plainly stranded -- and both
were declared "effectively UNSTRANDED", the same verdict as a third at 47.0%. The
filter was then switched off and reads were credited to BOTH members of every
antisense-overlapping pair.
"""
import pytest

from rebveal._strand_ambiguity import (ANTISENSE, INDETERMINATE, SENSE,
                                       classify_strand)

MIN_OBS = 200


@pytest.mark.parametrize("purity,n,expected", [
    (0.101, 207, SENSE),          # a GEX library that was called unstranded
    (0.129, 140, INDETERMINATE),  # stranded but only 140 reads
    (0.129, 400, SENSE),          # ... same purity with enough reads
    (0.470, 19637, INDETERMINATE),  # genuinely unstranded (gDNA)
    (0.489, 503, INDETERMINATE),  # the EBER-contaminated probe
    (0.00, 300, SENSE),
    (0.95, 300, ANTISENSE),
])
def test_verdicts(purity, n, expected):
    assert classify_strand(purity, n, min_obs=MIN_OBS) == expected


def test_the_old_rule_and_the_new_one_disagree_exactly_where_it_mattered():
    """A regression guard: under the old >=0.90 / <=0.10 rule, 10.1% fell
    through to 'unstranded'. It must not any more."""
    old_would_be_sense = 0.101 <= (1.0 - 0.90)
    assert old_would_be_sense is False, "old rule called 10.1% unstranded"
    assert classify_strand(0.101, 207, min_obs=MIN_OBS) == SENSE


def test_too_few_reads_is_indeterminate_not_a_finding():
    """'I could not tell' and 'there is nothing to tell' are different claims."""
    assert classify_strand(0.02, 5, min_obs=MIN_OBS) == INDETERMINATE
    assert classify_strand(None, 10_000, min_obs=MIN_OBS) == INDETERMINATE


def test_classifier_never_returns_unstranded():
    from rebveal._strand_ambiguity import UNSTRANDED
    for p in (0.0, 0.1, 0.35, 0.5, 0.65, 0.9, 1.0):
        assert classify_strand(p, 1000, min_obs=MIN_OBS) != UNSTRANDED
