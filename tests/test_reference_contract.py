"""A reference silently substituted produces confidently wrong per-gene counts."""
import pytest

from rebveal._reference_contract import (assert_reference_honoured,
                                         missing_capabilities, warn_missing)


def test_the_real_gtf_substitution_raises():
    with pytest.raises(ValueError, match="not the one configured"):
        assert_reference_honoured(
            {"gtf": "/x/ebv_only_RESCUE.gtf"},
            {"gtf": "/y/rescue/ebv_rescue.gtf"})


def test_the_error_explains_why_it_matters():
    with pytest.raises(ValueError, match="BART"):
        assert_reference_honoured({"gtf": "/a.gtf"}, {"gtf": "/b.gtf"})


def test_matching_reference_passes():
    assert_reference_honoured({"gtf": "/a.gtf"}, {"gtf": "/a.gtf"})


def test_unrequested_keys_are_not_checked():
    assert_reference_honoured({"gtf": None}, {"gtf": "/anything.gtf"})


def test_ack_downgrades_to_a_warning():
    assert_reference_honoured({"gtf": "/a.gtf"}, {"gtf": "/b.gtf"}, ack=True)


def test_absent_fasta_is_reported_as_a_lost_capability():
    m = missing_capabilities({"gtf": "/a.gtf", "fasta": None,
                              "catalog": "/c.yaml", "lowcomplexity_bed": "/m.bed",
                              "junctions": "/j.tab"})
    assert set(m) == {"fasta"}
    assert "BART" in m["fasta"]


def test_everything_present_reports_nothing_missing():
    assert missing_capabilities({k: "/f" for k in
        ("fasta", "catalog", "lowcomplexity_bed", "junctions")}) == {}


def test_warn_missing_returns_what_it_warned_about():
    assert set(warn_missing({"fasta": None, "catalog": None})) == {
        "fasta", "catalog", "lowcomplexity_bed", "junctions"}
