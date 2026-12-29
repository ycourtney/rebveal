"""A cohort that declares only enrichment channels must not run silently."""
import pytest

from rebveal._cohort_schema import (GEX, assert_gex_present, donors_missing_gex,
                                    group_by_donor, infer_donor, infer_library,
                                    normalise)


def _cfg(samples, prep=None, **kw):
    c = {"samples": samples}
    if prep:
        c["library_prep"] = prep
    c.update(kw)
    return c


def test_the_lc_failure_is_refused():
    """13 EBER entries, no GEX -- exactly what ran for weeks."""
    cfg = _cfg([{"name": f"sampleG{i}", "library": "eber"} for i in (5, 6, 7)],
               prep="latency16")
    with pytest.raises(ValueError, match="no GEX library"):
        assert_gex_present(cfg)


def test_the_error_says_what_it_costs_and_what_is_supported():
    cfg = _cfg([{"name": "sampleG6", "library": "eber"}])
    with pytest.raises(ValueError) as exc:
        assert_gex_present(cfg)
    text = str(exc.value)
    assert "miss cells" in text
    # One config holds one `library_prep`: the GEX library goes in its own.
    assert "library_prep: none" in text and "paired_cellranger_dir" in text
    assert "gex_absent_ack: true" in text and "rebveal merge" in text
    for anecdote in ("0.7%", "17 calls", "EBER1"):
        assert anecdote not in text


def test_the_error_offers_the_primer_spiked_gex_path():
    """A spiked GEX library is the standard channel, and the error must say so.

    `library_prep` is top-level, so a gene-expression library whose cDNA was
    primer-spiked (the EBVseq 2.3A product) resolves to an enrichment kind and
    trips this guard. Its `library_prep` is honest and must not change, so
    `library: gex` is the only correct fix -- and the message used to offer
    only `gex_absent_ack` and a config split, neither of which fits.
    """
    cfg = _cfg([{"name": "sampleX_GEX"}], prep="v2.2")
    with pytest.raises(ValueError) as exc:
        assert_gex_present(cfg)
    text = str(exc.value)
    assert "library: gex" in text


def test_the_primer_spiked_path_is_conditioned_not_a_free_escape():
    """`library: gex` on a genuinely enriched library is the bug this module exists to stop.

    A cohort ran off its EBER libraries alone for weeks. If the error offers
    `library: gex` as an unqualified third option, that returns: it silences
    the guard for anyone who reads only the bullet list.
    """
    cfg = _cfg([{"name": "sampleX_GEX"}], prep="v2.2")
    with pytest.raises(ValueError) as exc:
        assert_gex_present(cfg)
    text = str(exc.value)
    lowered = text.lower()
    # The option has to carry the condition that makes it true.
    assert "gene expression" in lowered or "gene-expression" in lowered
    # And it must warn against using it to wave through a real enriched library.
    assert any(w in lowered for w in ("never", "only for", "only if", "do not"))
    assert "silent failure" in lowered


def test_both_channels_present_passes():
    cfg = _cfg([{"name": "sampleG6_gex"}, {"name": "sampleG6_eber"}])
    assert_gex_present(cfg)
    assert donors_missing_gex(cfg) == {}


def test_the_upper_case_suffix_convention_groups_without_declaration():
    """`<donor>_GEX` / `<donor>_EBER` is the existing precedent; it must keep working."""
    cfg = _cfg([{"name": "donor1_GEX"}, {"name": "donor1_EBER"}])
    g = group_by_donor(cfg)
    assert set(g) == {"donor1"}
    assert set(g["donor1"]) == {"gex", "eber"}


def test_explicit_fields_beat_the_name():
    s = {"name": "weird_name_eber", "donor": "D1", "library": "gex"}
    assert infer_donor(s) == "D1"
    assert infer_library(s, "latency16") == GEX


def test_library_prep_infers_the_kind():
    assert infer_library({"name": "x"}, "latency16") == "eber"
    assert infer_library({"name": "x"}, "twist") == "twist"
    assert infer_library({"name": "x"}, "none") == GEX


def test_an_unknown_library_kind_raises():
    with pytest.raises(ValueError, match="library must be one of"):
        infer_library({"name": "x", "library": "nonsense"}, None)


def test_ack_lets_a_genuinely_gex_less_cohort_through():
    cfg = _cfg([{"name": "T1", "library": "twist"}], gex_absent_ack=True)
    assert_gex_present(cfg)


def test_normalise_is_idempotent():
    cfg = _cfg([{"name": "sampleG6_eber"}])
    a = normalise(cfg)["samples"][0].copy()
    b = normalise(cfg)["samples"][0]
    assert a == b and b["donor"] == "sampleG6" and b["library"] == "eber"


def test_a_plain_single_library_config_still_works():
    """No donor/library fields, no suffix -- the historical shape."""
    cfg = _cfg([{"name": "sampleC2"}])
    assert_gex_present(cfg)
    assert normalise(cfg)["samples"][0]["library"] == GEX
