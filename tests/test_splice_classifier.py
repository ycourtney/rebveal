"""Unit tests for rebveal.splice.JunctionClassifier.

The default reference is NC_007605.1 (Task 0.4). Every junction coordinate
below is the NC_007605 lift of the V01555.2 coordinate empirically validated
against 8 LCL samples on 2026-05-14 -- computed via
`tools/twist/lift_v01555_to_nc007605.lift()`, not hand-estimated. The
V01555.2 reference and its pattern YAML remain in place and selectable
(`get_default_classifier` -> `JunctionClassifier.from_reference("V01555.2")`);
see `test_v01555_legacy_still_selectable` below. Coverage:

- Empty/malformed input handling
- Canonical W -> EBNA2 (multiple acceptor anchors)
- Qp -> EBNA1 (Latency I diagnostic)
- BZLF1 canonical introns (lytic IE)
- BSLF2 -> BMLF1 (lytic IE, dominant LCL signal at 28,715 reads)
- BRLF1 -> BVRF1 (lytic IE long-range)
- RPMS1 canonical exon junctions (BART region ncRNA)
- The double-count regression: a W-donor + EBNA2-acceptor junction must
  increment n_latency_junctions exactly ONCE (not twice as in pre-rewrite code)
- The polyproline polyC chimera structural exclusion: a junction landing in
  the lifted EBNA2 polyC region (NC_007605 36401-36522; V01555.2 48689-48810)
  must NOT match any pattern
- Full Lat III + lytic cascade
- NC_007605 is the default; SHORT_INTRON_TARGETS is lifted, not V01555.2
"""
from __future__ import annotations

import pytest

from rebveal.splice import (
    AnchorSet,
    CoordRange,
    JunctionClassifier,
    SplicePattern,
    get_default_classifier,
    load_default_patterns,
)
from rebveal.splice.patterns import JunctionResult
from rebveal._splice_scan import SHORT_INTRON_TARGETS
from tools.twist.lift_v01555_to_nc007605 import lift


# ============================================================================
# Primitive interval tests
# ============================================================================

class TestCoordRange:
    def test_contains_inclusive(self):
        r = CoordRange(10, 20)
        assert r.contains(10)
        assert r.contains(15)
        assert r.contains(20)
        assert not r.contains(9)
        assert not r.contains(21)

    def test_invalid_range_raises(self):
        with pytest.raises(ValueError):
            CoordRange(20, 10)


class TestAnchorSet:
    def test_contains_within_tol(self):
        a = AnchorSet(positions=(100, 200), tol=5)
        assert a.contains(100)
        assert a.contains(95)
        assert a.contains(105)
        assert a.contains(200)
        assert a.contains(195)
        assert a.contains(205)
        assert not a.contains(94)
        assert not a.contains(106)
        assert not a.contains(150)

    def test_invalid_tol_raises(self):
        with pytest.raises(ValueError):
            AnchorSet(positions=(100,), tol=-1)

    def test_empty_positions_raises(self):
        with pytest.raises(ValueError):
            AnchorSet(positions=(), tol=5)


# ============================================================================
# Default NC_007605.1 classifier behaviors (coordinates lifted from V01555.2)
# ============================================================================

@pytest.fixture(scope="module")
def clf():
    return get_default_classifier()


class TestEmptyInput:
    def test_empty_string(self, clf):
        r = clf.classify_cell("")
        assert r.junction_latency == "no_junctions"
        assert all(not v for v in r.flags.values())

    def test_whitespace(self, clf):
        r = clf.classify_cell("   ")
        assert r.junction_latency == "no_junctions"

    def test_malformed_junction(self, clf):
        r = clf.classify_cell("notanumber|also-bad")
        assert r.junction_latency == "no_junctions"

    def test_one_valid_one_invalid(self, clf):
        r = clf.classify_cell("notanumber|90243-90366")  # V01555.2 102531-102654
        assert r.flags.get("bzlf1_active") is True


class TestCanonicalLatencyIII:
    def test_w_to_ebna2_canonical_acceptor(self, clf):
        """W-donor (48) -> EBNA2 5' canonical acceptor (NC_007605 36097; V01555.2 48385)."""
        r = clf.classify_cell("48-36097")
        assert r.flags.get("ebna2_active") is True
        assert r.counters["n_latency_junctions"] == 1
        assert r.counters["n_polycistronic"] == 1

    def test_w_to_ebna2_alternative_acceptor(self, clf):
        """W-donor -> Y3->EBNA2 alternative acceptor (NC_007605 36844; V01555.2 49132, LCL-observed)."""
        r = clf.classify_cell("48-36844")
        assert r.flags.get("ebna2_active") is True
        assert r.counters["n_latency_junctions"] == 1

    def test_w_to_ebna1_polycistronic(self, clf):
        """Cp/Wp -> EBNA1 5' UTR (NC_007605 95653; V01555.2 107941)."""
        r = clf.classify_cell("48-95653")
        assert r.flags.get("ebna1_active") is True

    def test_full_lat_iii_no_lmp_is_latency_iib(self, clf):
        """W -> LP terminal + W -> EBNA2 + W -> EBNA3C, NO LMP junction.

        Task 3.2: this fixture used to assert ``Latency_III``, back when
        the cascade's Latency_III rule matched on EBNA2+EBNA3 alone with no
        LMP check at all. That was the bug: Latency III specifically
        requires LMP expression (Messinger et al. 2019, mBio, PMID
        31266868 -- IIb-vs-III is an LMP1/NFkB distinction), and none of
        these three junctions touch an LMP1/LMP2A pattern. This is
        genuinely the LMP-negative Latency IIb program, not III. See
        ``test_full_lat_iii_with_lmp`` below for the LMP-positive sibling
        (same EBNA2/EBNA3 junctions, now genuinely Latency III).
        """
        r = clf.classify_cell("48-35589|48-36097|48-89810")  # V01555.2 47877, 48385, 102098
        assert r.flags.get("ebna_lp_active") is True
        assert r.flags.get("ebna2_active") is True
        assert r.flags.get("ebna3c_active") is True
        assert not r.flags.get("lmp1_active")
        assert not r.flags.get("lmp2a_active")
        assert r.junction_latency == "Latency_IIb"

    def test_full_lat_iii_with_lmp(self, clf):
        """Same EBNA2 + EBNA3C junctions as above, plus a genuine LMP2A
        canonical splice junction (1496-1573 in both references) -- now LMP-positive, so this is Latency_III
        (Task 3.2: III requires LMP, Messinger et al. 2019, PMID
        31266868)."""
        r = clf.classify_cell("48-35589|48-36097|48-89810|1496-1573")
        assert r.flags.get("ebna2_active") is True
        assert r.flags.get("ebna3c_active") is True
        assert r.flags.get("lmp2a_active") is True
        assert r.junction_latency == "Latency_III"


class TestQpEBNA1Latency1:
    def test_qp_to_ebna1(self, clf):
        """Qp donor (NC_007605 55362; V01555.2 67650) -> EBNA1 acceptor (NC_007605 95653; V01555.2 107941). Lat I diagnostic."""
        r = clf.classify_cell("55362-95653")
        assert r.flags.get("qp_ebna1_active") is True
        assert r.flags.get("ebna1_active") is True
        assert r.junction_latency == "Latency_I"


class TestLyticIE:
    def test_bzlf1_intron_2(self, clf):
        """Canonical BZLF1 exon2-3 intron: NC_007605 90243-90366 (V01555.2 102531-102654, LCL: 1001 reads)."""
        r = clf.classify_cell("90243-90366")
        assert r.flags.get("bzlf1_active") is True
        assert r.counters["n_lytic_junctions"] == 1
        assert r.junction_latency == "Lytic_IE"

    def test_bzlf1_intron_1(self, clf):
        """Canonical BZLF1 exon1-2 intron: NC_007605 90054-90137 (V01555.2 102342-102425, LCL: 617 reads)."""
        r = clf.classify_cell("90054-90137")
        assert r.flags.get("bzlf1_active") is True

    def test_bmlf1_dominant_signal(self, clf):
        """BSLF2->BMLF1 lytic intron at NC_007605 71834-71939 (V01555.2 84122-84227). LCL dominant: 28,715 reads."""
        r = clf.classify_cell("71834-71939")
        assert r.flags.get("bmlf1_active") is True
        assert r.junction_latency == "Lytic_IE"

    def test_brlf1_to_bvrf1(self, clf):
        """BRLF1 IE -> BVRF1 long-range: NC_007605 93161-97885 (V01555.2 105449-110173, LCL: 16,465 reads)."""
        r = clf.classify_cell("93161-97885")
        assert r.flags.get("brlf1_active") is True


class TestRPMS1:
    def test_rpms1_intron_3_4(self, clf):
        """RPMS1 canonical exon3-4: NC_007605 156738-156845 (V01555.2 157196-157303). GTF-annotated, 4859 LCL reads."""
        r = clf.classify_cell("156738-156845")
        assert r.flags.get("rpms1_active") is True

    def test_rpms1_intron_4_5(self, clf):
        """RPMS1 canonical exon4-5: NC_007605 156929-158624 (V01555.2 157387-159082). GTF-annotated, 6464 LCL reads."""
        r = clf.classify_cell("156929-158624")
        assert r.flags.get("rpms1_active") is True

    def test_rpms1_both_introns(self, clf):
        r = clf.classify_cell("156738-156845|156929-158624")
        assert r.flags.get("rpms1_active") is True
        assert r.counters["n_rpms1_junctions"] == 2
        assert r.junction_latency == "RPMS1_only"


class TestDoubleCountRegression:
    """Pre-rewrite code double-incremented n_latency_junctions for W->EBNA2 cells."""

    def test_w_to_ebna2_increments_n_latency_once(self, clf):
        r = clf.classify_cell("48-36097")  # V01555.2 48-48385
        assert r.counters["n_latency_junctions"] == 1, (
            "Pre-rewrite code incremented n_latency_junctions twice for "
            "W-donor + EBNA2-acceptor (once in polycistronic branch, once "
            "in EBNA2 acceptor branch). New classifier must increment once."
        )

    def test_w_to_lp_terminal_no_double_match(self, clf):
        """W donor + LP terminal acceptor (NC_007605 35589; V01555.2 47877) used
        to match BOTH W_repeat_internal AND EBNA_LP_terminal_acceptor patterns.
        New design's exclusive=True default means only the highest-priority
        match fires.
        """
        r = clf.classify_cell("48-35589")
        assert r.counters["n_w_junctions"] == 1
        assert r.counters["n_latency_junctions"] == 1


class TestPolyprolineExclusion:
    """The polyC polyproline transactivation zone (NC_007605 36401-36522;
    V01555.2 48689-48810) must be structurally excluded from any pattern.
    Junctions landing inside this zone are likely polyT/polyA host-read
    chimeras, not canonical splice events. Endpoints are computed live via
    lift() (Task 0.4), not hardcoded from the audit approximation.
    """

    @pytest.mark.parametrize("acceptor", [lift(48700), lift(48750), lift(48800), lift(48689), lift(48810)])
    def test_polyc_acceptor_no_match(self, clf, acceptor):
        r = clf.classify_cell(f"48-{acceptor}")
        assert r.junction_latency == "no_latency_junctions"
        assert r.flags.get("ebna2_active", False) is False
        assert r.counters["n_unclassified"] == 1


class TestCascade:
    def test_lat_iii_lytic(self, clf):
        """EBNA2 + EBNA3 + BZLF1 = Lat_III_Lytic."""
        r = clf.classify_cell("48-36097|48-89810|90243-90366")  # V01555.2 48385, 102098, 102531-102654
        assert r.junction_latency == "Lat_III_Lytic"

    def test_latency_ii_lmp_only(self, clf):
        """LMP2A canonical splice without EBNA2/3 = Latency_II."""
        r = clf.classify_cell("1496-1573")  # LMP2A exon6->exon7, 224 reads in LCL2
        assert r.flags.get("lmp2a_active") is True
        assert r.junction_latency == "Latency_II"

    def test_lone_ebna2_no_ebna3_lmp_positive_is_latency_iii(self, clf):
        """Task 3.2: a LONE EBNA2 junction (no EBNA3 partner) plus an LMP2A
        junction is still Latency_III -- the EBNA2/EBNA3-active premise only
        needs one family member, and this cell has LMP evidence. Mirrors
        _call_internal.py's hard-rule OR semantics (has_ebna2 or has_ebna3)
        for the identical UMI-based scenario (test_latency_labels.py case b).
        Without the dedicated cascade rule added for this, a lone EBNA2 +
        LMP combination fell through to the LMP_only fallback -> Latency_II,
        disagreeing with the UMI-based hard rule on the same evidence.
        """
        r = clf.classify_cell("48-36097|1496-1573")  # W->EBNA2 + LMP2A
        assert r.flags.get("ebna2_active") is True
        assert r.flags.get("ebna3b_active") is not True
        assert r.flags.get("ebna3c_active") is not True
        assert r.flags.get("lmp2a_active") is True
        assert r.junction_latency == "Latency_III"

    def test_lone_ebna3_no_ebna2_lmp_positive_is_latency_iii(self, clf):
        """Symmetric case: a LONE EBNA3C junction (no EBNA2) plus LMP2A is
        also Latency_III under the same OR premise."""
        r = clf.classify_cell("48-89810|1496-1573")  # W->EBNA3C + LMP2A
        assert r.flags.get("ebna3c_active") is True
        assert r.flags.get("ebna2_active") is not True
        assert r.flags.get("lmp2a_active") is True
        assert r.junction_latency == "Latency_III"


class TestNC007605Default:
    """Task 0.4: the default classifier now targets NC_007605.1, with every
    coordinate mechanically lifted from V01555.2 via
    tools/twist/lift_v01555_to_nc007605.py. `lift()` is the source of truth
    for every value asserted here; nothing is hand-picked or approximated
    (see the ledger note: the polyC window is 36401-36522, NOT the ~36360
    audit estimate).
    """

    def test_default_reference_is_nc007605(self, clf):
        assert clf.reference == "NC_007605.1"

    def test_nc007605_yaml_loads(self):
        patterns, cascade = load_default_patterns("NC_007605.1")
        assert patterns
        assert cascade

    def test_polyc_exclusion_window_matches_liftover(self, clf):
        lo = lift(48689)
        hi = lift(48810)
        assert lo == 36401, "locked by Task 0.1 ledger; do not hand-edit"
        assert hi is not None

        for acceptor in (lo, lo + 20, hi - 20, hi):
            r = clf.classify_cell(f"48-{acceptor}")
            assert r.junction_latency == "no_latency_junctions"
            assert r.flags.get("ebna2_active", False) is False
            assert r.counters["n_unclassified"] == 1

    def test_short_intron_targets_are_lifted_not_v01555(self):
        v01555_targets = [
            (102339, 102422), (102531, 102654), (84122, 84227),
            (157196, 157303), (273, 359), (459, 539), (789, 870),
            (1197, 1279), (11156, 11337), (11480, 11625), (47794, 47877),
            (53836, 54334), (53845, 54334), (53896, 54334), (53917, 54334),
            (53976, 54334), (53984, 54334), (53995, 54334), (54079, 54334),
            (54191, 54334), (136443, 136669), (136825, 137239),
            (156007, 156089), (158966, 159082), (160068, 160238),
        ]
        expected = {(lift(d), lift(a)) for d, a in v01555_targets}
        assert None not in {v for pair in expected for v in pair}, (
            "a SHORT_INTRON_TARGETS coordinate fell in an unliftable gap"
        )
        actual = {(d, a) for d, a, _tol in SHORT_INTRON_TARGETS}
        assert actual == expected

    def test_v01555_legacy_still_selectable(self):
        """v01555_2.yaml is untouched and still loadable by name (non-destructive)."""
        legacy = JunctionClassifier.from_reference("V01555.2")
        assert legacy.reference == "V01555.2"
        # 48000->48385 is the real Y2->EBNA2 junction the pattern's own
        # provenance cites (LCL 8/8 samples, 1937 reads). The previous value,
        # donor 48, is not a splice site: it passed only because the donor
        # window was [0, 11000], which contained no genuine leader donor at all.
        r = legacy.classify_cell("48000-48385")
        assert r.flags.get("ebna2_active") is True
        assert r.counters["n_latency_junctions"] == 1


class TestExtensibility:
    """Verify the classifier can be built from a custom YAML."""

    def test_custom_pattern_registry(self, tmp_path):
        yaml_content = """
reference:
  name: test
patterns:
  - name: test_pattern
    gene: TestGene
    donor: {anchors: [100], tol: 2}
    acceptor: {anchors: [200], tol: 2}
    flags_set: [test_active]
    counters: [n_latency_junctions]
    priority: 1
cascade:
  - label: TestLatency
    requires_all: [test_active]
"""
        yaml_path = tmp_path / "custom.yaml"
        yaml_path.write_text(yaml_content)
        clf = JunctionClassifier.from_yaml(str(yaml_path))
        r = clf.classify_cell("100-200")
        assert r.flags.get("test_active") is True
        assert r.junction_latency == "TestLatency"


class TestLegacyDictInterface:
    """The classify_junction_latency shim returns a flat dict for backward-
    compat with the rest of _call_internal.py. Verify the shape.
    """

    def test_to_dict_contains_legacy_keys(self, clf):
        r = clf.classify_cell("48-36097")  # V01555.2 48-48385
        d = r.to_dict()
        # Counters
        assert "n_latency_junctions" in d
        assert "n_w_junctions" in d
        assert "n_polycistronic" in d
        assert "n_lytic_junctions" in d
        # Label
        assert "junction_latency" in d
        # Flag set on this junction
        assert d.get("ebna2_active") is True


# ============================================================================
# Pattern coverage tests: every registered pattern fires on its provenance
# example. Catches accidental anchor typos.
# ============================================================================

class TestPatternCoverage:
    """For each registered pattern, fire a representative junction and confirm
    at least one declared flag goes True. This catches anchor typos in YAML.
    """

    @pytest.mark.parametrize("donor,acceptor,expected_flag", [
        # NC_007605 coordinates, lifted from V01555.2 (noted per row) via
        # tools/twist/lift_v01555_to_nc007605.py (Task 0.4).
        (48, 11337, "ebna_lp_active"),        # W_repeat_internal (V01555.2 48, 11337 -- both offset 0)
        (48, 36097, "ebna2_active"),          # W_to_EBNA2_acceptor (V01555.2 48, 48385)
        (48, 36844, "ebna2_active"),          # W_to_EBNA2_alternative_acceptors (V01555.2 48, 49132)
        (48, 95653, "ebna1_active"),          # W_to_EBNA1_acceptor (V01555.2 48, 107941)
        (55362, 95653, "qp_ebna1_active"),    # Qp_to_EBNA1 (V01555.2 67650, 107941)
        (48, 82712, "ebna3b_active"),         # W_polycistronic_to_EBNA3B (V01555.2 48, 95000)
        (48, 89810, "ebna3c_active"),         # W_polycistronic_to_EBNA3C (V01555.2 48, 102098)
        (41608, 67712, "ebna2_active"),       # EBNA2_donor_polycistronic (V01555.2 53896, 80000)
        (41608, 42046, "ebna2_active"),       # EBNA2_internal_splice (V01555.2 53896, 54334)
        (48, 35589, "ebna_lp_active"),        # EBNA_LP_terminal_acceptor (V01555.2 48, 47877)
        (1496, 1573, "lmp2a_active"),         # LMP2A intron 6-7; identical in both refs
        (168508, 168583, "lmp1_active"),      # LMP1_TR_region_splice (V01555.2 168966, 169041)
        (90054, 90137, "bzlf1_active"),       # BZLF1_intron_1 (V01555.2 102342, 102425)
        (90243, 90366, "bzlf1_active"),       # BZLF1_intron_2 (V01555.2 102531, 102654)
        (71834, 71939, "bmlf1_active"),       # BSLF2_BMLF1_lytic (V01555.2 84122, 84227)
        (93161, 97885, "brlf1_active"),       # BRLF1_BVRF1_IE (V01555.2 105449, 110173)
        (92898, 93837, "btrf1_active"),       # BTRF1_local_splice (V01555.2 105186, 106125)
        (156738, 156845, "rpms1_active"),     # RPMS1_intron_3_4 (V01555.2 157196, 157303)
        (156929, 158624, "rpms1_active"),     # RPMS1_intron_4_5 (V01555.2 157387, 159082)
        (157372, 158624, "rpms1_active"),     # RPMS1_alternative_donors (V01555.2 157830, 159082)
        (124003, 136361, "bart_active"),      # BART_promoter_to_body (V01555.2 136291, 148650)
        (40497, 130705, "bart_antisense_active"),  # BART_minus_strand_unannotated (V01555.2 52785, 142994)
    ])
    def test_pattern_fires(self, clf, donor, acceptor, expected_flag):
        r, classified = clf.classify_junction(donor, acceptor)
        assert classified, f"No pattern matched ({donor}, {acceptor})"
        assert r.flags.get(expected_flag) is True, (
            f"Pattern for ({donor}, {acceptor}) did not set {expected_flag}; "
            f"got flags {dict(r.flags)}"
        )
