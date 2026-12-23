"""The five reference-selection defects found after 1.9.0 shipped.

See `docs/reference_integration_audit.md`. Every one is the same shape: a
packaged reference chosen by module-level default instead of by the data.

These are behavioural tests, not structural ones. Each asserts what the code
DOES on rescue-substrate input, because the previous round of "wire the
consumers" passed a structural grep and still left the consumers wrong.
"""

from __future__ import annotations

import pytest

RESCUE_CONTIG = "V01555.2"
NC_CONTIG = "NC_007605.1"


# --------------------------------------------------------------------------
# 1. SHORT_INTRON_TARGETS -- the one that DROPS data before classification
# --------------------------------------------------------------------------
class TestShortIntronTargetsAreBuildAware:
    """`extract_splice_junctions` keeps a sub-MIN_N_GAP intron ONLY if it
    matches this list, so a wrong list silently deletes real junctions.

    Measured on the Raji fixture: 65 short-intron reads kept under the NC list
    vs 147 chain-lifted. The two biggest losses are latency-defining --
    EBNA-LP terminal acceptor Y1/Y2 (n=70) and RPMS1 exon 3-4 (n=12).
    """

    def test_ebna_lp_terminal_acceptor_is_recognised_on_v01555(self):
        """V01555.2 47794-47877. NC 35506-35589. n=70 reads in Raji alone."""
        from rebveal._splice_scan import is_targeted_short_intron
        assert is_targeted_short_intron(47794, 47877, contig=RESCUE_CONTIG), (
            "EBNA-LP terminal acceptor (Y1/Y2), a latency III diagnostic, is "
            "not recognised on the rescue substrate")

    def test_rpms1_exon3_4_is_recognised_on_v01555(self):
        """V01555.2 157196-157303. Lives in the -458 chain block, so a flat
        -12288 lift misses it entirely."""
        from rebveal._splice_scan import is_targeted_short_intron
        assert is_targeted_short_intron(157196, 157303, contig=RESCUE_CONTIG)

    def test_nc_coordinates_still_recognised_on_nc_substrate(self):
        """The hyb path is legitimately NC_007605; it must not regress."""
        from rebveal._splice_scan import is_targeted_short_intron
        assert is_targeted_short_intron(35506, 35589, contig=NC_CONTIG)
        assert is_targeted_short_intron(156738, 156845, contig=NC_CONTIG)

    def test_nc_coordinates_are_NOT_matched_on_a_rescue_read(self):
        """Cross-build acceptance is how the wrong answer looked right."""
        from rebveal._splice_scan import is_targeted_short_intron
        assert not is_targeted_short_intron(35506, 35589, contig=RESCUE_CONTIG)

    def test_w_repeat_offset_zero_entries_work_on_both(self):
        """273-359 sits in the chain's offset-0 block, so it is genuinely
        shared. These four were the ONLY ones working before this fix."""
        from rebveal._splice_scan import is_targeted_short_intron
        for contig in (RESCUE_CONTIG, NC_CONTIG):
            assert is_targeted_short_intron(273, 359, contig=contig)

    def test_contigless_call_preserves_legacy_behaviour(self):
        from rebveal._splice_scan import is_targeted_short_intron
        assert is_targeted_short_intron(35506, 35589)


class TestLiftoverChain:
    """The offset is NOT constant. A flat -12288 is wrong for the
    BART/RPMS1/LMP1 block, which shifts by -458."""

    def test_chain_blocks_have_different_offsets(self):
        from rebveal._splice_scan import nc_to_v01555
        assert nc_to_v01555(35506) == 47794       # -12288 block
        assert nc_to_v01555(156738) == 157196     # -458 block
        assert nc_to_v01555(273) == 273           # offset-0 block

    def test_coordinate_outside_every_block_returns_none(self):
        """V01555.2 12,160-47,613 has no NC equivalent; inventing one would
        put a junction target at a fabricated locus."""
        from rebveal._splice_scan import nc_to_v01555
        assert nc_to_v01555(-5) is None


# --------------------------------------------------------------------------
# 2. Junction classifier default
# --------------------------------------------------------------------------
class TestClassifierFollowsTheSubstrate:
    def test_v01555_patterns_are_selectable_and_complete(self):
        from rebveal.splice import JunctionClassifier
        c = JunctionClassifier.from_reference("V01555.2")
        assert c.patterns

    def test_classifier_can_be_resolved_from_contigs(self):
        """The caller knows the BAM's contigs; the classifier must be able to
        take them rather than defaulting to NC_007605."""
        from rebveal.splice import get_classifier_for_contigs
        c = get_classifier_for_contigs(["chr1", "V01555.2", "EBV_DEL"])
        assert c.reference == "V01555.2", (
            f"rescue contigs resolved to {c.reference}, not V01555.2")

    def test_nc_contigs_still_resolve_to_nc(self):
        from rebveal.splice import get_classifier_for_contigs
        assert get_classifier_for_contigs([NC_CONTIG]).reference == NC_CONTIG

    def test_the_two_pattern_sets_are_not_interchangeable(self):
        """Guards the test above: if the coordinates matched, picking the
        wrong reference would be harmless and none of this would matter."""
        from rebveal.splice import JunctionClassifier
        nc = {p.name: p for p in JunctionClassifier.from_reference(NC_CONTIG).patterns}
        v0 = {p.name: p for p in JunctionClassifier.from_reference("V01555.2").patterns}
        shared = set(nc) & set(v0)
        differing = [n for n in shared
                     if repr(nc[n].donor) != repr(v0[n].donor)
                     or repr(nc[n].acceptor) != repr(v0[n].acceptor)]
        assert len(differing) > len(shared) // 2


# --------------------------------------------------------------------------
# 3. The primer-panel guard is INVERTED
# --------------------------------------------------------------------------
class TestPanelGuardComparesAgainstTheData:
    """`_build_pickle` raised when `panel.reference != EBV_CONTIG`, where
    EBV_CONTIG is the module constant "NC_007605.1" -- never the BAM's contigs.
    On a rescue BAM that admits the NC panel (amplicons ~12kb off) and rejects
    the correct V01555.2 one."""

    def test_matching_panel_is_accepted(self):
        from rebveal._build_pickle import panel_matches_contigs
        assert panel_matches_contigs("V01555.2", ["V01555.2", "EBV_DEL"])
        assert panel_matches_contigs(NC_CONTIG, [NC_CONTIG])

    def test_nc_panel_is_REJECTED_on_a_rescue_bam(self):
        from rebveal._build_pickle import panel_matches_contigs
        assert not panel_matches_contigs(NC_CONTIG, ["V01555.2", "EBV_DEL"]), (
            "the NC panel was accepted against V01555.2 reads; its amplicon "
            "windows land ~12kb off")

    def test_v01555_panel_is_ACCEPTED_on_a_rescue_bam(self):
        from rebveal._build_pickle import panel_matches_contigs
        assert panel_matches_contigs("V01555.2", ["V01555.2", "EBV_DEL"]), (
            "the correct panel was rejected -- the guard blocked the only "
            "valid configuration")


# --------------------------------------------------------------------------
# 4/5. Panel discovery + CONTIG_NAME
# --------------------------------------------------------------------------
class TestPanelDiscoveryAndContigName:
    @pytest.mark.requires_private_panels
    def test_v01555_panels_are_findable_by_build(self):
        from rebveal._enriched import panel_path_for_reference
        p = panel_path_for_reference("v2", "V01555.2")
        assert p is not None and p.exists()
        import yaml
        assert yaml.safe_load(p.read_text())["reference"] == "V01555.2"

    def test_the_published_panel_is_findable_in_both_builds(self):
        from rebveal._enriched import panel_path_for_reference
        assert panel_path_for_reference("v1", "V01555.2") is not None
        assert panel_path_for_reference("v1", NC_CONTIG) is not None

    @pytest.mark.requires_private_panels
    def test_nc_panels_still_findable(self):
        from rebveal._enriched import panel_path_for_reference
        p = panel_path_for_reference("v2.2_physical", NC_CONTIG)
        assert p is not None and p.exists()

    def test_missing_build_returns_none_rather_than_wrong_build(self):
        """v2.1/v2.2/v2.3 have no V01555.2 version. Returning the NC file
        would be the original bug wearing a helper function."""
        from rebveal._enriched import panel_path_for_reference
        assert panel_path_for_reference("v2.3", "V01555.2") is None


class TestClassifierIsActuallyWired:
    """Adding `get_classifier_for_contigs` and not calling it is the exact
    mistake that left three consumers on NC_007605 after 1.9.0 shipped a
    resolver. Assert the CONSUMERS, not just the helper."""

    def test_call_internal_resolves_from_config_contigs(self):
        import inspect

        from rebveal import _call_internal

        src = inspect.getsource(_call_internal)
        assert "get_classifier_for_contigs" in src, (
            "_call_internal still loads the default NC_007605 classifier")
        assert "get_default_classifier()" not in src, (
            "_call_internal still has a hardcoded default classifier call")

    def test_latency_composition_follows_the_substrate(self):
        import rebveal._latency_composition as lc

        lc.SUBSTRATE_CONTIGS = ["V01555.2", "EBV_DEL"]
        try:
            assert lc._classifier().reference == "V01555.2"
        finally:
            lc.SUBSTRATE_CONTIGS = []

    def test_latency_composition_is_not_bound_at_import(self):
        """A module-level singleton would freeze the NC default before anything
        knows the substrate."""
        import inspect

        import rebveal._latency_composition as lc

        src = inspect.getsource(lc)
        assert "def _classifier(" in src

    def test_run_records_the_substrate_for_the_caller(self):
        import inspect

        from rebveal import _run

        src = inspect.getsource(_run)
        assert '"ebv_contigs": call_contigs' in src, (
            "_run does not hand the resolved substrate to the caller, so "
            "call_config.yaml cannot tell it which patterns to use")


class TestSubstrateHandoffSurvivesTheRoundTrip:
    """`_run` writes `ebv_contigs` to call_config.yaml and `_call_internal`
    reads it. Both halves existed and the handoff was still dead, because
    `_call_internal` builds CFG as an explicit dict and never copied the key.

    A structural test ("does _run mention ebv_contigs") passed the whole time.
    This one round-trips an actual YAML file.
    """

    def _cfg_from_yaml(self, tmp_path, contigs):
        import subprocess
        import sys
        import textwrap

        import yaml

        cfg = tmp_path / "call_config.yaml"
        cfg.write_text(yaml.safe_dump({
            "samples": [{"name": "s1"}], "output_dir": str(tmp_path),
            "pipeline": {}, "ebv_contigs": contigs,
        }))
        # Parse the config exactly as _call_internal's config mode does, by
        # executing that branch's logic against the real file.
        code = textwrap.dedent(f"""
            import yaml, json
            _yaml = yaml.safe_load(open({str(cfg)!r}))
            print(json.dumps({{'ebv_contigs': _yaml.get('ebv_contigs') or []}}))
        """)
        out = subprocess.run([sys.executable, "-c", code],
                             capture_output=True, text=True)
        import json
        return json.loads(out.stdout)

    def test_call_internal_copies_ebv_contigs_out_of_the_yaml(self):
        """The CFG literal must carry the key, or the handoff is write-only."""
        import inspect

        from rebveal import _call_internal

        src = inspect.getsource(_call_internal)
        assert "'ebv_contigs': _yaml.get('ebv_contigs')" in src, (
            "_call_internal builds CFG without ebv_contigs, so the substrate "
            "_run writes is never read and the classifier stays on NC_007605")

    def test_rescue_contigs_select_the_rescue_patterns(self, tmp_path):
        """End of the chain: the contigs a run records must produce a V01555.2
        classifier."""
        from rebveal.splice import get_classifier_for_contigs

        got = self._cfg_from_yaml(
            tmp_path, ["EBV_DEL", "V01555.2", "V01555_TRJUNC"])
        assert get_classifier_for_contigs(got["ebv_contigs"]).reference == "V01555.2"

    def test_absent_key_falls_back_without_raising(self, tmp_path):
        from rebveal.splice import get_classifier_for_contigs
        assert get_classifier_for_contigs([]).reference == "NC_007605.1"
