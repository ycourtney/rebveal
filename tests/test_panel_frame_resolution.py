"""A builtin panel name must resolve in the frame the READS are on.

`_PRIMER_DIR` is the NC_007605 directory, so `load_panel("v1")` on a V01555.2
BAM used to hand back NC_007605 amplicon windows. 13 of that panel's 19
amplicons sit at a different locus in the other frame -- +458 bp for the
post-deletion genes and +12,288 bp for EBNA1/EBNA2/EBNA3B/EBNA3C/BHLF1/BHRF1/
BRLF1 -- with zero base overlap, i.e. every gene the Latency III rule reads.
"""

import pytest

from rebveal._build_pickle import panel_frame_for_contigs, panel_matches_contigs
from rebveal._enriched import load_panel

RESCUE_CONTIGS = ("chr1", "V01555.2", "EBV_DEL", "V01555_TRJUNC")
NC_CONTIGS = ("chr1", "NC_007605.1", "EBV_DEL")


def test_rescue_contigs_resolve_to_the_v01555_frame():
    assert panel_frame_for_contigs(RESCUE_CONTIGS) == "V01555.2"


def test_nc_contigs_resolve_to_the_nc_frame():
    assert panel_frame_for_contigs(NC_CONTIGS) == "NC_007605.1"


def test_host_only_contigs_resolve_to_no_frame():
    assert panel_frame_for_contigs(("chr1", "chr2")) is None


@pytest.mark.parametrize("name", [
    "v1", pytest.param("v2", marks=pytest.mark.requires_private_panels)])
def test_builtin_name_resolves_into_the_v01555_frame(name):
    panel = load_panel(name, reference="V01555.2")
    assert panel.reference == "V01555.2"
    assert panel_matches_contigs(panel.reference, RESCUE_CONTIGS)


@pytest.mark.parametrize("name", [
    "v1", pytest.param("v2", marks=pytest.mark.requires_private_panels)])
def test_builtin_name_still_resolves_into_the_nc_frame(name):
    panel = load_panel(name, reference="NC_007605.1")
    assert panel.reference == "NC_007605.1"


def test_no_reference_keeps_the_historical_default():
    assert load_panel("v1").reference == "NC_007605.1"


@pytest.mark.requires_private_panels
def test_panel_absent_from_a_frame_is_refused_not_substituted():
    """v2.2/v2.3 were never re-derived on V01555.2. Refuse, never substitute."""
    with pytest.raises(FileNotFoundError) as excinfo:
        load_panel("v2.2", reference="V01555.2")
    message = str(excinfo.value)
    assert "V01555.2" in message
    assert "NC_007605.1" in message          # says where it DOES exist


def test_resolved_panel_passes_the_downstream_guard():
    """The whole point: what load_panel returns must satisfy build_cohort_pickle."""
    panel = load_panel("v1", reference=panel_frame_for_contigs(RESCUE_CONTIGS))
    assert panel_matches_contigs(panel.reference, RESCUE_CONTIGS)


def test_the_two_frames_really_do_disagree():
    """Guards the premise. If these ever coincide, the fix is pointless."""
    v = {a.name: a.start for a in load_panel("v1", reference="V01555.2").amplicons}
    n = {a.name: a.start for a in load_panel("v1", reference="NC_007605.1").amplicons}
    shared = set(v) & set(n)
    moved = {k for k in shared if v[k] != n[k]}
    assert len(moved) >= 13
    for gene in ("EBNA1", "EBNA2", "EBNA3B", "EBNA3C", "LMP1"):
        assert gene in moved, f"{gene} defines Latency III and must be caught"
