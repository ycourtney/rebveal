"""The rescue splice catalog exists and the splice-certain tier can run.

Before this, `BUILDS['rescue']['catalog']` was None, so `call_splice_certain`
REFUSED every star_RESCUE BAM -- correctly, since applying NC_007605's absolute
coordinates to V01555.2 matches junctions at the wrong loci. The consequence was
that the splice-certain tier, the one tier whose claim is that a catalog hit is
proof, could not contribute a single cell on the current substrate.
"""

from __future__ import annotations

import pytest

pysam = pytest.importorskip("pysam")

from rebveal._reference_set import BUILDS, resolve_reference_set

RESCUE = [("V01555.2", 172281), ("EBV_DEL", 11831), ("V01555_TRJUNC", 7881)]


def _bam(tmp_path, contigs, name="x.bam"):
    p = tmp_path / name
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    with pysam.AlignmentFile(str(p), "wb", header=hdr):
        pass
    pysam.index(str(p))
    return p


class TestCatalogShips:
    def test_rescue_build_declares_a_catalog(self):
        assert BUILDS["rescue"]["catalog"] is not None
        assert BUILDS["rescue"]["catalog"].exists()

    def test_it_resolves_with_the_rest_of_the_set(self):
        rs = resolve_reference_set(BUILDS["rescue"]["contigs"])
        assert rs.catalog is not None and rs.catalog.exists()

    def test_every_entry_is_canonical(self):
        """13 entries were snapped onto their motif; none should remain
        flagged, or they would become 'splice-certain' evidence while carrying
        a non-canonical motif."""
        import yaml
        entries = yaml.safe_load(BUILDS["rescue"]["catalog"].read_text())
        assert entries
        assert all(e["canonical"] for e in entries)

    def test_snapped_entries_record_their_shift(self):
        """A nudged coordinate that does not say so is unauditable."""
        import yaml
        entries = yaml.safe_load(BUILDS["rescue"]["catalog"].read_text())
        snapped = [e for e in entries if "snapped" in e]
        assert snapped, "expected the 13 off-by-N entries to be recorded"
        for e in snapped:
            assert abs(e["snapped"]["donor_shift"]) <= 5
            assert abs(e["snapped"]["acceptor_shift"]) <= 5

    def test_lmp2b_is_present(self):
        """LMP2B had 1 exon in the rescue GTF vs 7 in NC, so it produced no
        junctions. On the Raji fixture it is the second-most-detected gene."""
        import yaml
        entries = yaml.safe_load(BUILDS["rescue"]["catalog"].read_text())
        assert any(e["gene"] == "LMP2B" for e in entries)


class TestTierCanRunOnRescue:
    def test_rescue_bam_is_no_longer_refused(self, tmp_path):
        from rebveal._capture_splice import call_splice_certain
        rs = resolve_reference_set(BUILDS["rescue"]["contigs"])
        # Empty BAM: the point is that it does NOT raise on build mismatch.
        assert call_splice_certain(_bam(tmp_path, RESCUE),
                                   catalog_path=str(rs.catalog)) == {}

    def test_cross_build_is_STILL_refused(self, tmp_path):
        """Installing a rescue catalog must not loosen the guard."""
        from rebveal._capture_splice import call_splice_certain
        with pytest.raises(ValueError, match="(?i)build|catalog"):
            call_splice_certain(_bam(tmp_path, RESCUE),
                                catalog_path=str(BUILDS["nc007605"]["catalog"]))


class TestCuratedJunctionsWereLifted:
    """The 7 cross-transcript joins no builder can derive.

    EBNA1_Q_to_U, EBNA_leader_to_U, EBNA3A/B/C_U, EBNA1_U and EBNA2_leader_join
    splice BETWEEN transcripts, so `make_splice_catalog` -- which walks gaps
    between exons of the SAME transcript -- cannot emit them. They were curated
    by hand on NC_007605 and had to be lifted, not rebuilt.

    A lift that does not preserve the motif is a WRONG lift, and a curated
    junction dropped at the wrong locus would be reported by the SPLICE-CERTAIN
    tier -- the highest-confidence label the caller has. So every lifted entry
    is re-checked against the V01555.2 sequence.
    """

    def _catalog(self):
        import yaml
        return yaml.safe_load(BUILDS["rescue"]["catalog"].read_text())

    def test_all_seven_are_present(self):
        names = {e["name"] for e in self._catalog()}
        for n in ("EBNA2_leader_join", "EBNA1_Q_to_U_join",
                  "EBNA_leader_to_U_join", "EBNA3A_U_join", "EBNA3B_U_join",
                  "EBNA3C_U_join", "EBNA1_U_join"):
            assert n in names, f"curated junction {n} missing after the lift"

    def test_each_records_where_it_came_from(self):
        lifted = [e for e in self._catalog() if "lifted_from" in e]
        assert len(lifted) == 7
        for e in lifted:
            assert e["lifted_from"]["reference"] == "NC_007605.1"
            assert "donor" in e["lifted_from"]

    def test_the_motif_survives_the_lift(self):
        """The check that makes the lift trustworthy."""
        pysam_ = pytest.importorskip("pysam")
        import pathlib
        fa = pathlib.Path(BUILDS["rescue"]["catalog"]).parent.parent / "V01555.2.fna"
        seq = pysam_.FastaFile(str(fa)).fetch("V01555.2").upper()
        for e in self._catalog():
            if "lifted_from" not in e:
                continue
            d, a = int(e["donor"]), int(e["acceptor"])
            assert seq[d - 1:d + 1] == e["donor_dinuc"], e["name"]
            assert seq[a - 2:a] == e["acceptor_dinuc"], e["name"]

    def test_latency_genes_now_covered(self):
        """EBNA1 and EBNA2 are latency-defining and were absent before."""
        genes = {e["gene"] for e in self._catalog()}
        assert "EBNA1" in genes
        assert "BYRF1_EBNA2" in genes


class TestDegenerateGroupsDoNotInflateSupport:
    """The 11 IR1 W repeats are sequence-identical, so a read crossing a junction
    inside the array matches every copy (MAPQ 0, NH 11). Before the catalog carried
    BART and the corrected W exon model those entries matched nothing, so this path
    did not exist; now it does, and one molecule must not count 11 times.
    """

    def _catalog(self):
        import yaml
        from rebveal._reference_set import BUILDS
        return yaml.safe_load(BUILDS["rescue"]["catalog"].read_text())

    def test_degenerate_groups_are_marked(self):
        groups = {e["degenerate_group"] for e in self._catalog() if "degenerate_group" in e}
        assert "EBNA-LP_W2_to_Y1" in groups

    def test_the_w2_to_y1_group_has_one_entry_per_repeat(self):
        entries = [e for e in self._catalog()
                   if e.get("degenerate_group") == "EBNA-LP_W2_to_Y1"]
        assert len(entries) == 11, "B95-8 carries 11 complete W repeats"
        donors = sorted(e["donor"] for e in entries)
        assert donors == [14833 + 3072 * k for k in range(11)]
        assert all(e["acceptor"] == 47760 for e in entries)

    def test_every_entry_names_its_contig(self):
        """Coordinates are not interchangeable between contigs."""
        cat = self._catalog()
        assert all("contig" in e for e in cat)
        assert {e["contig"] for e in cat} <= {"V01555.2", "EBV_DEL", "V01555_TRJUNC"}

    def test_names_are_unique(self):
        """`_capture_splice` keys support by name; duplicates silently drop entries."""
        names = [e["name"] for e in self._catalog()]
        assert len(set(names)) == len(names)

    def test_bart_junctions_are_present(self):
        """BART had ZERO catalog entries despite being the latency 0/I marker."""
        bart = [e for e in self._catalog() if e["gene"] == "BART"]
        assert len(bart) >= 15
        assert {e["contig"] for e in bart} == {"V01555.2", "EBV_DEL"}
        assert all(e["program"] == "latency" for e in bart)
