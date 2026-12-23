"""A reference this package has never seen must just work.

Everything here is about somebody ELSE's data: their contig name, their GTF,
no packaged build involved. Two defects made that impossible, and both were
invisible in-house because the packaged names always matched:

  * `resolve_reference_set` raised before it ever consulted `explicit_gtf`,
    and the error text advised passing the argument it was ignoring.
  * the EBV contig allowlist was a closed tuple of four packaged names, so a
    user whose contig is `chrEBV` lost every read and got a valid, empty,
    exit-0 result.
"""
from __future__ import annotations

import pathlib

import pysam
import pytest

from rebveal._build_pickle import (DEFAULT_EBV_CONTIGS, _derive_ebv_contigs,
                                   count_bam, load_gtf_intervals)
from rebveal._reference_set import resolve_reference_set

CUSTOM_GTF = (
    'chrEBV\tme\texon\t1001\t1300\t.\t+\t.\tgene_id "EBNA1"; gene_name "EBNA1"; transcript_id "t1";\n'
    'chrEBV\tme\texon\t2001\t2300\t.\t+\t.\tgene_id "LMP1"; gene_name "LMP1"; transcript_id "t2";\n'
)


@pytest.fixture
def custom_gtf(tmp_path) -> pathlib.Path:
    p = tmp_path / "mine.gtf"
    p.write_text(CUSTOM_GTF)
    return p


@pytest.fixture
def custom_bam(tmp_path) -> pathlib.Path:
    bam = tmp_path / "theirs.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chrEBV", "LN": 200_000}, {"SN": "chr1", "LN": 300_000}]}
    reads = [("chrEBV", 1050), ("chrEBV", 1060), ("chrEBV", 2050),
             ("chrEBV", 2060), ("chr1", 1000)]
    with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
        for i, (contig, pos) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = f"r{i}", "A" * 60, 0
            a.reference_id = 0 if contig == "chrEBV" else 1
            a.reference_start, a.mapping_quality, a.cigarstring = pos, 255, "60M"
            a.query_qualities = pysam.qualitystring_to_array("I" * 60)
            a.set_tag("CB", "AAACCCAAAGAAACCC")
            a.set_tag("UB", f"UMI00000{i:04d}")
            fh.write(a)
    pysam.index(str(bam))
    return bam


def test_a_user_supplied_gtf_resolves_its_own_contigs(custom_gtf):
    rs = resolve_reference_set({"chrEBV"}, explicit_gtf=custom_gtf)
    assert rs.build == "custom"
    assert rs.contigs == frozenset({"chrEBV"})
    assert rs.gtf == custom_gtf


def test_unknown_contigs_still_raise_without_a_gtf():
    """We must not GUESS a build. Refusing is correct; the fix is --gtf."""
    with pytest.raises(ValueError):
        resolve_reference_set({"chrEBV"})


def test_allowlist_widens_for_a_custom_contig():
    got = _derive_ebv_contigs([(1, 2, "EBNA1", "chrEBV", "+")])
    assert "chrEBV" in got
    assert set(DEFAULT_EBV_CONTIGS) <= set(got), "packaged names must stay allowlisted"


def test_allowlist_refuses_to_widen_on_a_whole_genome_gtf():
    """A host+virus GTF must not turn every chromosome into an EBV contig."""
    many = [(1, 2, "g", f"chr{i}", "+") for i in range(200)]
    assert _derive_ebv_contigs(many) == DEFAULT_EBV_CONTIGS


def test_end_to_end_on_a_reference_we_have_never_seen(custom_bam, custom_gtf):
    counts, stats = count_bam(custom_bam, load_gtf_intervals(custom_gtf), mask_bed=None)
    threshold = sorted(counts)[0]
    genes = {g for bc_map in counts[threshold].values() for g in bc_map}
    assert genes == {"EBNA1", "LMP1"}
    assert stats["n_gene_assigned"] == 4
    assert stats["n_dropped_wrong_contig"] == 1, "the host read must be rejected"


class TestDeletionBridgeContig:
    """The bridge must reproduce wild-type EBV exactly, or it is worse than absent.

    A wild-type BART transcript splices across the region B95-8 deleted. On the
    rescue substrate those exons sit on two different contigs and a CIGAR N op
    cannot span contigs, so STAR cannot emit the junctions at all. The bridge
    makes them intra-contig. Its correctness is not a matter of opinion: it must
    be byte-identical to NC_007605:134,724-156,554, the wild-type genome over
    the same span.
    """

    REF = pathlib.Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference"

    def _seq(self, path):
        return "".join(l.strip() for l in path.read_text().splitlines()
                       if not l.startswith(">")).upper()

    def test_bridge_is_identical_to_wildtype_nc(self):
        bridge = self._seq(self.REF / "rescue" / "V01555_DELBRIDGE.fa")
        nc = self._seq(self.REF / "NC_007605.fna")
        assert len(bridge) == 21_831
        assert bridge == nc[134_724 - 1:156_554], (
            "the bridge no longer reproduces wild-type NC over the deletion; "
            "every junction it exists to expose would be at wrong coordinates")

    def test_bridge_is_assembled_from_the_rescue_contigs(self):
        """It must be built FROM the substrate, not pasted in from elsewhere."""
        v = self._seq(self.REF / "V01555.2.fna")
        d = self._seq(self.REF / "rescue" / "EBV_DEL.fa")
        expected = v[147_013 - 1:152_012] + d + v[152_013 - 1:157_012]
        assert self._seq(self.REF / "rescue" / "V01555_DELBRIDGE.fa") == expected

    def test_the_verified_cross_contig_junction_is_canonical(self):
        """NC 139,553->149,580 == bridge 4,830->14,857. The SECOND junction is
        deliberately not asserted: it reads GT-TC and no GT-AG pairing exists
        within +/-6, so the annotated exon boundary there is not trustworthy."""
        b = self._seq(self.REF / "rescue" / "V01555_DELBRIDGE.fa")
        assert f"{b[4830 - 1:4830 + 1]}-{b[14857 - 2:14857]}" == "GT-AG"

    def test_bridge_is_not_registered_as_a_build(self):
        """Registering it before an index exists makes reference resolution
        order-dependent: a rescue BAM's 3 contigs would tie against a 4-contig
        bridge build, and the winner would depend on dict order."""
        from rebveal._reference_set import BUILDS
        for spec in BUILDS.values():
            assert "V01555_DELBRIDGE" not in spec["contigs"]


class TestResolutionIsNotOrderDependent:
    """Which build a BAM resolves to must not depend on dict order.

    A BAM carrying only V01555.2 overlaps the 1-contig 'v01555' build and the
    3-contig 'rescue' build equally (one contig each). The tie used to be broken
    by declaration order, silently handing such a BAM the rescue GTF, mask and
    catalog. `rebveal selftest` caught it. Ties now go to the build declaring
    FEWER contigs -- the tighter fit.
    """

    def test_each_build_resolves_to_itself(self):
        from rebveal._reference_set import BUILDS, resolve_reference_set
        for name, spec in BUILDS.items():
            assert resolve_reference_set(set(spec["contigs"])).build == name

    def test_a_rescue_bam_still_prefers_rescue(self):
        """The tie-break must not cost the majority-overlap rule."""
        from rebveal._reference_set import resolve_reference_set
        assert resolve_reference_set(
            {"V01555.2", "EBV_DEL", "V01555_TRJUNC"}).build == "rescue"

    def test_partial_overlap_still_prefers_the_larger_match(self):
        from rebveal._reference_set import resolve_reference_set
        assert resolve_reference_set({"NC_007605.1", "EBV_DEL"}).build == "nc007605"


def test_selftest_command_passes_on_this_install():
    """`rebveal selftest` is what a stranger runs to know the install is sane;
    it must pass on the shipped tree, or it is training people to ignore it."""
    import subprocess
    import sys
    repo = pathlib.Path(__file__).resolve().parents[1]
    proc = subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "selftest"],
        cwd=repo, capture_output=True, text=True,
        env={"PATH": "/usr/bin:/bin:/usr/local/bin", "PYTHONPATH": str(repo / "src")},
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "selftest PASSED" in proc.stdout
    assert "[FAIL]" not in proc.stdout


class TestEvidenceLadder:
    """The header must report every rung, because one number cannot carry this.

    Measured on a hybrid-capture library (30,906 paired-GEX B cells): the ladder runs
    46.92 -> 39.47 -> 27.50 -> 19.41 per 10,000 from "any EBV molecule" down to
    >=10 UMI, against 40-49 expected false positives. The >=2 rung reproduces
    the rate previously reported for that library from a different caller.
    """

    def _write(self, tmp_path, umis, n_bcells=30_906):
        from rebveal._primary_output import write_primary_output
        rows = [{"cell_id": f"S|bc{i}", "sample": "S", "barcode": f"bc{i}",
                 "call": "high" if u >= 100 else "evidence_only",
                 "latency_program": "", "why": "", "n_ebv_umi": u,
                 "n_latency_umi": u, "n_latency_loci": 1, "fdr": "", "tier": ""}
                for i, u in enumerate(umis)]
        out = tmp_path / "ebv_positive_cells.csv"
        write_primary_output(out, rows, n_bcells=n_bcells)
        return out.read_text()

    def test_ladder_reproduces_the_big2_shape(self, tmp_path):
        umis = [1] * 23 + [2] * 37 + [3] * 13 + [6] * 12 + [50] * 60
        text = self._write(tmp_path, umis)
        assert ">=1   EBV UMI :    145 cells" in text
        assert ">=2   EBV UMI :    122 cells" in text
        assert ">=10  EBV UMI :     60 cells" in text
        assert "46.92 per 10K" in text and "39.47 per 10K" in text

    def test_total_ebv_umi_is_reported(self, tmp_path):
        text = self._write(tmp_path, [3, 4, 5])
        assert "total EBV UMI across all reported cells: 12" in text

    def test_false_positive_expectation_sits_beside_the_ladder(self, tmp_path):
        """A rung is meaningless without the background it must clear.

        The wording changed in 1.17.0 but the requirement did not: a
        false-positive statement must appear next to the ladder. What is new is
        that it must also say WHERE the number came from -- the old single line
        quoted a cohort constant from another substrate as though the run had
        measured it, which read as though a run's own corroborated calls were
        noise.
        """
        text = self._write(tmp_path, [1, 2, 3])
        assert "false positives" in text
        # provenance is now part of the requirement, not decoration
        assert "measured on other libraries and not on this run" in text
        assert "NOT this run" in text

    def test_no_denominator_means_no_rate_not_a_guessed_one(self, tmp_path):
        text = self._write(tmp_path, [5, 5], n_bcells=None)
        assert "(no denominator)" in text
        assert "per 10K" not in text.split("evidence ladder")[1].split("call=")[0]

    def test_evidence_only_rows_are_not_counted_as_positive(self, tmp_path):
        """They complete the ladder; they must never inflate the headline."""
        text = self._write(tmp_path, [1] * 50)
        assert "EBV+ CELLS (call == high): 0" in text
        assert ">=1   EBV UMI :     50 cells" in text
