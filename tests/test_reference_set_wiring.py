"""No consumer may pick a reference on its own.

This test exists because "fixed systemically" was claimed three times today and
was, each time, fixed in exactly one place:

  * the FASTA-by-contig bug was fixed; the GTF one file away was not
  * the GTF was fixed; the splice scanner, mask and catalog were not
  * diagnostics were wired into the standard pipeline; the hyb one was not

Every packaged reference defaulted to NC_007605 regardless of what the reads
were aligned to. On a star_RESCUE BAM the only shared contig is EBV_DEL, so the
annotation, splice coordinates, masked regions and junction catalog silently
came from a different genome build.

So this is a STRUCTURAL test, not a behavioural one: any module that reaches for
a packaged reference must accept one, rather than reaching past the caller for a
module-level default. A grep-based test is crude, but the failure mode it pins
is "someone adds a fourth consumer and nobody notices for a month".
"""

from __future__ import annotations

import inspect
import re

import pytest

from rebveal import _build_pickle, _lowcomplexity_mask, _splice_scan

#: Modules that consume a packaged reference and must therefore be
#: reference-set-aware (accept an injected path rather than fixing their own).
CONSUMERS = (_splice_scan, _lowcomplexity_mask, _build_pickle)


class TestNoModuleHardcodesABuild:
    @pytest.mark.parametrize("mod", CONSUMERS, ids=lambda m: m.__name__)
    def test_reference_paths_are_injectable(self, mod):
        """Each consumer must expose a way to be handed its reference."""
        src = inspect.getsource(mod)
        # Accepting a path parameter is the contract; a module-level constant is
        # fine ONLY as a fallback default, never as the sole source.
        injectable = re.search(
            r"def \w+\([^)]*(gtf|fasta|bed|mask|catalog|ref)\w*[^)]*\)",
            src, re.I | re.S)
        assert injectable, (
            f"{mod.__name__} never accepts a reference path, so a caller cannot "
            "correct it when the BAM is on a different build")

    def test_splice_scanner_can_be_pointed_at_the_rescue_build(self):
        """The scanner reads GT-AG dinucleotides from the FASTA; on a rescue BAM
        it must read V01555.2, not NC_007605."""
        assert hasattr(_splice_scan, "load_reference")
        sig = inspect.signature(_splice_scan.load_reference)
        assert "fasta_path" in sig.parameters and "contig" in sig.parameters

    def test_mask_resolution_accepts_an_explicit_bed(self):
        sig = inspect.signature(_lowcomplexity_mask.resolve_mask_spans)
        assert "mask_bed" in sig.parameters


class TestRunWiresTheResolvedSet:
    """`_run` must hand the resolved set to the stages, not let them default."""

    def test_run_resolves_a_reference_set(self):
        from rebveal import _run
        assert "resolve_reference_set" in inspect.getsource(_run)

    def test_run_passes_the_masks_and_fasta_it_resolved(self):
        """Resolving a set and then not using its parts is the failure this
        whole exercise was about."""
        from rebveal import _run
        src = inspect.getsource(_run)
        assert "ref_set.gtf" in src, "resolved GTF is not used"
        assert "ref_set.lowcomplexity_bed" in src, (
            "resolved low-complexity BED is never passed on -- a rescue run "
            "would leave 8,249 bp of V01555.2 and 2,456 bp of EBV_DEL unmasked")
        assert "ref_set.fasta" in src, (
            "resolved FASTA list is never passed on -- the splice-motif check "
            "needs the sequence the reads were actually aligned to")


class TestInjectedParamsAreActuallyAccepted:
    """A parameter the callee cannot accept is worse than no parameter.

    `_run._build` forwards its `extra` dict as **kwargs. `build_cohort_pickle`
    has no **kwargs, so passing a key it does not declare raises TypeError on
    the first real run -- and the unit suite would not catch it, because no test
    reaches that path with a real BAM.
    """

    def test_build_cohort_pickle_accepts_everything_run_forwards(self):
        import inspect

        from rebveal._build_pickle import build_cohort_pickle

        accepted = set(inspect.signature(build_cohort_pickle).parameters)
        # Every key `_run._build` can put into `extra`.
        forwarded = {"ebv_contigs", "mask_bed", "reference_fasta"}
        missing = forwarded - accepted
        assert not missing, (
            f"_run forwards {sorted(missing)} but build_cohort_pickle does not "
            "accept it; this raises TypeError on the first real run")

    def test_mask_bed_reaches_the_counter(self):
        """Accepting the parameter and then ignoring it is the same failure
        wearing a different hat."""
        import inspect

        from rebveal._build_pickle import build_cohort_pickle

        src = inspect.getsource(build_cohort_pickle)
        assert "mask_bed" in src, "mask_bed accepted but never forwarded to count_bam"


class TestMaskArrivesAtRuntime:
    """Source-grepping that `_run` mentions `mask_bed` proves nothing about
    what `count_bam` receives. Intercept the real call and read the argument.

    The defect being pinned: `count_bam(mask_bed=...)` defaults to the
    NC_007605 mask, whose only contig is `NC_007605.1`. A star_RESCUE BAM has
    contigs V01555.2 / EBV_DEL / V01555_TRJUNC -- the intersection is empty, so
    the default mask masked NOTHING while appearing to be applied.
    """

    def test_the_nc_mask_is_inert_on_rescue_contigs(self):
        """The measurement that makes this a bug rather than a preference."""
        from rebveal._reference_set import BUILDS

        def bed_contigs(bed):
            return {l.split("\t")[0] for l in open(bed)
                    if l.strip() and not l.startswith("#")}

        nc = BUILDS["nc007605"]["lowcomplexity_bed"]
        if not nc.exists():
            pytest.skip("nc007605 mask not packaged")
        assert not (bed_contigs(nc) & BUILDS["rescue"]["contigs"]), (
            "if these ever intersect this test is stale, but the default mask "
            "being inert on rescue BAMs is the whole reason mask_bed is wired")

    def test_rescue_mask_covers_the_rescue_contigs(self):
        from rebveal._reference_set import BUILDS, resolve_reference_set

        rs = resolve_reference_set(BUILDS["rescue"]["contigs"])
        assert rs.lowcomplexity_bed is not None, "rescue build has no mask"
        covered = {l.split("\t")[0] for l in open(rs.lowcomplexity_bed)
                   if l.strip() and not l.startswith("#")}
        assert covered & BUILDS["rescue"]["contigs"], (
            f"resolved mask covers {sorted(covered)}, which does not intersect "
            "the rescue contigs it is supposed to mask")

    def test_build_cohort_pickle_hands_the_mask_to_count_bam(self, monkeypatch,
                                                             tmp_path):
        """Follow the argument all the way to the counter."""
        import rebveal._build_pickle as bp

        seen = {}

        class _Stats(dict):
            """Stand in for the real stats dict without hard-coding its keys;
            this test is about the mask argument, not about stats."""

            def __missing__(self, k):
                return 0

        def fake_count_bam(bam_path, intervals, **kw):
            seen.update(kw)
            return {}, _Stats()

        monkeypatch.setattr(bp, "count_bam", fake_count_bam)
        monkeypatch.setattr(bp, "_assert_reads_survived",
                            lambda *a, **k: None)

        bam = tmp_path / "x.bam"
        bam.write_bytes(b"x")
        sentinel = tmp_path / "my_mask.bed"
        sentinel.write_text("V01555.2\t1\t2\n")

        bp.build_cohort_pickle([("s1", bam)], [(1, 2, "g", "V01555.2")],
                               tmp_path / "o.pkl", mask_bed=sentinel,
                               allow_empty=True)
        assert seen.get("mask_bed") == sentinel, (
            f"count_bam received mask_bed={seen.get('mask_bed')!r}, not the "
            "mask the caller passed")
