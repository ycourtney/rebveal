"""Splice patterns must claim the junctions they name, and no others.

TWO DEFECTS THIS PINS
---------------------
1. `BART_general_intra_region` is a catch-all box over 120,000-155,000. Measured
   against the packaged V01555.2 annotation, that box fully contains 27 genes --
   19 of them minus-strand lytic (BGLF1-5, BXLF1/2, BcLF1, BDLF1-4, BILF1/2,
   BVLF1, BBLF1, LF1) -- while containing only 7 of BART's 37 exons. BART
   actually spans 150,641-160,996, so the box stops 6 kb short of the locus it
   is named for. It turns lytic splicing into `bart_active` -> `BART_only`.

   That was survivable while BART was not scored. BART is now a latency-panel
   channel, so the box can manufacture calls.

2. `LMP2A_canonical_splice` anchors on donors 126,899/127,285/129,351 ->
   acceptor 130,330. In the corrected annotation those coordinates are inside
   BGLF1 (126,851-128,374) and BGRF1_BDRF1, not LMP2A. This is the documented
   ~114 kb `LMP2A->BGLF1` shift that the index GTF was rebuilt to fix, surviving
   in a file that was never rebuilt.

   The bogus anchors match zero reads in a primary library and LCL2, so that half is dormant.
   The live half is that the REAL LMP2A junctions -- which match the GTF's LMP2A
   exons exactly and carry up to 807 reads in LCL2 -- are classified as
   `no_latency_junctions`. LMP2A is a latency II marker.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

REF = Path(__file__).resolve().parents[1] / "src" / "rebveal"
SPLICE_REFS = {
    "V01555.2": REF / "splice" / "references" / "v01555_2.yaml",
    "NC_007605.1": REF / "splice" / "references" / "nc_007605.yaml",
}
GTFS = {
    "V01555.2": REF / "reference" / "ebv_v01555.2.gtf",
    "NC_007605.1": REF / "reference" / "ebv_nc007605.gtf",
}
_GENE_RE = re.compile(r'gene_name "([^"]+)"')

#: Observed in LCL2 with 807/725/329/229/224 supporting reads, and matching the
#: LMP2A exon boundaries in both packaged GTFs exactly. Identical in both
#: references: this block sits before the repeat array, at offset 0.
REAL_LMP2A_JUNCTIONS = [(273, 359), (459, 539), (952, 1025), (1197, 1279), (1496, 1573)]


def _patterns(path: Path):
    doc = yaml.safe_load(path.read_text())
    pats = doc.get("patterns") if isinstance(doc, dict) else doc
    if pats is None:
        for value in (doc or {}).values():
            if isinstance(value, list) and value and isinstance(value[0], dict):
                return value
    return pats


def _by_name(path: Path, name: str):
    for p in _patterns(path):
        if p.get("name") == name:
            return p
    return None


def _gene_spans(gtf: Path, contig: str | None = None):
    """gene -> (min_start, max_end, strand) for one contig.

    Filtering matters: the NC_007605 file also describes the EBV_DEL rescue
    contig, and merging the two coordinate systems produces a span that exists
    in neither.
    """
    out = {}
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            if contig is not None and f[0] != contig:
                continue
            m = _GENE_RE.search(f[8])
            if not m:
                continue
            s, e = int(f[3]), int(f[4])
            g = m.group(1)
            lo, hi, st = out.get(g, (s, e, f[6]))
            out[g] = (min(lo, s), max(hi, e), st)
    return out


@pytest.mark.parametrize("contig", sorted(SPLICE_REFS))
def test_bart_catchall_is_bounded_to_the_bart_locus(contig):
    """The catch-all must not reach far beyond BART itself.

    It CANNOT exclude antisense genes by coordinate: BART is physically nested
    inside BALF5/BALF4/BILF1/LF1 on the opposite strand, which is the defining
    feature of the locus. Motif is the discriminator there, pinned separately by
    `test_bart_catchall_requires_forward_splice_motif`.

    What it must not do is reach into unrelated territory. The original box ran
    120,000-155,000, fully containing 27 genes -- 19 minus-strand lytic -- while
    holding only 7 of BART's 37 exons.
    """
    pat = _by_name(SPLICE_REFS[contig], "BART_general_intra_region")
    if pat is None:
        pytest.skip("catch-all removed entirely, which also resolves this")
    lo, hi = pat["donor"]["range"]
    bart = _gene_spans(GTFS[contig], contig).get("BART")
    assert bart, f"{contig}: no BART gene in the GTF"
    b_lo, b_hi, _st = bart
    slack = (b_lo - lo) + (hi - b_hi)
    assert slack <= 2000, (
        f"{contig}: catch-all {lo}-{hi} overruns BART {b_lo}-{b_hi} by "
        f"{slack} bp of unrelated sequence."
    )

    # And it must not swallow whole genes that have nothing to do with BART,
    # i.e. ones that do not overlap the BART locus at all.
    spans = _gene_spans(GTFS[contig], contig)
    unrelated = sorted(
        g for g, (s, e, _st2) in spans.items()
        if g != "BART" and s >= lo and e <= hi and not (s <= b_hi and b_lo <= e)
    )
    assert not unrelated, (
        f"{contig}: catch-all fully contains {unrelated}, which do not overlap "
        "the BART locus at all."
    )


@pytest.mark.parametrize("contig", sorted(SPLICE_REFS))
def test_bart_catchall_actually_covers_bart(contig):
    """A box named for BART must at least reach the BART locus."""
    pat = _by_name(SPLICE_REFS[contig], "BART_general_intra_region")
    if pat is None:
        pytest.skip("catch-all removed entirely")
    lo, hi = pat["donor"]["range"]
    bart = _gene_spans(GTFS[contig], contig).get("BART")
    assert bart, f"{contig}: no BART gene in the GTF"
    b_lo, b_hi, _st = bart
    assert lo <= b_lo and hi >= b_hi, (
        f"{contig}: catch-all {lo}-{hi} does not cover BART {b_lo}-{b_hi}"
    )


@pytest.mark.parametrize("contig", sorted(SPLICE_REFS))
def test_bart_catchall_requires_forward_splice_motif(contig):
    """BART is '+'. A CT-AC (motif 2) junction is minus-strand and not BART.

    Motif is the one discriminator available here, because the classifier's
    membership test is deliberately strand-agnostic.
    """
    pat = _by_name(SPLICE_REFS[contig], "BART_general_intra_region")
    if pat is None:
        pytest.skip("catch-all removed entirely")
    motifs = pat.get("motif_expected")
    assert motifs, f"{contig}: catch-all has no motif_expected; it accepts either strand"
    assert 2 not in motifs, f"{contig}: catch-all accepts motif 2 (CT-AC, minus strand)"


@pytest.mark.parametrize("contig", sorted(SPLICE_REFS))
def test_lmp2a_pattern_sits_on_lmp2a(contig):
    """Its anchors must land in LMP2A, not 114 kb away in BGLF1."""
    pat = _by_name(SPLICE_REFS[contig], "LMP2A_canonical_splice")
    if pat is None:
        pytest.skip("pattern removed")
    # Proximity to an EXON, never to the gene span. LMP2A's exons wrap the
    # terminal repeat, so its span is 360-166,916 -- most of the genome. A span
    # test here passes for anchors 114 kb away, which is precisely the bug.
    exons = []
    with GTFS[contig].open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = _GENE_RE.search(f[8])
            if m and m.group(1) == "LMP2A":
                exons.append((int(f[3]), int(f[4])))
    assert exons, f"{contig}: no LMP2A exons"

    anchors = list(pat.get("donor", {}).get("anchors") or [])
    anchors += list(pat.get("acceptor", {}).get("anchors") or [])
    assert anchors, f"{contig}: LMP2A pattern has no concrete anchors"
    stray = [a for a in anchors
             if not any(s - 3000 <= a <= e + 3000 for s, e in exons)]
    spans = _gene_spans(GTFS[contig], contig)
    assert not stray, (
        f"{contig}: LMP2A anchors {stray} are not near any LMP2A exon. "
        "Occupants of those coordinates: "
        + str(sorted({g for g, (s, e, _) in spans.items()
                      for a in stray if s <= a <= e}))
    )


def test_real_lmp2a_junctions_are_classified_as_latency():
    """The junctions that carry hundreds of reads must set lmp2a_active.

    Before the fix these returned `no_latency_junctions` with every flag off,
    so the splice channel was blind to a latency II marker while a dormant
    pattern pointed at a lytic gene.
    """
    from rebveal.splice import get_default_classifier

    clf = get_default_classifier()
    jc = "|".join(f"{d}-{a}" for d, a in REAL_LMP2A_JUNCTIONS)
    result = clf.classify_cell(jc).to_dict()
    assert result.get("lmp2a_active") is True, (
        f"real LMP2A junctions did not set lmp2a_active; got "
        f"junction_latency={result.get('junction_latency')}, "
        f"flags on={sorted(k for k, v in result.items() if v is True)}"
    )
