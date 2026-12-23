"""Tests for the hyb-capture splice-certainty caller (``_capture_splice``).

Builds a tiny synthetic NC_007605-like BAM with hand-placed CIGAR ``N`` gaps
and asserts that:

1. a read whose junction exactly matches a catalog entry (LMP1_intron1,
   168,508 -> 168,583) makes its cell splice-certain EBV+;
2. a long-range non-catalog junction (48,000 -> 90,000, a template-switch
   chimera) is ignored and does not call its cell;
3. a junction 50 bp off a real catalog site does NOT match (outside ``tol``);
4. an origin-wrapping read (LMP2A intron 1) is recognized via the wrap rule.

Coordinate note: for an ``N`` op of length L starting at 0-based ``ref_pos``,
the caller reports the 1-based inclusive intron as ``[ref_pos+1, ref_pos+L]``.
So to place a junction at donor D / acceptor A (1-based inclusive) we emit an
``N`` of length ``A - D + 1`` starting at 0-based ``D - 1``.
"""
from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from rebveal._capture_splice import call_splice_certain

GENOME_LEN = 171_823
CONTIG = "NC_007605"
FLANK = 30  # flanking M block, comfortably above MIN_M_BP (20)


def _add_read(bam, name, cell, donor, acceptor):
    """Append a spliced read whose junction is donor..acceptor (1-based incl.)."""
    intron_len = acceptor - donor + 1
    ref_start = (donor - 1) - FLANK  # so the left M block ends right before donor
    seg = pysam.AlignedSegment(bam.header)
    seg.query_name = name
    seg.flag = 0
    seg.reference_id = 0
    seg.reference_start = ref_start
    seg.mapping_quality = 255
    seg.cigartuples = [(0, FLANK), (3, intron_len), (0, FLANK)]
    seg.query_sequence = "A" * (2 * FLANK)
    seg.query_qualities = [30] * (2 * FLANK)
    seg.set_tag("CB", cell)
    bam.write(seg)


@pytest.fixture()
def synthetic_bam(tmp_path: Path) -> str:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CONTIG, "LN": GENOME_LEN}],
    }
    bam_path = tmp_path / "capture.bam"
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        # Written in coordinate order so the BAM is sortable/indexable.
        # 4. origin-wrap: linear N-gap runs ~acceptor(57)+1 -> ~donor(166459)-1.
        _add_read(bam, "read_wrap", "CELL_WRAP", donor=58, acceptor=166_458)
        # 2. long-range chimera, no catalog entry near either endpoint.
        _add_read(bam, "read_chimera", "CELL_CHIMERA", donor=48_000, acceptor=90_000)
        # 1. exact LMP1_intron1 match.
        _add_read(bam, "read_lmp1", "CELL_LMP1", donor=168_508, acceptor=168_583)
        # 3. 50 bp off the LMP1_intron1 site.
        _add_read(bam, "read_off", "CELL_OFF", donor=168_558, acceptor=168_633)
    pysam.index(str(bam_path))
    return str(bam_path)


def test_exact_catalog_match_calls_cell(synthetic_bam):
    result = call_splice_certain(synthetic_bam, tol=5)
    assert "CELL_LMP1" in result, "exact catalog junction must be splice-certain EBV+"
    names = {m["name"] for m in result["CELL_LMP1"]}
    assert "LMP1_intron1" in names
    lmp1 = next(m for m in result["CELL_LMP1"] if m["name"] == "LMP1_intron1")
    assert lmp1["gene"] == "LMP1"
    assert lmp1["reads"] == 1


def test_long_range_chimera_ignored(synthetic_bam):
    result = call_splice_certain(synthetic_bam, tol=5)
    assert "CELL_CHIMERA" not in result, "non-catalog junction must not call a cell"


def test_near_miss_outside_tol_not_matched(synthetic_bam):
    result = call_splice_certain(synthetic_bam, tol=5)
    assert "CELL_OFF" not in result, "junction 50 bp off a catalog site must not match"


def test_origin_wrapping_junction_matched(synthetic_bam):
    result = call_splice_certain(synthetic_bam, tol=5)
    assert "CELL_WRAP" in result, "origin-wrapping LMP2A junction must be recognized"
    names = {m["name"] for m in result["CELL_WRAP"]}
    assert "LMP2A_intron1" in names


def test_three_mandatory_cases(synthetic_bam):
    """The three required synthetic cases, as one summary assertion."""
    result = call_splice_certain(synthetic_bam, tol=5)
    assert "CELL_LMP1" in result          # (1) catalog match -> called
    assert "CELL_CHIMERA" not in result   # (2) long-range chimera -> ignored
    assert "CELL_OFF" not in result       # (3) off-by-50 -> no match


# ---------------------------------------------------------------------------
# Catalog supplement merge: the leader->EBNA2 junction the base catalog lacks.
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[1]
SUPPLEMENT = (REPO_ROOT / "src" / "rebveal" / "reference"
              / "ebv_nc007605_splice_catalog_supplement.yaml")


@pytest.fixture()
def ebna2_bam(tmp_path: Path) -> str:
    """A read spanning the leader->EBNA2 junction (donor 35712, acceptor 36097)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": CONTIG, "LN": GENOME_LEN}]}
    path = tmp_path / "ebna2.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        _add_read(bam, "read_ebna2", "CELL_EBNA2", donor=35_712, acceptor=36_097)
    pysam.index(str(path))
    return str(path)


def test_ebna2_junction_needs_supplement(ebna2_bam):
    """Base catalog is blind to EBNA2; the supplement makes the cell callable."""
    base_only = call_splice_certain(ebna2_bam, tol=5)
    assert "CELL_EBNA2" not in base_only, "base catalog must not know EBNA2"

    with_supp = call_splice_certain(ebna2_bam, tol=5, supplement_path=str(SUPPLEMENT))
    assert "CELL_EBNA2" in with_supp, "supplement must make EBNA2 splice-certain"
    names = {m["name"] for m in with_supp["CELL_EBNA2"]}
    assert "EBNA2_leader_join" in names
