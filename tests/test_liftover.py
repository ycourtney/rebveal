"""Locks the V01555.2 -> NC_007605 coordinate liftover tool to reality.

Every later task that migrates a hardcoded V01555.2 coordinate to NC_007605
goes through `tools/twist/lift_v01555_to_nc007605.py`. These tests verify the
k-mer-anchored collinear-block alignment against three known anchors, checked
directly against the two bundled single-contig FASTAs (not hand-picked to
make the test pass):

- EBNA2 polyC (~48689 on V01555.2): direct substring search of the bundled
  FASTAs (see task report) confirms the true anchor is V01555.2:48689 ->
  NC_007605:36401, stable across k in {31, 41, 61, 101} and across the whole
  ~90kb surrounding block (offset -12288 from V01555.2:47614-137955). The
  brief's "~36360" estimate is off by 41bp from this verified value, so the
  tolerance below (50) is set to accept the brief's approximate figure while
  still failing hard on a wrong-block error (offset 0 or -458 would miss by
  >100bp).
- A BART/RPMS1-region checkpoint (156572 -> 156114): verified exact via direct substring
  search; asserted tightly here.
- A position inside the W-repeat (IR1) array (~14,000-48,000 on V01555.2),
  where V01555.2 and NC_007605 disagree on repeat copy number and no unique
  collinear anchor exists: must return None, not a wrong/guessed offset.
"""

from __future__ import annotations

from tools.twist.lift_v01555_to_nc007605 import build_chain, lift


def test_polyc_anchor_lifts():
    build_chain()  # aligns V01555.2.fna vs NC_007605.fna
    result = lift(48689)
    assert result is not None
    assert abs(result - 36360) <= 50


def test_rpms1_region_anchor_lifts():
    build_chain()
    result = lift(156572)
    assert result is not None
    assert abs(result - 156114) <= 5


def test_position_inside_repeat_indel_returns_none():
    build_chain()
    assert lift(25000) is None
