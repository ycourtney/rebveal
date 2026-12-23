"""Tests for the hyb-capture counting-sensitivity tier (``_capture_counts``).

The load-bearing property on TWIST data is *specificity*: an ambient-level cell
(including a "non-B-like" cell that carries only the ambient floor) must NOT be
called, while a cell whose unique-map EBV UMI count is clearly above the
empty-droplet null MUST be called.

Synthetic setup:
  - ``empty_umi``: an ambient distribution, mostly 0-2 UMIs (the null floor).
  - ``cell_umi``:
      (a) ``enriched``   -> far above the null  -> MUST be called;
      (b) ``ambient``    -> at the ambient level -> MUST NOT be called;
      (c) ``nonb_ambient`` -> a non-B-like cell at the ambient level (the
          historical TWIST false positive) -> MUST NOT be called.
The FDR-passing set must be exactly {``enriched``}.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pysam
import pytest

from rebveal._capture_counts import (
    _masked_fraction,
    _parse_bed_intervals,
    call_counts_over_null,
    count_unique_ebv_umis,
)

CONTIG = "NC_007605.1"
GENOME_LEN = 171_823
# The EBNA2 polyproline low-complexity island (0-based half-open), as emitted
# by tools/twist/make_lowcomplexity_bed.py.
EBNA2_MASK = (36_387, 36_516)


def _ambient_null(seed: int = 42, n: int = 4000) -> list[int]:
    """A realistic ambient floor: mostly 0-2 unique EBV UMIs per empty droplet."""
    rng = np.random.default_rng(seed)
    # low-rate Poisson floor -> the vast majority are 0-2
    return rng.poisson(0.6, size=n).astype(int).tolist()


def test_enriched_called_ambient_not():
    """Enriched cell called; both ambient-level cells (incl. non-B-like) not."""
    empty_umi = _ambient_null()

    cell_umi = {
        "enriched": 40,       # far above the ~0.6 ambient floor
        "ambient": 1,         # at the ambient level
        "nonb_ambient": 2,    # non-B-like, still just ambient
    }

    called = call_counts_over_null(cell_umi, empty_umi, fdr=0.01)

    assert set(called.keys()) == {"enriched"}
    assert called["enriched"]["umi"] == 40
    assert called["enriched"]["fdr"] < 0.01
    assert called["enriched"]["expected_null"] > 0


def test_ambient_cell_never_called_even_with_high_depth():
    """A high-depth non-B-like cell at the ambient count must stay uncalled.

    This is the TWIST specificity trap: naive thresholds flag deep cells that
    merely carry more ambient molecules. With depth supplied, the null scales
    with depth, so a deep ambient cell is held to a higher expectation and is
    not called.
    """
    empty_umi = _ambient_null()
    cell_umi = {
        "enriched": 40,
        "deep_nonb": 3,   # slightly elevated but only because it is deep
    }
    ncount = {
        "enriched": 5000,
        "deep_nonb": 30000,  # 6x median depth
    }
    called = call_counts_over_null(cell_umi, empty_umi, ncount=ncount, fdr=0.01)
    assert set(called.keys()) == {"enriched"}


def test_all_ambient_yields_no_calls():
    """A cohort of purely ambient-level cells produces zero calls (specificity)."""
    empty_umi = _ambient_null()
    rng = np.random.default_rng(7)
    cell_umi = {f"c{i}": int(v) for i, v in enumerate(rng.poisson(0.6, size=200))}
    called = call_counts_over_null(cell_umi, empty_umi, fdr=0.01)
    assert called == {}


def test_multiple_enriched_all_called():
    """Two clearly-enriched cells among ambient noise are both recovered."""
    empty_umi = _ambient_null()
    cell_umi = {
        "hit1": 25,
        "hit2": 60,
        "amb1": 1,
        "amb2": 0,
        "amb3": 2,
    }
    called = call_counts_over_null(cell_umi, empty_umi, fdr=0.01)
    assert set(called.keys()) == {"hit1", "hit2"}


def test_empty_inputs():
    """Degenerate inputs are handled without error."""
    assert call_counts_over_null({}, [1, 2, 3]) == {}
    # no empties -> floored ambient rate, a big count still calls out
    called = call_counts_over_null({"x": 50}, [], fdr=0.01)
    assert "x" in called


def test_return_shape():
    """Returned records carry the documented keys."""
    empty_umi = _ambient_null()
    called = call_counts_over_null({"enriched": 40, "amb": 1}, empty_umi, fdr=0.01)
    rec = called["enriched"]
    assert set(rec.keys()) == {"umi", "expected_null", "pval", "fdr"}


# ---------------------------------------------------------------------------
# count_unique_ebv_umis: low-complexity mask (the EBNA2 polyC artifact defense)
# ---------------------------------------------------------------------------
def _write_bam(tmp_path: Path, reads: list[tuple]) -> str:
    """reads: (name, cell, umi, ref_start0, match_len). All MAPQ255, one M block."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": CONTIG, "LN": GENOME_LEN}]}
    path = str(tmp_path / "counts.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for name, cell, umi, rs, ml in sorted(reads, key=lambda r: r[3]):
            seg = pysam.AlignedSegment(bam.header)
            seg.query_name = name
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = rs
            seg.mapping_quality = 255
            seg.cigartuples = [(0, ml)]  # single M block
            seg.query_sequence = "A" * ml
            seg.query_qualities = [30] * ml
            seg.set_tag("CB", cell)
            seg.set_tag("UB", umi)
            bam.write(seg)
    pysam.index(path)
    return path


def _mini_gtf(tmp_path: Path) -> str:
    """One gene spanning the EBNA2 region so every test read is assignable."""
    path = str(tmp_path / "mini.gtf")
    with open(path, "w") as f:
        f.write(f'{CONTIG}\tt\texon\t30000\t42000\t.\t+\t.\t'
                f'gene_id "EBNA2"; gene_name "EBNA2";\n')
    return path


@pytest.fixture()
def counts_bam(tmp_path: Path) -> str:
    # cellA: one read fully inside the mask (artifact), one clean read outside.
    # cellB: one read straddling the mask edge but mostly outside (kept).
    return _write_bam(tmp_path, [
        ("inside", "cellA", "UMI_INSIDE", 36_400, 60),   # span 36400-36460, 100% masked
        ("outside", "cellA", "UMI_OUTSIDE", 40_000, 60),  # span 40000-40060, 0% masked
        ("edge", "cellB", "UMI_EDGE", 36_480, 100),       # span 36480-36580, 36/100 masked
    ])


def test_masked_fraction_math():
    spans = [EBNA2_MASK]
    assert _masked_fraction(36_400, 36_460, spans) == 1.0        # fully inside
    assert _masked_fraction(40_000, 40_060, spans) == 0.0        # outside
    assert _masked_fraction(36_480, 36_580, spans) == pytest.approx(36 / 100)


def test_mask_drops_inside_keeps_outside(counts_bam, tmp_path):
    gtf = _mini_gtf(tmp_path)
    mask = {CONTIG: [EBNA2_MASK]}
    cell_umi, per_gene = count_unique_ebv_umis(counts_bam, gtf, mask_intervals=mask)
    # cellA's inside read is dropped; only its outside UMI remains.
    assert cell_umi.get("cellA") == 1
    assert per_gene["cellA"]["EBNA2"] == 1
    # cellB's edge read is mostly outside the mask (36%) -> kept.
    assert cell_umi.get("cellB") == 1


def test_mask_none_is_byte_identical(counts_bam, tmp_path):
    gtf = _mini_gtf(tmp_path)
    unmasked, _ = count_unique_ebv_umis(counts_bam, gtf)  # default mask_intervals=None
    # all three reads counted: cellA has 2 distinct UMIs, cellB has 1.
    assert unmasked.get("cellA") == 2
    assert unmasked.get("cellB") == 1


def test_parse_bed_intervals(tmp_path):
    bed = tmp_path / "lc.bed"
    bed.write_text(f"{CONTIG}\t36387\t36516\n{CONTIG}\t8335\t8349\n")
    parsed = _parse_bed_intervals(str(bed))
    assert parsed[CONTIG] == [(8335, 8349), (36387, 36516)]  # sorted


# ---------------------------------------------------------------------------
# capture_call_sample: mask_bed default wiring (Task 2.2)
#
# Before this task, `capture_call_sample`'s `mask_bed` parameter defaulted to
# None -- the counting tier's low-complexity defense above existed but was
# never actually wired on for the hyb-capture pipeline (`_run._capture_call`
# never passed it). This section proves the default is now
# HYB_LOWCOMPLEXITY_BED: a cell whose only reads fall entirely inside the
# EBNA2 polyC island is dropped by default, while a cell with reads outside
# the island is unaffected -- and passing mask_bed=None explicitly still
# restores the old (unmasked) behavior for tests/legacy callers.
# ---------------------------------------------------------------------------
def test_capture_call_sample_default_mask_drops_inside_keeps_outside(tmp_path):
    from rebveal._capture_mode import capture_call_sample

    gtf = _mini_gtf(tmp_path)
    bam = _write_bam(tmp_path, [
        (f"in{i}", "cellA", f"INUMI{i}", 36_400, 60) for i in range(5)
    ] + [
        (f"out{i}", "cellB", f"OUTUMI{i}", 40_000, 60) for i in range(5)
    ])

    # mask_bed=None (legacy/off): both cells' reads are counted in full ->
    # both are clearly above the (empty) ambient null -> both called.
    _, count_off = capture_call_sample(
        "S1", bam, {"cellA", "cellB"}, fdr=0.5, feature_gtf=gtf, mask_bed=None,
    )
    assert count_off.get("S1_cellA", {}).get("umi") == 5
    assert count_off.get("S1_cellB", {}).get("umi") == 5

    # Default mask_bed (now HYB_LOWCOMPLEXITY_BED, not None): cellA's 5 UMIs
    # are entirely inside the EBNA2 polyC island -> dropped -> zero signal ->
    # never called. cellB's UMIs sit outside the island -> unaffected ->
    # still called.
    _, count_default = capture_call_sample(
        "S1", bam, {"cellA", "cellB"}, fdr=0.5, feature_gtf=gtf,
    )
    assert "S1_cellA" not in count_default, (
        "a cell whose reads are entirely inside the low-complexity mask was "
        "called -- capture_call_sample's mask_bed default is not wired on"
    )
    assert count_default.get("S1_cellB", {}).get("umi") == 5


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
