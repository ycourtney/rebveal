"""Task 4A: wire the splice-certain tier into the standard `rebveal run` path.

Before this task, the Phase-3 splice-certain tier and EBNA1 splice
corroboration were DEAD on the standard pipeline: `_call_internal.py` reads
splice junctions from `<outdir>/splice/splice_scanner.csv`
(``CFG['splice_scanner_csv']``), but no `run_pipeline` stage ever produced
that file, so `HAS_SPLICE_SCANNER` was always False and the splice-certain
tier contributed zero cells in production. Meanwhile `align` already builds
an `ebv_only.bam` (see cli.py's `align` command) that nothing downstream
consumed.

This file has two tests:

1. ``test_splice_scan_stage_fires_end_to_end`` -- drives the REAL
   ``rebveal._run.run_pipeline`` (STAR stubbed, same as
   ``tests/test_run.py``'s existing end-to-end tests) against a synthetic
   `ebv_only.bam` containing one canonical, anchored, out-of-polyC EBNA2
   splice read, and asserts a T3-negative cell (zero EBV UMI evidence)
   reaches ``positive_cells.csv`` with ``tier=splice`` -- WITHOUT hand-
   writing `splice_scanner.csv`. The new splice-scan stage itself is not
   stubbed; if it were removed (or produced nothing), this test would fail.
2. ``test_min_m_bp_anchor_guard`` -- a direct unit test of
   ``extract_splice_junctions``'s ``MIN_M_BP=20`` anchor guard, which
   previously had zero repo coverage.
"""
from __future__ import annotations

import csv
import gzip
from pathlib import Path

import numpy as np
import pysam
from scipy.io import mmwrite
from scipy.sparse import csc_matrix

from rebveal._splice_scan import CONTIG_NAME, MIN_M_BP, extract_splice_junctions

# ---------------------------------------------------------------------------
# Shared: a real canonical (GT-AG) EBNA2 W-repeat -> acceptor splice junction.
# ---------------------------------------------------------------------------
# Verified directly against the packaged NC_007605.fna: a CIGAR N-gap whose
# 0-based `intron_start` is 5002 and whose 0-based (exclusive-end)
# `intron_end` is 36097 has donor dinucleotide "GT" and acceptor
# dinucleotide "AG" -- genuinely canonical, not just hand-asserted. 5002
# falls inside the `W_to_EBNA2_acceptor` pattern's donor range [0, 11000]
# (rebveal/splice/references/nc_007605.yaml) and 36097 is an exact acceptor
# anchor of that same pattern (tol=30), so a real scan of this read sets
# `ebna2_active` and `n_latency_junctions=1` -- clear of the EBNA2 polyC
# low-complexity window (NC_007605 36401-36522).
_DONOR_0BASED = 5002
_ACCEPTOR_0BASED = 36097
_FLANK = 30  # comfortably above MIN_M_BP=20


def _write_ebv_only_bam(bam_path: Path, barcode: str) -> None:
    """Write a 1-read BAM: one canonical, anchored EBNA2 splice read tagged
    with `barcode`, on the real NC_007605.1 contig."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CONTIG_NAME, "LN": 171_823}],
    }
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        seg = pysam.AlignedSegment(bam.header)
        seg.query_name = "read_ebna2_splice"
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = _DONOR_0BASED - _FLANK
        seg.mapping_quality = 255
        intron_len = _ACCEPTOR_0BASED - _DONOR_0BASED
        seg.cigartuples = [(0, _FLANK), (3, intron_len), (0, _FLANK)]
        seg.query_sequence = "A" * (2 * _FLANK)
        seg.query_qualities = [30] * (2 * _FLANK)
        seg.set_tag("CB", barcode)
        seg.set_tag("CR", barcode)
        bam.write(seg)
    pysam.index(str(bam_path))


def _write_solo(d: Path, genes, barcodes, dense) -> None:
    d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / "features.tsv.gz", "wt") as f:
        for g in genes:
            f.write(f"E_{g}\t{g}\tGene Expression\n")
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f:
        for b in barcodes:
            f.write(b + "\n")
    # NOTE: pass the ".mtx" extension explicitly -- scipy >=1.12's mmwrite no
    # longer appends it automatically (see test_call_ebna_guard.py's
    # docstring for the same environment quirk; tests/test_run.py's own
    # `_write_solo` helper predates that scipy bump and is one of this
    # repo's 3 known pre-existing STAR/scipy-env failures, unrelated to
    # this task -- writing the extension explicitly here sidesteps it).
    mmwrite(str(d / "matrix.mtx"), csc_matrix(np.array(dense)))


_N_BACKGROUND = 200


def test_splice_scan_stage_fires_end_to_end(tmp_path, monkeypatch):
    """T3-negative, splice-certain-only cell must reach positive_cells.csv
    tagged tier=splice, via the REAL splice-scan stage inside run_pipeline
    -- no hand-written splice_scanner.csv anywhere in this test."""
    import rebveal._run as R

    out = tmp_path / "out"

    def fake_align(r1, r2, star_index, whitelist, out_dir, umi_len=12, **kwargs):
        # Mirrors the REAL `align` stage's two outputs (see cli.py's
        # `align` command): the STARsolo matrix AND `ebv_only.bam`.
        solo = Path(out_dir) / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
        _write_solo(
            solo,
            ["EBER1", "EBER2", "LMP1"],
            ["SEED0-1", "SEED1-1", "SEED2-1"],
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        )
        _write_ebv_only_bam(Path(out_dir) / "ebv_only.bam", "TARGET")

    monkeypatch.setattr(R, "_extract", lambda *a, **k: None)
    monkeypatch.setattr(R, "_align", fake_align)
    # Deliberately NOT stubbing `_splice_scan` / `rebveal._splice_scan` --
    # that is the exact gap this task closes. If the splice-scan stage were
    # removed from run_pipeline (or a no-op stub were substituted here),
    # `splice/splice_scanner.csv` would never be produced and this test
    # would fail at the `scanner_csv.exists()` assertion below.

    out.mkdir(parents=True)

    # Pre-populate ncount/metadata directly so the marker-based `annotate`
    # stage is skipped (same coverage-based skip check
    # `test_run_skips_completed_stage` in test_run.py already exercises) --
    # no CellRanger filtered_feature_bc_matrix fixture needed. Every
    # barcode is marked a B cell directly; TARGET carries ZERO EBV UMI
    # evidence (absent from the solo matrix), so it cannot possibly be
    # T3-called -- its only route to positive_cells.csv is the splice tier.
    bcs = ["TARGET"] + [f"BG{i:03d}" for i in range(_N_BACKGROUND)] + ["SEED0", "SEED1", "SEED2"]
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "nCount_RNA"])
        for bc in bcs:
            w.writerow(["S1", bc, 5000])
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for bc in bcs:
            w.writerow([f"S1_{bc}", "TRUE"])

    cfg = {
        "output_dir": str(out),
        "enriched": True,
        "star_index": "unused",
        "whitelist": "unused",
        "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "cellranger_unused")}],
        "pipeline": {"fdr_t3": 0.01, "fdr_t4": 0.01, "min_latency_umi": 2,
                     "restrict_to_bcells": True, "paired": False},
        "latency_genes": ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1"],
        "lytic_genes": ["BZLF1"],
    }

    R.run_pipeline(cfg, force=False)

    # --- The splice-scan stage must have produced the scanner CSV for real.
    scanner_csv = out / "splice" / "splice_scanner.csv"
    assert scanner_csv.exists(), "splice-scan stage must produce splice_scanner.csv"
    with open(scanner_csv, newline="") as f:
        scanner_rows = {row["cell_key"]: row for row in csv.DictReader(f)}
    assert "S1_TARGET" in scanner_rows, "TARGET's canonical splice read must be scanned"
    assert int(scanner_rows["S1_TARGET"]["canonical_spliced"]) >= 1
    assert scanner_rows["S1_TARGET"]["junction_coords"] == \
        f"{_DONOR_0BASED}-{_ACCEPTOR_0BASED}"

    # --- The splice-certain tier must have actually fired end-to-end.
    with open(out / "positive_cells.csv", newline="") as f:
        rows = {row["barcode"]: row for row in csv.DictReader(f)}
    assert "TARGET" in rows, "splice-certain T3-negative cell must reach positive_cells.csv"
    assert rows["TARGET"]["tier"] == "splice"
    assert rows["TARGET"]["ebna2_active"] == "True"
    assert rows["TARGET"]["n_latency_junctions"] == "1"


def test_splice_scan_stage_skipped_when_bam_missing(tmp_path, monkeypatch):
    """If a sample's `ebv_only.bam` is missing (e.g. align was stubbed to a
    no-op, as in several existing test_run.py fixtures), the splice-scan
    stage must not raise -- it should write an empty (header-only) CSV and
    let the rest of the pipeline proceed."""
    from rebveal._splice_scan import run_splice_scan

    out_csv = tmp_path / "splice" / "splice_scanner.csv"
    n = run_splice_scan([("S1", str(tmp_path / "does_not_exist.bam"))], str(out_csv))
    assert n == 0
    assert out_csv.exists()
    with open(out_csv, newline="") as f:
        assert csv.DictReader(f).fieldnames is not None


# ---------------------------------------------------------------------------
# MIN_M_BP=20 anchor guard (previously zero repo coverage)
# ---------------------------------------------------------------------------


class _FakeRead:
    """Minimal stand-in for a pysam.AlignedSegment -- extract_splice_junctions
    only touches `.cigartuples`, `.reference_start`, and `.is_reverse`."""

    def __init__(self, cigartuples, reference_start=0, is_reverse=False):
        self.cigartuples = cigartuples
        self.reference_start = reference_start
        self.is_reverse = is_reverse


def test_min_m_bp_anchor_guard_rejects_short_flank():
    """A read whose flanking M block is < MIN_M_BP=20 must yield NO
    junction, even though the N-gap itself would otherwise qualify
    (>= MIN_N_GAP=500)."""
    ref_seq = "N" * 2000  # canonical check is irrelevant -- the anchor
    # guard must reject this before check_splice_site is ever consulted.
    short_flank = MIN_M_BP - 5
    assert short_flank > 0
    read = _FakeRead([(0, short_flank), (3, 600), (0, 30)])
    assert extract_splice_junctions(read, ref_seq) == []


def test_min_m_bp_anchor_guard_accepts_min_length_flank():
    """A read with exactly MIN_M_BP=20 flanking on both sides must yield
    exactly one junction (with the real canonical GT-AG check also passing,
    as a bonus signal that the guard doesn't just admit garbage)."""
    intron_start = 1000
    gap_len = 600
    intron_end = intron_start + gap_len
    ref_seq = (
        "A" * intron_start
        + "GT"
        + "N" * (gap_len - 4)
        + "AG"
        + "A" * 100
    )
    reference_start = intron_start - MIN_M_BP
    read = _FakeRead([(0, MIN_M_BP), (3, gap_len), (0, MIN_M_BP)],
                     reference_start=reference_start)
    junctions = extract_splice_junctions(read, ref_seq)
    assert len(junctions) == 1
    j = junctions[0]
    assert j["left_m"] == MIN_M_BP and j["right_m"] == MIN_M_BP
    assert j["intron_start"] == intron_start
    assert j["intron_end"] == intron_end
    assert j["is_canonical"] is True
    assert j["splice_type"] == "GT-AG"
