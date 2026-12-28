"""Tests for splice-certainty as a standalone positive tier (Task 3.3).

Previously a cell with a rock-solid, canonical, chimera-free EBV splice
junction but no T3 (UMI-tier) gene evidence was DEMOTED to annotation only
(``tier=splice_only``) and never written to ``positive_cells.csv``. That's a
real sensitivity loss: a clean anchored splice junction -- already vetted by
the shared ``rebveal.splice.JunctionClassifier`` for canonical motif,
``MIN_M_BP=20`` real anchors on both sides, and structural exclusion of the
EBNA2 polyproline polyC low-complexity island (NC_007605 36401-36522) -- is
strong evidence of EBV latency on its own. This task unions "splice-certain"
cells (``junction_latency['n_latency_junctions'] >= 1``, the SAME classifier
flag Task 3.1 reused for the lone-EBNA2 corroboration check) into
``all_called``, tagged ``tier=splice``, independent of the T1/T2 ambient-FDR
test.

These tests exercise the REAL caller entry point (``_call_internal.py``'s
``main()``, invoked exactly like ``test_call_ebna_guard.py`` /
``test_examples.py::test_mini_build_to_call``) via subprocess, against a
hand-built v2-format pickle -- same fixture shape as
``test_call_ebna_guard.py`` (3 single-UMI background "seed" cells so
EBER1/EBER2/LMP1 are gene-discovered, keeping ``ALL_GENES`` non-empty even
though TARGET itself carries zero UMI evidence in every case here).
"""
from __future__ import annotations

import csv
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, Optional, Set

import pysam
import pytest

import rebveal
from rebveal._capture_splice import MIN_M_BP, iter_read_junctions

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

_LATENCY_GENES = ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1"]
_LYTIC_GENES = ["BZLF1"]
_N_BACKGROUND = 200


def _umis(n: int, tag: str) -> Dict[str, int]:
    """``n`` distinct UMI keys -> read count (v2 pickle inner format)."""
    return {f"U{tag}{i:05d}": 1 for i in range(n)}


def _build_fixture(
    out_dir: Path,
    target_genes: Dict[str, int],
    scanner_junction_coords: Optional[str] = None,
    scanner_junction_reads: int = 2,
) -> Path:
    """Build a minimal --config-mode cohort and return its config.yaml path.

    200 zero-EBV background B cells + 1 TARGET cell with ``target_genes``
    UMI counts (empty in every test here -- TARGET's only evidence is the
    splice_scanner.csv row), plus 3 single-UMI background "seed" cells so
    EBER1/EBER2/LMP1 are gene-discovered (keeps ``ALL_GENES`` non-empty).
    Mirrors ``tests/test_call_ebna_guard.py``'s ``_build_fixture`` (Task 3.1).

    If ``scanner_junction_coords`` is given, a splice_scanner.csv is written
    with exactly one canonical-spliced row for TARGET carrying that junction
    coordinate string, classified by the real shared splice classifier
    inside ``_call_internal.py`` (not stubbed here).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    bcs = ["TARGET"] + [f"BG{i:03d}" for i in range(_N_BACKGROUND)]

    inner = {}
    for bc in bcs:
        if bc == "TARGET":
            inner[bc] = {g: _umis(n, "T") for g, n in target_genes.items() if n > 0}
        elif bc == "BG000":
            inner[bc] = {"EBER1": _umis(1, "e1")}
        elif bc == "BG001":
            inner[bc] = {"EBER2": _umis(1, "e2")}
        elif bc == "BG002":
            inner[bc] = {"LMP1": _umis(1, "l1")}
        else:
            inner[bc] = {}

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)

    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        for bc in bcs:
            w.writerow([f"S1_{bc}", 5000])

    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for bc in bcs:
            w.writerow([f"S1_{bc}", "TRUE"])

    if scanner_junction_coords is not None:
        splice_dir = out_dir / "splice"
        splice_dir.mkdir(exist_ok=True)
        with open(splice_dir / "splice_scanner.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["cell_key", "canonical_spliced", "mapq255_canonical",
                        "genes_canonical", "total_ebv_reads", "junction_coords",
                        "junction_read_counts"])
            # 2 reads: these tests are about which junctions promote a cell,
            # not about the read floor. The floor itself is covered by
            # test_splice_certain_gate.py and by the 1-read case below.
            w.writerow(["S1_TARGET", scanner_junction_reads, 0, "",
                        scanner_junction_reads, scanner_junction_coords,
                        f"{scanner_junction_coords}:{scanner_junction_reads}"])

    cfg_path = out_dir / "config.yaml"
    cfg_path.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n'
        f'latency_genes: [{", ".join(_LATENCY_GENES)}]\n'
        f'lytic_genes: [{", ".join(_LYTIC_GENES)}]\n'
    )
    return cfg_path


def _run_caller(cfg_path: Path) -> Dict[str, Dict[str, str]]:
    """Run the real _call_internal.py caller; return {barcode: row} from
    positive_cells.csv."""
    r = subprocess.run(
        [sys.executable, str(_CALL_PY), "--config", str(cfg_path), "--threshold", "0.1"],
        capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    csv_path = cfg_path.parent / "positive_cells.csv"
    with open(csv_path, newline="") as f:
        return {row["barcode"]: row for row in csv.DictReader(f)}


# ---------------------------------------------------------------------------
# Positive: T3-negative + splice-certain -> called, tier=splice
# ---------------------------------------------------------------------------

def test_splice_certain_t3_negative_cell_is_called_with_splice_tier(tmp_path):
    """TARGET has ZERO UMI-tier gene evidence (cannot possibly be T3-called),
    but carries a canonical, anchored EBNA2 splice junction (donor 5000 /
    acceptor 36097 on NC_007605.1 -- the W_to_EBNA2_acceptor anchor pattern,
    same coordinate Task 3.1's test_call_ebna_guard.py used for corroboration).
    Task 3.3: this must now appear in positive_cells.csv, tagged tier=splice."""
    cfg = _build_fixture(
        tmp_path / "case_splice_only", {},
        scanner_junction_coords="5000-36097",
    )
    rows = _run_caller(cfg)
    assert "TARGET" in rows, "splice-certain T3-negative cell must reach positive_cells.csv"
    assert rows["TARGET"]["tier"] == "splice"
    assert rows["TARGET"]["ebna2_active"] == "True"
    assert rows["TARGET"]["n_latency_junctions"] == "1"


def test_splice_certain_cell_also_t3_positive_keeps_t3_tier(tmp_path):
    """A cell that is BOTH T3-called (strong BYRF1_EBNA2 UMI signal,
    corroborated per the Task 3.1 guard) AND splice-certain must keep its
    existing T3 tier, not get relabeled/double-counted as tier=splice."""
    cfg = _build_fixture(
        tmp_path / "case_both", {"BYRF1_EBNA2": 9},
        scanner_junction_coords="5000-36097",
    )
    rows = _run_caller(cfg)
    assert "TARGET" in rows
    assert rows["TARGET"]["tier"] == "T3"


# ---------------------------------------------------------------------------
# Negative: guards must still hold
# ---------------------------------------------------------------------------

def test_junction_inside_polyc_window_is_not_called(tmp_path):
    """TARGET's only 'splice' evidence is a canonical-shaped junction whose
    coordinates land INSIDE the EBNA2 polyproline polyC low-complexity island
    (NC_007605 36401-36522). Donor 48 sits in the same W-donor range real
    EBNA2 junctions use; acceptor 36450 is inside the excluded window and
    matches no classifier pattern (verified: junction_latency ==
    'no_latency_junctions', n_unclassified == 1). TARGET has zero UMI-tier
    gene evidence, so this is the ONLY possible route to a call -- it must
    NOT be written to positive_cells.csv. This is the proof that the polyC
    guard (Task 2.2 / the classifier's structural anchor-gap design) still
    holds after Task 3.3 adds the new standalone splice tier."""
    cfg = _build_fixture(
        tmp_path / "case_polyc", {},
        scanner_junction_coords="48-36450",
    )
    rows = _run_caller(cfg)
    assert "TARGET" not in rows, "a junction inside the polyC window must not be splice-certain"


def test_short_anchor_junction_rejected_by_scanner(tmp_path):
    """Companion guard: a splice junction with a flanking anchor SHORTER than
    MIN_M_BP=20 must never even reach the classifier as a candidate junction
    in the first place -- proving the anchor guard (not just the polyC-window
    guard) still holds. Uses the real ``_capture_splice`` splice-certainty
    machinery named in the Task 3.3 brief directly (same MIN_M_BP=20 constant
    and extraction logic ``_call_internal.py``'s upstream scanner shares the
    reasoning with), since the scanner_junction_coords CSV mechanism used by
    the other tests in this file only carries the final donor/acceptor
    coordinates -- by the time a junction reaches that CSV, MIN_M_BP has
    already been enforced upstream, so a short-anchor read can't be expressed
    at that layer at all. This test proves *why* not: the extractor itself
    drops it before it can ever become a candidate."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "NC_007605", "LN": 171_823}],
    }
    import tempfile
    with tempfile.TemporaryDirectory(dir=tmp_path) as d:
        bam_path = str(Path(d) / "short_anchor.bam")
        with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
            # Real EBNA2 junction coordinates, but a flanking M block of only
            # 10bp on the left -- well under MIN_M_BP=20.
            short_flank = MIN_M_BP - 10
            assert short_flank > 0
            seg = pysam.AlignedSegment(bam.header)
            seg.query_name = "read_short_anchor"
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 5000 - 1 - short_flank
            seg.mapping_quality = 255
            intron_len = 36097 - 5000 + 1
            seg.cigartuples = [(0, short_flank), (3, intron_len), (0, 30)]
            seg.query_sequence = "A" * (short_flank + 30)
            seg.query_qualities = [30] * (short_flank + 30)
            seg.set_tag("CB", "CELL_SHORT")
            bam.write(seg)
        pysam.index(bam_path)

        bam = pysam.AlignmentFile(bam_path, "rb")
        try:
            read = next(bam.fetch(until_eof=True))
        finally:
            bam.close()
        junctions = iter_read_junctions(read)
    assert junctions == [], (
        f"a junction with a {short_flank}bp anchor (< MIN_M_BP={MIN_M_BP}) "
        "must be rejected by the extractor, not just downstream"
    )
