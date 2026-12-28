"""Tests for the T3 caller's lone-EBNA2 guard (Task 3.1).

BYRF1_EBNA2 (EBNA2) carries a polyproline transactivation-domain tract
encoded as a polyC low-complexity DNA island (NC_007605 36401-36522;
V01555.2 48689-48810 -- see ``_lowcomplexity_mask.py`` and
``rebveal._latency_composition.CHIMERA_PRONE_LATENCY``) that has no
competing EBV locus to out-compete it, so low-complexity host reads pile
up there as an alignment artifact rather than real EBV signal. A cell
whose ONLY T3 latency evidence is a raw BYRF1_EBNA2 UMI hit must not be
written to ``positive_cells.csv`` unless corroborated by a canonical
EBNA2 splice junction (``ebna2_active``, from the shared
``rebveal.splice`` classifier) or a second clean latency/lytic gene.

These tests exercise the REAL caller entry point (``_call_internal.py``'s
``main()``, invoked exactly like ``test_examples.py::test_mini_build_to_call``)
via subprocess, against a hand-built v2-format pickle. We build the pickle
directly with ``pickle.dump`` rather than going through
``build_counts()``/``scipy.io.mmwrite`` (as ``test_mini_build_to_call``
does) because this environment's scipy (>=1.12) no longer appends the
``.mtx`` extension automatically, which is one of the 3 pre-existing
STAR-integration failures in the full suite baseline and orthogonal to
this task.
"""
from __future__ import annotations

import csv
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, Optional, Set

import rebveal

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

# Small 4-gene latency panel + 1 lytic gene, mirroring test_examples.py's
# test_mini_build_to_call shape (1 strong cell + 200 zero-EBV background
# B cells, all nCount=5000).
# CHANGED 2026-08 (eber_policy): LMP2A and EBNA1 added. `_call_internal.py` now
# defaults to eber_policy='exclude' and drops EBER1/EBER2 from the tested
# latency panel -- in this data EBER reads are a bulk amplicon carrying EBER1's
# own first 16bp where the cell barcode belongs, so an EBER+ barcode reports the
# amplicon rather than the cell. Under that default the old 4-gene panel
# collapsed to 2 genes, and a 2-gene panel with uniform ambient has no
# composition power for the "EBNA2 + one clean second gene" case (a 9/9 split
# across 2 uniform genes IS the ambient profile, d_comp = 0). LMP2A and EBNA1
# restore the >1-gene composition power the fixture's seed cells exist to
# provide, without depending on EBER. Both directions of the policy are pinned
# in tests/test_stats_eber_policy.py.
_LATENCY_GENES = ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1", "LMP2A", "EBNA1"]
_LYTIC_GENES = ["BZLF1"]
_N_BACKGROUND = 200


def _umis(n: int, tag: str) -> Dict[str, int]:
    """``n`` distinct UMI keys -> read count (v2 pickle inner format)."""
    return {f"U{tag}{i:05d}": 1 for i in range(n)}


def _build_fixture(
    out_dir: Path,
    target_genes: Dict[str, int],
    scanner_junction_coords: Optional[str] = None,
) -> Path:
    """Build a minimal --config-mode cohort and return its config.yaml path.

    200 zero-EBV background B cells + 1 TARGET cell with ``target_genes``
    UMI counts, plus 3 single-UMI background "seed" cells so EBER1/EBER2/
    LMP1 are gene-discovered (giving the T3 composition deviance test
    genuine power across >1 gene) without themselves becoming T3
    candidates (each stays at 1 total latency UMI, below
    MIN_LATENCY_UMI=2).

    If ``scanner_junction_coords`` is given, a splice_scanner.csv is
    written with exactly one row for TARGET carrying that junction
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
        elif bc == "BG003":
            inner[bc] = {"LMP2A": _umis(1, "l2")}
        elif bc == "BG004":
            inner[bc] = {"EBNA1": _umis(1, "n1")}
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
            # 2 reads clears the splice-certain read floor, so what these tests
            # measure stays the EBNA2 corroboration logic.
            w.writerow(["S1_TARGET", 2, 0, "BYRF1_EBNA2", 9,
                        scanner_junction_coords,
                        f"{scanner_junction_coords}:2"])

    cfg_path = out_dir / "config.yaml"
    cfg_path.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n'
        f'latency_genes: [{", ".join(_LATENCY_GENES)}]\n'
        f'lytic_genes: [{", ".join(_LYTIC_GENES)}]\n'
    )
    return cfg_path


def _run_caller(cfg_path: Path) -> Set[str]:
    """Run the real _call_internal.py caller; return positive_cells.csv barcodes."""
    r = subprocess.run(
        [sys.executable, str(_CALL_PY), "--config", str(cfg_path), "--threshold", "0.1"],
        capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    csv_path = cfg_path.parent / "positive_cells.csv"
    with open(csv_path, newline="") as f:
        return {row["barcode"] for row in csv.DictReader(f)}


def test_lone_ebna2_no_splice_no_second_gene_is_not_called(tmp_path):
    """Task 3.1 case (a): a cell whose ONLY latency evidence is a strong
    BYRF1_EBNA2 UMI count (9 UMIs, no other latency/lytic gene, no
    splice) clears T3's enrichment + composition deviance test on its own
    (confirmed against the pre-fix caller while building this fixture),
    but must NOT appear in positive_cells.csv once the lone-EBNA2 guard
    is in place."""
    cfg = _build_fixture(tmp_path / "case_a", {"BYRF1_EBNA2": 9})
    barcodes = _run_caller(cfg)
    assert "TARGET" not in barcodes


def test_ebna2_with_canonical_splice_junction_is_called(tmp_path):
    """Task 3.1 case (c): the same lone-EBNA2 evidence, corroborated by a
    real canonical EBNA2 splice junction (donor 5000 / acceptor 36097 on
    NC_007605.1 -- matches the W_to_EBNA2_acceptor anchor pattern in
    rebveal/splice/references/nc_007605.yaml, resolved by the SAME shared
    splice classifier _call_internal.py already uses for T1/T2, not a
    stubbed flag), IS callable."""
    cfg = _build_fixture(
        tmp_path / "case_c", {"BYRF1_EBNA2": 9},
        scanner_junction_coords="5000-36097",
    )
    barcodes = _run_caller(cfg)
    assert "TARGET" in barcodes


def test_ebna2_with_unrelated_splice_junction_not_corroborated_via_t3(tmp_path):
    """A splice junction that classifies as something other than
    ebna2_active (here: Qp_to_EBNA1, an EBNA1 anchor) must not corroborate
    a lone-EBNA2 cell for T3 -- guards against a corroboration check that is
    too loose (any canonical splice, rather than specifically ebna2_active).

    Task 3.3 update: this test used to assert the barcode was absent from
    positive_cells.csv entirely. That's no longer the right assertion --
    Task 3.3 added splice-certainty as its OWN standalone calling tier, and
    the Qp->EBNA1 junction here is real, canonical, anchored, chimera-free
    splice evidence in its own right (Latency I diagnostic; nothing to do
    with the EBNA2-polyC chimera concern this T3 guard exists for), so it now
    legitimately reaches positive_cells.csv via tier=splice, independent of
    the lone BYRF1_EBNA2 UMI count. What this test must still prove is that
    the LONE-EBNA2 GUARD ITSELF is untouched: the cell must NOT be promoted
    to T3 on the strength of an unrelated splice junction -- if called at
    all, its tier is 'splice' (from the EBNA1/Qp evidence alone), never
    'T3', and its latency_program is the EBNA1-driven 'Latency_I' the
    junction actually supports, not anything derived from the lone EBNA2
    UMI signal.
    """
    cfg = _build_fixture(
        tmp_path / "case_wrong_splice", {"BYRF1_EBNA2": 9},
        scanner_junction_coords="55362-95653",  # Qp_to_EBNA1, not EBNA2
    )
    r = subprocess.run(
        [sys.executable, str(_CALL_PY), "--config", str(cfg), "--threshold", "0.1"],
        capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr
    csv_path = cfg.parent / "positive_cells.csv"
    with open(csv_path, newline="") as f:
        rows = {row["barcode"]: row for row in csv.DictReader(f)}
    assert "TARGET" in rows, (
        "the Qp->EBNA1 junction is genuine independent splice-certain "
        "evidence and should reach positive_cells.csv via Task 3.3's tier"
    )
    assert rows["TARGET"]["tier"] == "splice", (
        "must NOT be promoted to T3 by an unrelated (non-EBNA2) splice junction"
    )
    assert rows["TARGET"]["ebna2_active"] != "True"
    assert rows["TARGET"]["latency_program"] == "Latency_I"


def test_ebna2_with_second_clean_latency_gene_is_called(tmp_path):
    """A cell with BYRF1_EBNA2 evidence AND a second clean latency gene
    (LMP1) is corroborated via the '2nd clean gene' path -- independent
    of any splice evidence -- and remains callable.

    CHANGED 2026-08 (eber_policy): the second gene used to be EBER1. That made
    this test depend on EBER counting as per-cell evidence, which it is not --
    in this data EBER reads are a bulk amplicon carrying EBER1's own first 16bp
    where the cell barcode belongs, so an EBER+ barcode reports the amplicon
    rather than the cell. `_call_internal.py` now defaults to
    eber_policy='exclude' and drops EBER1/EBER2 from the latency panel, under
    which EBER1 could no longer corroborate anything and this test failed.
    LMP1 is already in this fixture's panel and is a genuinely clean latency
    gene, so it exercises the '2nd clean gene' path this test is actually about
    without the EBER dependency. Both directions of the policy itself are
    pinned in tests/test_stats_eber_policy.py.
    """
    cfg = _build_fixture(tmp_path / "case_second_gene", {"BYRF1_EBNA2": 9, "LMP1": 9})
    barcodes = _run_caller(cfg)
    assert "TARGET" in barcodes


def test_ebna2_with_lytic_gene_is_called(tmp_path):
    """A cell with BYRF1_EBNA2 evidence AND a lytic gene (BZLF1) is
    corroborated via the '2nd clean ... lytic gene' path."""
    cfg = _build_fixture(tmp_path / "case_lytic", {"BYRF1_EBNA2": 9, "BZLF1": 9})
    barcodes = _run_caller(cfg)
    assert "TARGET" in barcodes
