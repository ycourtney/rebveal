"""Tests for the Latency_IIb split (Task 3.2).

The latency-label cascade previously collapsed "EBNA2/EBNA3 active" straight
to Latency_III regardless of LMP status. That's biologically wrong: Latency
III specifically requires LMP expression (Messinger et al. 2019, mBio, PMID
31266868 -- IIb vs III is discriminated by LMP1/NFkB signaling). A cell with
active EBNA2 and/or EBNA3 but no LMP evidence is Latency IIb, a distinct
program, not III.

The corrected ladder (this task's spec):
    EBNA2/EBNA3 active AND LMP+          -> Latency_III
    EBNA2/EBNA3 active AND LMP-          -> Latency_IIb   (NEW)
    EBNA1 + LMP, no EBNA2/EBNA3          -> Latency_II
    EBNA1-only (corroborated)            -> Latency_I
    none                                 -> Latency_0

These tests exercise the REAL caller entry point (``_call_internal.py``'s
``main()``, invoked exactly like ``test_call_ebna_guard.py`` /
``test_examples.py::test_mini_build_to_call``) via subprocess, against a
hand-built v2-format pickle, and read the ``latency_program`` column back out
of ``positive_cells.csv``. Case (c) additionally exercises the shared
``rebveal.splice`` junction classifier's ``EBNA2_only`` cascade label and its
mapping in ``_call_internal.py``'s ``_jl_map``.

Case (e), added in the Task 3.2 fix-pass (review Finding 1), covers a
follow-on bug in the same ladder: the Python hard-rule's III-vs-IIb
discriminator (``has_lmp`` -- renamed from the LMP1-only ``has_lmp1``)
originally counted LMP1 UMIs only, disagreeing with the YAML cascade (which
already treated ``lmp1_active OR lmp2a_active`` as LMP evidence) whenever a
cell had LMP2A evidence with no LMP1.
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

# Latency gene panel covering every combination the 4 test cases need:
# BYRF1_EBNA2 (chimera-prone -- excluded from background seeding), EBER1/2
# (composition-test power), EBNA3B/EBNA3C, LMP1/LMP2A, EBNA1.
_LATENCY_GENES = ["BYRF1_EBNA2", "EBER1", "EBER2", "EBNA3B", "EBNA3C",
                   "LMP1", "LMP2A", "EBNA1"]
_LYTIC_GENES = ["BZLF1"]
_N_BACKGROUND = 200
# Genes seeded (1 UMI, in a dedicated background cell) so the T3 composition
# deviance test has genuine ambient power across each gene the TARGET cell
# might carry. BYRF1_EBNA2 is deliberately excluded: seeding it would create
# a second lone-EBNA2 cell, and the Task 3.1 guard's exclusion of THAT cell
# is irrelevant to this fixture's TARGET-only assertions -- keeping it out
# avoids trying to reason about the guard's effect on the seed cell itself.
_SEED_GENES = ["EBER1", "EBER2", "EBNA3B", "EBNA3C", "LMP1", "LMP2A", "EBNA1"]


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
    UMI counts, plus one single-UMI background "seed" cell per gene in
    ``_SEED_GENES`` (so each is gene-discovered and has nonzero ambient mass
    for the T3 composition test) without themselves becoming T3 candidates
    (each stays at 1 total latency UMI, below MIN_LATENCY_UMI=2). Mirrors
    ``tests/test_call_ebna_guard.py``'s ``_build_fixture`` (Task 3.1).

    If ``scanner_junction_coords`` is given, a splice_scanner.csv is written
    with exactly one row for TARGET carrying that junction coordinate
    string, classified by the real shared splice classifier inside
    ``_call_internal.py`` (not stubbed here). In that case, 300 additional
    "empty droplet" barcodes (real ambient EBV UMI signal, absent from both
    ncount.csv and metadata.csv -- the actual criterion ``_call_internal.py``
    uses for "empty", see STEP 1's ``empty_vec`` build) are also added, each
    carrying 1 EBER1 UMI and zero splice_scanner rows. Without them, the
    per-sample ambient splice fraction's Laplace-smoothed default (0 empty
    EBV UMI, 0 empty canonical junctions -> (0+1)/(0+1) = 1.0) makes the
    splice-tier Poisson FDR test unwinnable for any cell, so the
    junction-based latency override (which requires T1/T2 tier membership,
    not just corroboration) never fires. A real (if small) ambient
    denominator with zero ambient canonical splice reads gives the target's
    lone canonical junction genuine statistical power.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    bcs = ["TARGET"] + [f"BG{i:03d}" for i in range(_N_BACKGROUND)]
    seed_bc_by_gene = {g: f"BG{i:03d}" for i, g in enumerate(_SEED_GENES)}
    n_empty = 300 if scanner_junction_coords is not None else 0
    empty_bcs = [f"EMPTY{i:03d}" for i in range(n_empty)]

    inner = {}
    for bc in bcs:
        if bc == "TARGET":
            inner[bc] = {g: _umis(n, "T") for g, n in target_genes.items() if n > 0}
            continue
        seeded_gene = next((g for g, sbc in seed_bc_by_gene.items() if sbc == bc), None)
        if seeded_gene is not None:
            inner[bc] = {seeded_gene: _umis(1, f"s{seeded_gene}")}
        else:
            inner[bc] = {}
    for i, bc in enumerate(empty_bcs):
        inner[bc] = {"EBER1": _umis(1, f"emp{i:03d}")}

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)

    # empty_bcs are deliberately absent from ncount.csv AND metadata.csv --
    # rebveal treats a pickle barcode as an "empty droplet" ambient reference
    # exactly when it's in neither.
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
                        "genes_canonical", "total_ebv_reads", "junction_coords"])
            w.writerow(["S1_TARGET", 1, 0, "BYRF1_EBNA2", 9, scanner_junction_coords])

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


def test_ebna2_ebna3_active_lmp_negative_is_latency_iib(tmp_path):
    """Case (a): EBNA2+/EBNA3+/LMP- must be Latency_IIb, not Latency_III.

    Latency III requires LMP expression (Messinger 2019, PMID 31266868).
    This cell has active EBNA2 and EBNA3 (Kempkes & Ling 2015, PMID
    26428371) but zero LMP1/LMP2A evidence -- the IIb program, not III.
    """
    cfg = _build_fixture(tmp_path / "case_a", {"BYRF1_EBNA2": 9, "EBNA3C": 9})
    rows = _run_caller(cfg)
    assert "TARGET" in rows, "TARGET must be T3-called for this assertion to be meaningful"
    assert rows["TARGET"]["latency_program"] == "Latency_IIb"


def test_ebna2_active_lmp_positive_is_latency_iii(tmp_path):
    """Case (b): EBNA2+/LMP+ (no EBNA3 detected) is Latency_III.

    A single detected EBNA-family member (here EBNA2 alone) plus LMP
    evidence is sufficient for the "EBNA2/EBNA3 active AND LMP+" premise --
    single-cell UMI capture is sparse enough that requiring literally both
    EBNA2 and an EBNA3 gene detected in the same cell would under-call
    genuine Latency III.
    """
    cfg = _build_fixture(tmp_path / "case_b", {"BYRF1_EBNA2": 9, "LMP1": 9})
    rows = _run_caller(cfg)
    assert "TARGET" in rows
    assert rows["TARGET"]["latency_program"] == "Latency_III"


def test_ebna2_ebna3_active_lmp2a_only_is_latency_iii(tmp_path):
    """Case (e): EBNA2+/EBNA3+/LMP2A-only (no LMP1 gene UMI) is Latency_III.

    Fix-pass regression test (review Finding 1): the Python hard-rule used to
    compute ``has_lmp1 = _g('LMP1') > 0`` and use *only* that as the III-vs-
    IIb discriminator, so a cell with genuine LMP2A evidence but zero LMP1
    UMIs was mislabeled Latency_IIb even though the shared YAML cascade
    (nc_007605.yaml's Latency_III rule, `requires_any: [[..], [lmp1_active,
    lmp2a_active]]`) and this same file's ``test_full_lat_iii_with_lmp``
    splice fixture both already treat LMP2A as sufficient LMP evidence for
    III. This drives the real Python hard-rule (no splice_scanner.csv, so
    junction_latency stays uninformative and `latency_program` is set purely
    by the UMI-based ladder) and must fail against the pre-fix LMP1-only
    check, then pass once ``has_lmp1`` counts LMP2A too.
    """
    cfg = _build_fixture(
        tmp_path / "case_e", {"BYRF1_EBNA2": 9, "EBNA3C": 9, "LMP2A": 9},
    )
    rows = _run_caller(cfg)
    assert "TARGET" in rows, "TARGET must be T3-called for this assertion to be meaningful"
    assert rows["TARGET"]["junction_latency"] in ("no_data", "no_junctions", "no_latency_junctions"), (
        "this test must exercise the pure Python hard-rule, not the junction override"
    )
    assert rows["TARGET"]["latency_program"] == "Latency_III"


def test_splice_ebna2_only_lmp_negative_is_latency_iib(tmp_path):
    """Case (c): splice-classified EBNA2_only (LMP-) maps to Latency_IIb,
    not Latency_III.

    TARGET's only UMI evidence is BYRF1_EBNA2 (9 UMIs), corroborated by a
    real canonical EBNA2 splice junction (donor 5000 / acceptor 36097 on
    NC_007605.1 -- the W_to_EBNA2_acceptor anchor pattern in
    rebveal/splice/references/nc_007605.yaml) so it clears the Task 3.1
    lone-EBNA2 guard. No EBNA3/LMP junction is present, so the shared
    splice classifier's cascade assigns the ``EBNA2_only`` label, which
    ``_call_internal.py``'s ``_jl_map`` must now translate to
    ``Latency_IIb`` (previously ``Latency_III``, the bug this task fixes).
    """
    cfg = _build_fixture(
        tmp_path / "case_c", {"BYRF1_EBNA2": 9},
        scanner_junction_coords="5000-36097",
    )
    rows = _run_caller(cfg)
    assert "TARGET" in rows
    assert rows["TARGET"]["junction_latency"] == "EBNA2_only"
    assert rows["TARGET"]["latency_program"] == "Latency_IIb"


def test_ebna1_lmp1_no_ebna2_ebna3_is_latency_ii(tmp_path):
    """Case (d): EBNA1+LMP1, no EBNA2/EBNA3, is (unchanged) Latency_II.

    Regression guard: this is the "EBNA1+LMP, no EBNA2/3" rung of the
    ladder and must not be perturbed by the EBNA2/EBNA3-active branches
    above it in the cascade.
    """
    cfg = _build_fixture(tmp_path / "case_d", {"EBNA1": 9, "LMP1": 9})
    rows = _run_caller(cfg)
    assert "TARGET" in rows
    assert rows["TARGET"]["latency_program"] == "Latency_II"
