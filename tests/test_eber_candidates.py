"""The `eber_candidate` tier: pure screen and decision, then the real caller.

A B cell with 1 latency molecule is never tested (`MIN_LATENCY_UMI = 2`). When
that molecule is a screened EBER molecule the answer file now says
`eber_candidate` instead of `evidence_only`. The tier relabels rows; it must
never move a call, an FDR, `positive_cells.csv` or `n_calls`.
"""
from __future__ import annotations

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import pytest

import rebveal
from rebveal._eber_candidates import (
    EberMolecules,
    candidate_why,
    collect_eber_molecules,
    is_eber_candidate,
    rejected_why,
    setting_enabled,
    tier_off_reason,
    umi_screen,
)
from rebveal._eber_ambient import count_droplets_with_eber
from rebveal._extract import TSO_SEQ
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"
_HEAD = "# EBER CANDIDATES (call == eber_candidate): "
GOOD, TSO_UMI = "TTCGTCTTTG", "TCTTATATGG"


# --------------------------------------------------------------------------
# the UMI screen
# --------------------------------------------------------------------------
def test_the_real_tso_fragment_is_rejected() -> None:
    assert TSO_UMI in TSO_SEQ
    assert "template-switch" in umi_screen(TSO_UMI)


@pytest.mark.parametrize("umi", [
    "ACGTTCTTATAT", "TTTCTTATACGA", "CATATATGGGAC", "TTTCTTATATGG"])
def test_a_12nt_umi_holding_an_8mer_of_the_tso_is_rejected(umi: str) -> None:
    assert any(umi[i:i + 8] in TSO_SEQ for i in range(5))
    assert "template-switch" in umi_screen(umi)


def test_seven_shared_bases_are_not_enough() -> None:
    assert umi_screen("ACGTCTTATACG"[:3] + "TCTTATA" + "CG") is None


def test_homopolymer_and_non_acgt_are_rejected() -> None:
    assert "homopolymer" in umi_screen("AAAAAACGTACG")
    assert umi_screen("AAAAACGTACGA") is None, "a run of 5 passes"
    assert "outside ACGT" in umi_screen("ACGTNACGTA")
    assert "outside ACGT" in umi_screen("u17"), "a matrix placeholder UMI"


def test_the_real_data_umi_passes() -> None:
    assert umi_screen(GOOD) is None
    assert umi_screen(GOOD.lower()) is None


# --------------------------------------------------------------------------
# walking the raw pickle
# --------------------------------------------------------------------------
def _raw(cell: Dict) -> Dict:
    return {"S1": {0.1: {"BC": cell}}}


def test_collect_counts_screened_molecules_and_keeps_the_rejections() -> None:
    found = collect_eber_molecules(_raw({
        "EBER1": {GOOD: 4, TSO_UMI: 3, "ACGGACTGAC": 1},
        "EBER2": {GOOD: 2, "GATCGGACTA": 5},
        "BART": {"GTGCACGGAT": 9}}), min_reads=2)
    hit = found[("S1", 0.1, "BC")]
    assert hit.n_pass == 2, "one UMI on both genes is 1 molecule"
    assert hit.genes == ("EBER1", "EBER2")
    assert hit.best_reads == 5
    assert [u for u, _ in hit.rejected] == [TSO_UMI]


def test_collect_follows_the_gene_name_map_and_the_key_map() -> None:
    found = collect_eber_molecules(
        {"raw_s": {0.1: {"BC": {"EBER-1": {GOOD: 2}}}}},
        gene_name_map={"EBER-1": "EBER1"}, key_map={"raw_s": "S1"})
    assert found[("S1", 0.1, "BC")].genes == ("EBER1",)
    assert collect_eber_molecules(_raw({"EBER2": {GOOD: 2}}),
                                  genes=["EBER1"]) == {}


@pytest.mark.parametrize("raw", [
    None, {}, {"S1": {0.1: {"BC": {"EBER1": 3}}}}, {"S1": None},
    {"S1": {0.1: {"BC": {"EBER1": {GOOD: "x"}}}}}])
def test_collect_never_raises_on_a_pickle_it_cannot_read(raw) -> None:
    assert collect_eber_molecules(raw) == {}


def test_count_droplets_with_eber_uses_each_samples_threshold() -> None:
    found = {("S1", 0.1, "A"): EberMolecules(n_pass=1),
             ("S1", 0.4, "B"): EberMolecules(n_pass=1),
             ("S1", 0.1, "C"): EberMolecules(rejected=((TSO_UMI, "x"),))}
    keys = [("S1", "A"), ("S1", "B"), ("S1", "C"), ("S1", "D")]
    assert count_droplets_with_eber(keys, found, {"S1": 0.1}) == 1


# --------------------------------------------------------------------------
# the decision: one test per clause, flipping only that clause
# --------------------------------------------------------------------------
_YES = dict(is_b_cell=True, already_called=False, eber_policy="include",
            has_read_support=True, was_tested=False, n_latency=1,
            min_latency_umi=2, n_eber_pass=1, enabled=True)


def test_every_clause_holding_makes_a_candidate() -> None:
    assert is_eber_candidate(**_YES) is True
    assert is_eber_candidate(**{**_YES, "n_latency": 0}) is True


@pytest.mark.parametrize("flip", [
    {"is_b_cell": False},
    {"already_called": True},
    {"eber_policy": "exclude"},
    {"eber_policy": "downweight"},
    {"has_read_support": False},
    {"was_tested": True},
    {"n_latency": 2},
    {"n_eber_pass": 0},
    {"enabled": False},
])
def test_flipping_one_clause_is_enough_to_refuse(flip: Dict) -> None:
    assert is_eber_candidate(**{**_YES, **flip}) is False


def test_tier_off_reason_and_the_setting() -> None:
    on = dict(eber_policy="include", enabled=True, has_read_support=True)
    assert tier_off_reason(**on) is None
    assert tier_off_reason(**{**on, "enabled": False}) == "disabled"
    assert tier_off_reason(**{**on, "eber_policy": "exclude"}) == "policy"
    assert tier_off_reason(**{**on, "has_read_support": False}) == "no_read_support"
    assert tier_off_reason(**on, eber_on_panel=False) == "not_on_panel"
    assert setting_enabled(None) and setting_enabled(True)
    assert not setting_enabled(False) and not setting_enabled("false")


def test_the_why_text_carries_every_fact_the_spec_asks_for() -> None:
    why = candidate_why(EberMolecules(1, ("EBER1",), 4), 2)
    for part in ("1 EBER molecule", "EBER1", "4 read pairs", "2-molecule floor",
                 "not tested against ambient", "not counted as EBV+"):
        assert part in why
    rej = rejected_why(EberMolecules(rejected=((TSO_UMI, umi_screen(TSO_UMI)),)))
    assert TSO_UMI in rej and "template-switch" in rej


# --------------------------------------------------------------------------
# the real caller
# --------------------------------------------------------------------------
_LATENCY = ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1", "BART"]
_N_BG = 200


def _fixture(out: Path, *, policy: str = "include", extra_pipeline: str = "",
             non_b: Sequence[str] = (), placeholder_umis: bool = False,
             empties: Optional[Dict[str, Dict]] = None) -> Path:
    """200 quiet B cells, 1 strong LMP1 cell, and the cells under test."""
    out.mkdir(parents=True, exist_ok=True)
    cells: Dict[str, Dict] = {f"BG{i:03d}": {} for i in range(_N_BG)}
    cells["BG000"] = {"LMP1": {"ACGGTCAGTC": 2}}
    cells["BG001"] = {"BART": {"CAGTTGACCA": 2}}
    cells["STRONG"] = {"LMP1": {
        "".join("ACGT"[(i >> s) & 3] for s in (0, 2, 4, 6, 8)) + "CAGTC": 3
        for i in range(1, 10)}}
    # The real-data case: BART falls to the read floor, EBER1 stays.
    cells["REAL"] = {"EBER1": {GOOD: 4}, "BART": {"GTGCACGGAT": 1}}
    cells["TSOCELL"] = {"EBER1": {TSO_UMI: 5}}
    # 2 clean EBER molecules reach the floor, so this cell IS tested.
    cells["TESTED"] = {"EBER1": {"GACTTGCAAC": 3}, "EBER2": {"CTGAACGTTG": 3}}
    inner = dict(cells, **(empties or {}))
    if placeholder_umis:
        inner = {bc: {g: {f"u{i}": 1 for i, _ in enumerate(u)}
                      for g, u in genes.items()} for bc, genes in inner.items()}
    with open(out / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)
    mark_fragment_counted(out / "rebveal_cell_genes.pkl")
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        w.writerows([f"S1_{bc}", 5000] for bc in cells)
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        w.writerows([f"S1_{bc}", "FALSE" if bc in non_b else "TRUE"]
                    for bc in cells)
    floor = 1 if placeholder_umis else 2
    cfg = out / "config.yaml"
    cfg.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out}"\n'
        f'eber_policy: {policy}\n'
        f'pipeline: {{fdr_t3: 0.01, fdr_t4: 0.01, paired: false, '
        f'min_reads_per_umi: {floor}{extra_pipeline}}}\n'
        f'latency_genes: [{", ".join(_LATENCY)}]\nlytic_genes: [BZLF1]\n')
    return cfg


def _call(cfg: Path, *flags: str) -> Path:
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                        "--threshold", "0.1", *flags],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return cfg.parent


def _rows(out: Path) -> Dict[str, Dict[str, str]]:
    with open(out / "ebv_positive_cells.csv", newline="") as f:
        return {r["barcode"]: r for r in
                csv.DictReader(line for line in f if not line.startswith("#"))}


def _header(out: Path) -> List[str]:
    with open(out / "ebv_positive_cells.csv") as f:
        return [line.rstrip("\n") for line in f if line.startswith("#")]


def _summary(out: Path) -> Dict:
    return json.loads((out / "summary.json").read_text())


def test_the_real_data_case_is_an_eber_candidate(tmp_path: Path) -> None:
    out = _call(_fixture(tmp_path / "on"))
    rows = _rows(out)
    real = rows["REAL"]
    assert real["call"] == "eber_candidate"
    assert (real["fdr"], real["tier"]) == ("", "")
    assert real["n_latency_umi"] == "1"
    for part in ("1 EBER molecule", "EBER1", "4 read pairs", "floor",
                 "not tested against ambient", "not counted as EBV+"):
        assert part in real["why"]
    assert rows["STRONG"]["call"] == "high"
    # Tested and not significant stays evidence_only, with no screen remark.
    assert rows["TESTED"]["call"] == "evidence_only"
    assert "eber_candidate" not in rows["TESTED"]["why"]
    assert _summary(out)["n_eber_candidates"] == 1
    assert _summary(out)["n_calls"] == 1


def test_a_tso_umi_cell_stays_evidence_only_and_says_why(tmp_path: Path) -> None:
    row = _rows(_call(_fixture(tmp_path / "tso")))["TSOCELL"]
    assert row["call"] == "evidence_only"
    assert TSO_UMI in row["why"] and "template-switch" in row["why"]


def test_the_header_reports_the_tier_under_the_rate(tmp_path: Path) -> None:
    out = _call(_fixture(tmp_path / "hdr"))
    head = _header(out)
    (i,) = [n for n, line in enumerate(head) if line.startswith(_HEAD)]
    assert head[i] == _HEAD + "1"
    assert head[i - 1].startswith("#   rate: ")
    assert head[i - 2].startswith("# EBV+ CELLS (call == high): 1 of ")
    assert "NOT in the EBV+ count above" in head[i + 1]
    assert "ambient context: not measured" in head[i + 2]
    assert any(line.startswith("# call=eber_candidate") for line in head)
    calls = [r["call"] for r in _rows(out).values()]
    order = ["high", "filtered", "eber_candidate", "evidence_only"]
    assert calls == sorted(calls, key=order.index)


def test_ambient_context_divides_by_every_known_empty_droplet(
        tmp_path: Path) -> None:
    """4 empty droplets hold EBV, 120 are in the depth table: 1 of 120."""
    empties = {"EMPTY1": {"EBER1": {"CAGTCAGGTC": 2}},
               "EMPTY2": {"BART": {"GTCAAGTCCA": 2}},
               "EMPTY3": {"EBER2": {TSO_UMI: 2}},
               "EMPTY4": {"LMP1": {"TGCAACGTCA": 2}}}
    cfg = _fixture(tmp_path / "amb", empties=empties)
    with open(cfg.parent / "rebveal_ncount.csv", "a", newline="") as f:
        csv.writer(f).writerows(
            [f"S1_{bc}", 40] for bc in
            list(empties) + [f"QUIET{i:03d}" for i in range(116)])
    out = _call(cfg)
    (line,) = [h for h in _header(out) if "ambient context" in h]
    assert "1 of 120 empty droplets" in line
    assert "10 or more UMIs" in line and "a tenth of the depth" in line
    amb = _summary(out)["eber_candidate_tier"]["ambient"]
    n_b = amb["n_b_cells"]
    assert n_b == _summary(out)["n_b_cells"]
    assert amb["expected_b_cells_with_eber"] == pytest.approx(n_b / 120)
    assert f"among {n_b} B cells: {n_b / 120:.1f}" in line
    assert "not a test" in line and "Covers" not in line


def test_empty_droplets_known_only_from_their_ebv_are_no_denominator(
        tmp_path: Path) -> None:
    """Droplets absent from the depth table are never counted."""
    out = _call(_fixture(tmp_path / "amb0", empties={
        "EMPTY1": {"EBER1": {"CAGTCAGGTC": 2}}}))
    (line,) = [h for h in _header(out) if "ambient context" in h]
    assert "not measured" in line
    assert _summary(out)["eber_candidate_tier"]["ambient"] is None


def test_a_single_read_eber_molecule_never_makes_a_candidate() -> None:
    raw = _raw({"EBER1": {GOOD: 1}})
    assert collect_eber_molecules(raw, min_reads=1) == {}
    assert collect_eber_molecules(_raw({"EBER1": {GOOD: 2}}), min_reads=1)
    assert collect_eber_molecules(_raw({"EBER1": {GOOD: 2}}), min_reads=3) == {}


def test_exclude_policy_never_makes_a_candidate(tmp_path: Path) -> None:
    out = _call(_fixture(tmp_path / "excl", policy="exclude"))
    assert "eber_candidate" not in {r["call"] for r in _rows(out).values()}
    (line,) = [h for h in _header(out) if h.startswith(_HEAD)]
    assert line.startswith(_HEAD + "0 (") and "eber_policy" in line
    assert _summary(out)["n_eber_candidates"] == 0


def test_a_non_b_cell_is_never_a_candidate(tmp_path: Path) -> None:
    out = _call(_fixture(tmp_path / "nonb", non_b=["REAL"]))
    assert "REAL" not in _rows(out)
    assert _summary(out)["n_eber_candidates"] == 0


def test_a_matrix_built_pickle_switches_the_tier_off_and_says_so(
        tmp_path: Path) -> None:
    out = _call(_fixture(tmp_path / "matrix", placeholder_umis=True))
    assert "eber_candidate" not in {r["call"] for r in _rows(out).values()}
    (line,) = [h for h in _header(out) if h.startswith(_HEAD)]
    assert "could NOT run" in line and "per-UMI read support" in line
    assert _summary(out)["eber_candidate_tier"]["status"] == "no_read_support"


def _frozen(out: Path) -> Dict:
    """Everything the tier must leave alone."""
    rows = _rows(out)
    return {
        "high": sorted((b, r["fdr"], r["tier"], r["why"])
                       for b, r in rows.items() if r["call"] == "high"),
        "fdr": sorted((b, r["fdr"]) for b, r in rows.items()),
        "positive_cells": (out / "positive_cells.csv").read_bytes(),
        "n_calls": _summary(out)["n_calls"],
        "barcodes": sorted(rows),
    }


@pytest.mark.parametrize("off", ["config", "flag"])
def test_the_tier_changes_no_call_no_fdr_and_no_count(tmp_path: Path,
                                                      off: str) -> None:
    on = _call(_fixture(tmp_path / "on"))
    if off == "config":
        without = _call(_fixture(tmp_path / "off",
                                 extra_pipeline=", eber_candidates: false"))
    else:
        without = _call(_fixture(tmp_path / "off"), "--no-eber-candidates")
    assert _rows(on)["REAL"]["call"] == "eber_candidate"
    assert _rows(without)["REAL"]["call"] == "evidence_only"
    assert _frozen(on) == _frozen(without)
    assert _summary(without)["n_eber_candidates"] == 0
    (line,) = [h for h in _header(without) if h.startswith(_HEAD)]
    assert "switched off" in line
    # The only rows that differ are the candidates themselves.
    changed = {b for b in _rows(on)
               if _rows(on)[b]["call"] != _rows(without)[b]["call"]}
    assert changed == {"REAL"}


def test_a_splice_called_cell_holding_clean_eber_stays_high_with_one_row(
        tmp_path: Path) -> None:
    """Called on its junction with 1 latency molecule: `high`, never both."""
    cfg = _fixture(tmp_path / "splice")
    splice_dir = cfg.parent / "splice"
    splice_dir.mkdir()
    with open(splice_dir / "splice_scanner.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell_key", "canonical_spliced", "mapq255_canonical",
                    "genes_canonical", "total_ebv_reads", "junction_coords",
                    "junction_read_counts"])
        # 2 reads clears the splice-certain read floor; this test is about EBER.
        w.writerow(["S1_REAL", 2, 0, "", 2, "5000-36097", "5000-36097:2"])
    out = _call(cfg)
    with open(out / "ebv_positive_cells.csv", newline="") as f:
        rows = [r for r in csv.DictReader(
            line for line in f if not line.startswith("#"))
            if r["barcode"] == "REAL"]
    assert [(r["call"], r["tier"]) for r in rows] == [("high", "splice")]
    assert _summary(out)["n_eber_candidates"] == 0
