"""EBER is not per-cell evidence, and Latency_I never rests on it alone.

`LATENCY_PROGRAM_GENES` weighted EBER1/EBER2 at 10 -- the highest of any gene,
double EBNA1 and LMP1 -- and the classifier returned `Latency_I` for a cell
whose only latency signal was EBER. In this data the EBER reads arrive as a
bulk amplicon: every read carries EBER1's own first 16bp in the position where
the cell barcode belongs, so an "EBER-positive barcode" reports the amplicon,
not the cell. The artifact therefore both drove the call and named the program.

`eber_policy` (config `pipeline.eber_policy`, or `--eber-policy`) defaults to
`exclude`. These tests pin the pure policy helpers and then drive the real
caller end-to-end, the way tests/test_call_ebna_guard.py does.
"""
from __future__ import annotations

import csv
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, Optional

import pytest

import rebveal
from rebveal._call_internal import (
    DEFAULT_EBER_POLICY,
    EBER_GENES,
    LATENCY_PROGRAM_GENES,
    apply_eber_policy_to_genes,
    apply_eber_policy_to_profiles,
    resolve_eber_policy,
)
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

_LATENCY_GENES = ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1", "LMP2A", "EBNA1"]
_LYTIC_GENES = ["BZLF1"]
_SEED_GENES = ["EBER1", "EBER2", "LMP1", "LMP2A", "EBNA1"]
_N_BACKGROUND = 200


# --------------------------------------------------------------------------
# the policy helpers
# --------------------------------------------------------------------------
def test_default_policy_is_exclude():
    assert DEFAULT_EBER_POLICY == 'exclude'
    assert resolve_eber_policy(None) == 'exclude'


def test_policy_values_are_validated():
    assert resolve_eber_policy('INCLUDE') == 'include'
    assert resolve_eber_policy(' downweight ') == 'downweight'
    with pytest.raises(ValueError, match="eber_policy"):
        resolve_eber_policy('ignore')


def test_exclude_drops_ebers_from_the_latency_panel_and_nothing_else():
    panel = apply_eber_policy_to_genes(_LATENCY_GENES, 'exclude')
    assert set(panel) == set(_LATENCY_GENES) - EBER_GENES
    assert panel == [g for g in _LATENCY_GENES if g not in EBER_GENES], "order preserved"
    assert apply_eber_policy_to_genes(_LATENCY_GENES, 'include') == _LATENCY_GENES
    assert apply_eber_policy_to_genes(_LATENCY_GENES, 'downweight') == _LATENCY_GENES


def test_program_profiles_stop_ranking_eber_above_every_real_latency_gene():
    """Under any non-legacy policy, EBER is no longer the top-weighted gene."""
    for prog, weights in LATENCY_PROGRAM_GENES.items():
        assert max(weights.values()) == 10 and weights.get('EBER1') == 10, (
            "premise changed: EBER was the top weight in every legacy profile")

    excluded = apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, 'exclude')
    for prog, weights in excluded.items():
        assert not (set(weights) & EBER_GENES)
        assert weights, f"{prog} profile must not be emptied"

    down = apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, 'downweight')
    for prog, weights in down.items():
        for g in EBER_GENES & set(weights):
            assert weights[g] == 1.0
            assert weights[g] < max(v for k, v in weights.items() if k not in EBER_GENES)

    assert apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, 'include') == \
        LATENCY_PROGRAM_GENES


def test_policy_helpers_do_not_mutate_the_module_constant():
    before = {k: dict(v) for k, v in LATENCY_PROGRAM_GENES.items()}
    apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, 'exclude')
    apply_eber_policy_to_profiles(LATENCY_PROGRAM_GENES, 'downweight')
    assert LATENCY_PROGRAM_GENES == before


# --------------------------------------------------------------------------
# end to end
# --------------------------------------------------------------------------
def _umis(n: int, tag: str) -> Dict[str, int]:
    return {f"U{tag}{i:05d}": 1 for i in range(n)}


def _build_fixture(out_dir: Path, target_genes: Dict[str, int],
                   eber_policy: Optional[str] = None) -> Path:
    """200 zero-EBV background B cells, one seed cell per gene, one TARGET."""
    out_dir.mkdir(parents=True, exist_ok=True)
    bcs = ["TARGET"] + [f"BG{i:03d}" for i in range(_N_BACKGROUND)]
    seed_bc = {g: f"BG{i:03d}" for i, g in enumerate(_SEED_GENES)}

    inner = {}
    for bc in bcs:
        if bc == "TARGET":
            inner[bc] = {g: _umis(n, "T") for g, n in target_genes.items() if n > 0}
            continue
        gene = next((g for g, s in seed_bc.items() if s == bc), None)
        inner[bc] = {gene: _umis(1, f"s{gene}")} if gene else {}

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)
    mark_fragment_counted(out_dir / "rebveal_cell_genes.pkl")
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

    policy_line = f"eber_policy: {eber_policy}\n" if eber_policy else ""
    (out_dir / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n'
        + policy_line
        + f'latency_genes: [{", ".join(_LATENCY_GENES)}]\n'
        f'lytic_genes: [{", ".join(_LYTIC_GENES)}]\n'
    )
    return out_dir / "config.yaml"


def _run(cfg: Path, *extra):
    r = subprocess.run(
        [sys.executable, str(_CALL_PY), "--config", str(cfg), "--threshold", "0.1", *extra],
        capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    with open(cfg.parent / "positive_cells.csv", newline="") as f:
        return {row["barcode"]: row for row in csv.DictReader(f)}


def test_eber_only_cell_is_not_called_under_the_default_policy(tmp_path):
    """The headline. A barcode whose only signal is EBER is not a positive."""
    cfg = _build_fixture(tmp_path / "eber_only", {"EBER1": 12, "EBER2": 12})
    assert "TARGET" not in _run(cfg)


def test_eber_only_cell_is_never_labelled_latency_i(tmp_path):
    """Even with the legacy policy, EBER alone must not NAME the program.

    Under eber_policy='include' the cell is callable again (that is what the
    legacy policy means), but the label it gets is EBER_only, not Latency_I.
    Reporting a bulk amplicon as a latency program is the part that is wrong
    regardless of how permissive you want the calling to be.
    """
    cfg = _build_fixture(tmp_path / "eber_only_inc", {"EBER1": 12, "EBER2": 12},
                         eber_policy="include")
    rows = _run(cfg)
    assert "TARGET" in rows, "include policy should still call it"
    assert rows["TARGET"]["latency_program"] != "Latency_I"
    assert rows["TARGET"]["latency_program"] == "EBER_only"


def test_ebna1_only_cell_is_still_latency_i(tmp_path):
    """Qp-driven EBNA1 is the real Latency I diagnostic and is untouched."""
    cfg = _build_fixture(tmp_path / "ebna1", {"EBNA1": 12})
    rows = _run(cfg)
    assert "TARGET" in rows
    assert rows["TARGET"]["latency_program"] == "Latency_I"


def test_ebna1_with_eber_is_latency_i_under_every_policy(tmp_path):
    """EBER accompanying real evidence is fine; it just cannot carry the call."""
    for policy in (None, "include", "downweight"):
        name = f"ebna1_eber_{policy}"
        cfg = _build_fixture(tmp_path / name, {"EBNA1": 12, "EBER1": 6},
                             eber_policy=policy)
        rows = _run(cfg)
        assert "TARGET" in rows, policy
        assert rows["TARGET"]["latency_program"] == "Latency_I", policy


def test_cli_flag_overrides_the_config(tmp_path):
    cfg = _build_fixture(tmp_path / "cli_override", {"EBER1": 12, "EBER2": 12},
                         eber_policy="include")
    assert "TARGET" in _run(cfg)
    assert "TARGET" not in _run(cfg, "--eber-policy", "exclude")


def test_policy_is_recorded_in_the_summary(tmp_path):
    import json
    cfg = _build_fixture(tmp_path / "recorded", {"EBNA1": 12})
    _run(cfg)
    summary = json.loads((cfg.parent / "summary.json").read_text())
    assert summary["eber_policy"] == "exclude"
    assert set(summary["eber_genes_dropped"]) == {"EBER1", "EBER2"}
    resolved = summary["provenance"]["resolved_config"]
    assert set(resolved["latency_genes_requested"]) == set(_LATENCY_GENES)
    assert not (set(resolved["latency_genes_used"]) & EBER_GENES)
