"""What the `call` and `tier` columns of `ebv_positive_cells.csv` really hold.

Pinned against the real caller, because the file's own legend had drifted from
the code:

* `call` takes exactly four values. `high` is every cell in
  `positive_cells.csv`: it passed the T3 test and survived the composition
  filter, or it carries a latency-diagnostic splice junction. `filtered` passed
  T3 and was removed by the composition filter. `eber_candidate` is an
  untested B cell holding a screened EBER molecule below the calling floor
  (tests/test_eber_candidates.py). `evidence_only` is any other B cell
  carrying at least one EBV molecule.
* `marginal` was described in the header legend and is assigned nowhere.
* `tier` was hard-coded to "T3" on every `high` row, including cells that
  failed T3 and were called on a splice junction alone.
* a cell removed by the composition filter and then called on its splice
  junction was written twice, once `high` and once `filtered`.
"""
from __future__ import annotations

import csv
import pickle
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List

import rebveal
from rebveal._precision_filter import LATE_LYTIC_GENES
from tests.test_call_splice_tier import _build_fixture, _run_caller, _umis

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"
#: Donor/acceptor pair the packaged classifier reads as an EBNA2 junction.
EBNA2_JUNCTION = "5000-36097"


def _answer_rows(out_dir: Path) -> List[Dict[str, str]]:
    with open(out_dir / "ebv_positive_cells.csv", newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def _legend(out_dir: Path) -> str:
    with open(out_dir / "ebv_positive_cells.csv") as f:
        return "".join(line for line in f if line.startswith("#"))


def test_a_splice_only_call_is_labelled_with_its_own_tier(tmp_path: Path) -> None:
    """Zero gene-level molecules, one EBNA2 junction: called, but not by T3."""
    cfg = _build_fixture(tmp_path / "splice_only", {},
                         scanner_junction_coords=EBNA2_JUNCTION)
    positives = _run_caller(cfg)
    assert positives["TARGET"]["tier"] == "splice"
    (row,) = [r for r in _answer_rows(cfg.parent) if r["barcode"] == "TARGET"]
    assert row["call"] == "high"
    assert row["tier"] == "splice"
    assert "splice" in row["why"]


def test_a_t3_call_keeps_the_t3_tier(tmp_path: Path) -> None:
    cfg = _build_fixture(tmp_path / "both", {"BYRF1_EBNA2": 9},
                         scanner_junction_coords=EBNA2_JUNCTION)
    _run_caller(cfg)
    (row,) = [r for r in _answer_rows(cfg.parent) if r["barcode"] == "TARGET"]
    assert (row["call"], row["tier"]) == ("high", "T3")


def test_only_four_call_values_exist_and_the_legend_lists_exactly_those(
        tmp_path: Path) -> None:
    cfg = _build_fixture(tmp_path / "values", {"BYRF1_EBNA2": 9},
                         scanner_junction_coords=EBNA2_JUNCTION)
    _run_caller(cfg)
    values = {r["call"] for r in _answer_rows(cfg.parent)}
    assert values == {"high", "evidence_only"}
    legend = _legend(cfg.parent)
    values_in_legend = [line.split()[1] for line in legend.splitlines()
                        if line.startswith("# call=")]
    assert values_in_legend == ["call=high", "call=filtered",
                                "call=eber_candidate", "call=evidence_only"]
    assert "marginal" not in legend
    assert "Filled for call=high and call=eber_candidate." in legend


def _filtered_then_spliced(out_dir: Path) -> Path:
    """TARGET passes T3 on one latency locus plus late-lytic load, so the
    composition filter removes it, and it also carries an EBNA2 junction.

    Five late-lytic genes and a second latency locus are seeded on background
    cells so the filter has a reference to run against.
    """
    cfg = _build_fixture(out_dir, {"BYRF1_EBNA2": 9},
                         scanner_junction_coords=EBNA2_JUNCTION)
    pkl_path = out_dir / "rebveal_cell_genes.pkl"
    with open(pkl_path, "rb") as f:
        pkl = pickle.load(f)
    inner = pkl["S1"][0.1]
    late = sorted(LATE_LYTIC_GENES)[:6]
    for i, gene in enumerate(late):
        inner[f"BG{10 + i:03d}"] = {gene: _umis(1, f"late{i}")}
    inner["TARGET"][late[0]] = _umis(30, "tl")
    with open(pkl_path, "wb") as f:
        pickle.dump(pkl, f)
    return cfg


def test_a_cell_is_never_written_twice(tmp_path: Path) -> None:
    cfg = _filtered_then_spliced(tmp_path / "dup")
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                        "--threshold", "0.1"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "Removed by composition" in r.stdout or "T3 calls after precision filter: 0" in r.stdout, \
        "fixture no longer drives the composition filter"
    rows = _answer_rows(cfg.parent)
    counts = Counter(row["cell_id"] for row in rows)
    assert [c for c, n in counts.items() if n > 1] == []
    (row,) = [r_ for r_ in rows if r_["barcode"] == "TARGET"]
    # It is in positive_cells.csv, so it is a call; the filter's verdict must
    # still be readable on the same row.
    assert row["call"] == "high"
    assert row["tier"] == "splice"
    assert "composition filter" in row["why"]
