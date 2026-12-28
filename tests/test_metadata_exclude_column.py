"""A cell can be set aside: `exclude` keeps it out of BOTH the B set and the
non-B negative set, without turning it into an empty droplet.

WHY
---
1.17.1 has two buckets and no third option. Every metadata row is either a B
cell (`is_b_cell` TRUE) or part of the non-B negative set, and any barcode
absent from the metadata is treated as an empty droplet. So a doublet-flagged
or evidence-poor barcode had exactly two fates: it either joined the cells
under test, or it joined the one population that has to be clean because it
defines the background rate and calibrates the threshold.

Dropping such rows from the file is not equivalent: a dropped barcode with a
depth in `ncount` becomes an EMPTY DROPLET, i.e. part of the ambient reference,
which is a different wrong answer.

Re-gated labels make this concrete: one library is 26,196 B_confident /
7,919 ambiguous / 218 nonB_confident, so under 1.17.1 the ambiguous 7,919
would have to go somewhere, and either destination corrupts a denominator.

CONTRACT
--------
- `exclude` TRUE  -> a real cell, in NEITHER set, NOT an empty droplet,
                     never called, invisible to calibration and to the
                     ambient/empty-droplet model.
- absent column, empty value, or anything not TRUE/1 -> FALSE (1.17.1
  behaviour, byte for byte).
- the count reaches summary.json as `n_excluded_cells`.
"""
from __future__ import annotations

import csv
import json
import pickle
import re
import subprocess
import sys
from pathlib import Path

import pytest

import rebveal
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

_LATENCY = ["EBNA1", "LMP1", "LMP2A"]
_LYTIC = ["BZLF1"]

N_B = 60
N_NONB = 120
N_EMPTY = 300
#: `empty_vec` is built from barcodes PRESENT IN THE PICKLE, and `load_pickle`
#: drops a barcode with no surviving molecule, so only the 150 empties given
#: signal below are ever counted as empty droplets.
N_EMPTY_IN_PICKLE = 150
CALIB_ROW = re.compile(r"t=([0-9.]+): FP=(\d+)/(\d+) \(tested=(\d+)")


def _umis(n, tag):
    return {f"U{tag}{i:05d}": 2 for i in range(n)}


def _bcs():
    b = [f"B{i:04d}" for i in range(N_B)]
    nb = [f"N{i:04d}" for i in range(N_NONB)]
    em = [f"E{i:04d}" for i in range(N_EMPTY)]
    return b, nb, em


def _fixture(out_dir, exclude=None, exclude_column=True, exclude_value="TRUE",
             drop_rows=None):
    """One sample: B cells, non-B cells, empties with depth.

    `exclude` is the set of barcodes whose `exclude` cell is `exclude_value`.
    `exclude_column=False` omits the column entirely (the 1.17.1 file shape).
    `drop_rows` omits those barcodes from the metadata altogether -- 1.17.1's
    only way to keep a cell out of both sets, and the reason it is not a
    substitute: the barcode keeps its `ncount` depth and becomes ambient.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    b, nb, em = _bcs()
    exclude = set(exclude or ())
    drop_rows = set(drop_rows or ())

    inner = {}
    for i, bc in enumerate(b):
        # 6 B cells carry a real latency load, the rest carry nothing
        inner[bc] = {"LMP2A": _umis(14, f"b{i}")} if i < 6 else {}
    for i, bc in enumerate(nb):
        # 10 non-B cells carry 2 latency molecules (testable by calibration),
        # 30 carry one (counted, not testable), the remaining 80 carry nothing
        if i < 10:
            inner[bc] = {"EBNA1": _umis(2, f"n{i}")}
        elif i < 40:
            inner[bc] = {"EBNA1": _umis(1, f"n{i}")}
        else:
            inner[bc] = {}
    for i, bc in enumerate(em):
        inner[bc] = {"EBNA1": _umis(1, f"e{i}")} if i < 150 else {}

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner, 0.2: inner, 0.3: inner, 0.4: inner}}, f)
    mark_fragment_counted(out_dir / "rebveal_cell_genes.pkl")

    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "nCount_RNA"])
        for bc in b + nb:
            w.writerow(["S1", bc, 5000])
        for bc in em:
            w.writerow(["S1", bc, 120])

    header = ["sample", "barcode", "is_b_cell"] + (["exclude"] if exclude_column else [])
    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for bc in b + nb:
            if bc in drop_rows:
                continue
            row = ["S1", bc, "TRUE" if bc.startswith("B") else "FALSE"]
            if exclude_column:
                row.append(exclude_value if bc in exclude else "FALSE")
            w.writerow(row)

    (out_dir / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'eber_policy: include\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false, min_latency_umi: 2}\n'
        f'latency_genes: [{", ".join(_LATENCY)}]\n'
        f'lytic_genes: [{", ".join(_LYTIC)}]\n'
    )
    return out_dir / "config.yaml"


def _run(cfg, *extra):
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg), *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-4000:]
    with open(cfg.parent / "positive_cells.csv", newline="") as f:
        rows = {row["barcode"]: row for row in csv.DictReader(f)}
    summary = json.loads((cfg.parent / "summary.json").read_text())
    calib = {float(m.group(1)): dict(n_fp=int(m.group(2)), n_nonb=int(m.group(3)),
                                     tested=int(m.group(4)))
             for m in (CALIB_ROW.search(ln) for ln in r.stdout.splitlines()) if m}
    return rows, summary, calib


# --------------------------------------------------------------------------
# no column, or a non-TRUE value: 1.17.1 behaviour, unchanged
# --------------------------------------------------------------------------
def test_no_exclude_column_is_unchanged_and_reports_zero(tmp_path):
    rows, s, calib = _run(_fixture(tmp_path / "nocol", exclude_column=False))
    assert s["n_excluded_cells"] == 0
    assert s["n_b_cells"] == N_B
    assert s["n_nonb_cells"] == N_NONB
    assert s["n_empty_droplets"] == N_EMPTY_IN_PICKLE
    assert calib[0.1]["n_nonb"] == N_NONB


def test_column_of_all_false_is_identical_to_no_column(tmp_path):
    a = _fixture(tmp_path / "a", exclude_column=False)
    b = _fixture(tmp_path / "b", exclude=(), exclude_column=True)
    rows_a, sa, ca = _run(a)
    rows_b, sb, cb = _run(b)
    assert (a.parent / "positive_cells.csv").read_text() == \
           (b.parent / "positive_cells.csv").read_text()
    assert ca == cb
    for k in ("n_b_cells", "n_nonb_cells", "n_empty_droplets", "n_calls",
              "n_excluded_cells", "dispersion_source", "glm_latency_source",
              "sample_thresholds", "threshold_calibrated"):
        assert sa[k] == sb[k], k


@pytest.mark.parametrize("value", ["", "FALSE", "false", "0", "NA", "no"])
def test_only_true_excludes(tmp_path, value):
    """An unparseable or empty value must not silently remove a cell."""
    _b, nb, _e = _bcs()
    cfg = _fixture(tmp_path / f"v{value or 'blank'}", exclude=set(nb[:25]),
                   exclude_value=value)
    _rows, s, calib = _run(cfg)
    assert s["n_excluded_cells"] == 0
    assert s["n_nonb_cells"] == N_NONB
    assert calib[0.1]["n_nonb"] == N_NONB


@pytest.mark.parametrize("value", ["TRUE", "true", "True", "1"])
def test_true_spellings_all_exclude(tmp_path, value):
    _b, nb, _e = _bcs()
    cfg = _fixture(tmp_path / f"t{value}", exclude=set(nb[:25]), exclude_value=value)
    _rows, s, _calib = _run(cfg)
    assert s["n_excluded_cells"] == 25


# --------------------------------------------------------------------------
# the contract
# --------------------------------------------------------------------------
def test_excluded_nonb_shrink_the_calibration_denominator_exactly(tmp_path):
    _b, nb, _e = _bcs()
    drop = set(nb[40:70])          # 30 zero-signal non-B cells
    base = _run(_fixture(tmp_path / "base", exclude=()))
    cut = _run(_fixture(tmp_path / "cut", exclude=drop))
    assert cut[1]["n_excluded_cells"] == 30
    assert cut[1]["n_nonb_cells"] == N_NONB - 30
    assert cut[1]["n_b_cells"] == base[1]["n_b_cells"] == N_B
    for t in (0.1, 0.2, 0.3, 0.4):
        assert cut[2][t]["n_nonb"] == base[2][t]["n_nonb"] - 30, t
        assert cut[2][t]["tested"] == base[2][t]["tested"], "none of the 30 was testable"


def test_excluding_the_signal_carrying_nonb_removes_them_from_the_test_set(tmp_path):
    """The 10 testable non-B cells are the ones calibration scores."""
    _b, nb, _e = _bcs()
    base = _run(_fixture(tmp_path / "base2", exclude=()))
    cut = _run(_fixture(tmp_path / "cut2", exclude=set(nb[:10])))
    assert cut[2][0.1]["tested"] == base[2][0.1]["tested"] - 10
    assert cut[2][0.1]["n_nonb"] == base[2][0.1]["n_nonb"] - 10


def test_an_excluded_cell_is_not_an_empty_droplet(tmp_path):
    """The whole point, on the 10 non-B cells that DO appear in the pickle."""
    _b, nb, _e = _bcs()
    drop = set(nb[:10])
    base = _run(_fixture(tmp_path / "base3", exclude=()))
    cut = _run(_fixture(tmp_path / "cut3", exclude=drop))
    assert base[1]["n_empty_droplets"] == N_EMPTY_IN_PICKLE
    assert cut[1]["n_empty_droplets"] == N_EMPTY_IN_PICKLE
    assert cut[1]["n_nonb_cells"] == N_NONB - 10


def test_excluding_is_not_the_same_as_deleting_the_row(tmp_path):
    """Deleting the row makes the barcode AMBIENT; excluding it does not.

    This is why the column is needed at all. Both ways keep the cell out of
    the two scored sets, but a deleted row with a depth in `ncount` lands in
    `empty_vec`, i.e. in the ambient reference the test is measured against.
    """
    _b, nb, _e = _bcs()
    victims = set(nb[:10])         # in the pickle, 2 latency molecules each
    excluded = _run(_fixture(tmp_path / "exc", exclude=victims))
    deleted = _run(_fixture(tmp_path / "del", drop_rows=victims))
    assert deleted[1]["n_empty_droplets"] == N_EMPTY_IN_PICKLE + 10, (
        "premise: a deleted row becomes an empty droplet")
    assert excluded[1]["n_empty_droplets"] == N_EMPTY_IN_PICKLE
    assert excluded[1]["n_nonb_cells"] == deleted[1]["n_nonb_cells"] == N_NONB - 10
    assert excluded[1]["n_excluded_cells"] == 10
    assert deleted[1]["n_excluded_cells"] == 0


def test_excluded_b_cells_leave_the_rate_denominator_and_are_never_called(tmp_path):
    b, _nb, _e = _bcs()
    drop = set(b[:6])              # exactly the B cells carrying signal
    base = _run(_fixture(tmp_path / "base4", exclude=()))
    cut = _run(_fixture(tmp_path / "cut4", exclude=drop))
    assert base[1]["n_calls"] > 0, "premise: those 6 are callable when included"
    assert cut[1]["n_b_cells"] == N_B - 6
    assert cut[1]["n_excluded_cells"] == 6
    assert not (set(cut[0]) & drop), "an excluded cell must never be called"
    assert cut[1]["n_calls"] == 0


def test_exclusion_wins_over_a_conflicting_duplicate_row(tmp_path):
    """A barcode listed twice, once excluded, is excluded. The negative set
    staying clean is the point, so that is how the conflict resolves."""
    b, nb, _e = _bcs()
    cfg = _fixture(tmp_path / "dup", exclude=set(nb[:5]) | set(b[:3]))
    with open(cfg.parent / "rebveal_metadata.csv", "a", newline="") as f:
        w = csv.writer(f)
        for bc in list(nb[:5]) + list(b[:3]):   # same barcodes, exclude FALSE
            w.writerow(["S1", bc, "TRUE" if bc.startswith("B") else "FALSE", "FALSE"])
    _rows, s, calib = _run(cfg)
    assert s["n_excluded_cells"] == 8
    assert s["n_nonb_cells"] == N_NONB - 5
    assert s["n_b_cells"] == N_B - 3
    assert calib[0.1]["n_nonb"] == N_NONB - 5


def test_excluded_cells_are_counted_per_sample_in_the_summary(tmp_path):
    _b, nb, _e = _bcs()
    _rows, s, _calib = _run(_fixture(tmp_path / "persample", exclude=set(nb[:12])))
    assert s["n_excluded_cells"] == 12
    assert s["per_sample_excluded_cells"] == {"S1": 12}
