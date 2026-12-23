"""`pipeline.min_reads_per_umi` above 1 cannot be applied to matrix counts.

A library counted off the STARsolo matrix (`count_substrate: matrix`, the
default for `library_prep: v1`, `v2` and `v2.2`) has no per-molecule read
support: STARsolo has already collapsed UMIs, so the build writes each molecule
with a read count of exactly 1. A floor of 2 therefore removes every molecule,
and the sample reads as empty. Nothing about that is a measurement.

The combination has to be refused where it is written (the config) and again
where it would bite (the caller, for a pickle built by hand).
"""
from __future__ import annotations

import gzip
import pickle
import subprocess
import sys
from pathlib import Path

import pytest

import rebveal
from rebveal._build_counts import build_counts
from rebveal._pickle_compat import carries_read_support, load_pickle
from rebveal._run import load_run_config

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"


def _study(tmp_path: Path, prep: str, extra: str = "") -> str:
    cfg = tmp_path / "study.yaml"
    cfg.write_text(
        f"library_prep: {prep}\ngex_absent_ack: true\noutput_dir: out\nstar_index: idx\nwhitelist: wl\n"
        f"samples:\n  - {{name: S1, r1: a, r2: b, cellranger_dir: c}}\n{extra}")
    return str(cfg)


def _solo(tmp_path: Path) -> Path:
    solo = tmp_path / "solo"
    solo.mkdir()
    with gzip.open(solo / "barcodes.tsv.gz", "wt") as f:
        f.write("ACGTACGTACGTACGT\nTTTTACGTACGTACGT\n")
    with gzip.open(solo / "features.tsv.gz", "wt") as f:
        f.write("g1\tLMP1\tGene Expression\ng2\tEBNA1\tGene Expression\n")
    with gzip.open(solo / "matrix.mtx.gz", "wt") as f:
        f.write("%%MatrixMarket matrix coordinate integer general\n"
                "2 2 3\n1 1 4\n2 1 2\n1 2 7\n")
    return solo


@pytest.mark.parametrize("prep", ["v1", "v2", "v2.2"])
def test_matrix_counted_preps_refuse_a_floor_above_one(tmp_path: Path, prep: str) -> None:
    with pytest.raises(ValueError, match="min_reads_per_umi") as err:
        load_run_config(_study(tmp_path, prep, "pipeline:\n  min_reads_per_umi: 2\n"))
    message = str(err.value)
    assert "matrix" in message
    assert "count_substrate: bam" in message


def test_the_top_level_spelling_is_not_a_floor_in_a_run_config(tmp_path: Path) -> None:
    """`rebveal run` forwards only `pipeline:` to the caller, so a top-level
    floor is never applied. It is reported as an ignored key, not refused."""
    load_run_config(_study(tmp_path, "v1", "min_reads_per_umi: 3\n"))


def test_an_explicit_matrix_substrate_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="min_reads_per_umi"):
        load_run_config(_study(
            tmp_path, "none",
            "count_substrate: matrix\npipeline:\n  min_reads_per_umi: 2\n"))


@pytest.mark.parametrize("prep,extra", [
    ("v1", "pipeline:\n  min_reads_per_umi: 1\n"),
    ("v1", ""),
    ("none", "pipeline:\n  min_reads_per_umi: 2\n"),
    ("v1", "count_substrate: bam\npipeline:\n  min_reads_per_umi: 2\n"),
    pytest.param("v2", "pipeline:\n  min_reads_per_umi: 1\n",
                 marks=pytest.mark.requires_private_panels),
    pytest.param("latency16", "pipeline:\n  min_reads_per_umi: 2\n",
                 marks=pytest.mark.requires_private_panels),
    pytest.param("v2", "count_substrate: bam\npipeline:\n  min_reads_per_umi: 2\n",
                 marks=pytest.mark.requires_private_panels),
])
def test_combinations_that_can_be_honoured_still_load(
        tmp_path: Path, prep: str, extra: str) -> None:
    load_run_config(_study(tmp_path, prep, extra))


def test_a_matrix_built_pickle_reports_no_read_support(tmp_path: Path) -> None:
    pkl = tmp_path / "m.pkl"
    build_counts([("S1", str(_solo(tmp_path)))], str(pkl))
    assert carries_read_support(pkl) is False
    assert load_pickle(pkl)["S1"][0.1]["ACGTACGTACGTACGT"] == {"LMP1": 4, "EBNA1": 2}
    # The trap itself: the floor empties the sample.
    assert load_pickle(pkl, min_reads=2)["S1"][0.1] == {}


def test_a_bam_built_pickle_reports_read_support(tmp_path: Path) -> None:
    pkl = tmp_path / "b.pkl"
    with open(pkl, "wb") as f:
        pickle.dump({"S1": {0.1: {"ACGT": {"LMP1": {"AACCGGTTAACC": 1,
                                                    "TTGGCCAATTGG": 1}}}}}, f)
    assert carries_read_support(pkl) is True


def test_the_caller_stops_on_a_hand_built_matrix_pickle(tmp_path: Path) -> None:
    """`rebveal build-counts` then `rebveal call`, with no `library_prep` to check."""
    build_counts([("S1", str(_solo(tmp_path)))], str(tmp_path / "rebveal_cell_genes.pkl"))
    (tmp_path / "rebveal_ncount.csv").write_text("sample,barcode,nCount_RNA\n")
    (tmp_path / "rebveal_metadata.csv").write_text("cell,is_b_cell\n")
    cfg = tmp_path / "config.yaml"
    cfg.write_text(f'samples:\n  - name: "S1"\noutput_dir: "{tmp_path}"\n'
                   "pipeline: {min_reads_per_umi: 2}\n")
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg)],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "min_reads_per_umi" in r.stderr and "Traceback" not in r.stderr
    assert not (tmp_path / "positive_cells.csv").exists()
