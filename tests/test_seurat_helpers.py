"""`R/rebveal_seurat.R` must agree with the files rebveal really writes.

The helpers had drifted: `add_rebveal_calls` required a `q_value` column that
`positive_cells.csv` does not have, so it stopped on every real output, and
`export_for_rebveal` wrote cell IDs with the `-1` GEM suffix.

Both directions are exercised against real artefacts: the R export is read by
the Python join code, and the caller's own `positive_cells.csv` and
`ebv_positive_cells.csv` (with its `#` header block) are read by the R helper.
Skipped when Rscript or SeuratObject is not installed.
"""
from __future__ import annotations

import csv
import shutil
import subprocess
from pathlib import Path
from typing import List

import pytest

from rebveal._cell_keys import CellKeyReader, check_table_join, read_table_keys
from rebveal._run import _validate_user_metadata
from tests.test_cell_id_join import FORMS, N_B, N_POS, _barcodes, _fixture, _result

R_FILE = Path(__file__).resolve().parents[1] / "R" / "rebveal_seurat.R"
RSCRIPT = shutil.which("Rscript")


def _has_seurat_object() -> bool:
    if RSCRIPT is None:
        return False
    probe = subprocess.run(
        [RSCRIPT, "-e", "quit(status = !requireNamespace('SeuratObject', quietly = TRUE))"],
        capture_output=True)
    return probe.returncode == 0


needs_r = pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
needs_seurat = pytest.mark.skipif(not _has_seurat_object(),
                                  reason="Rscript with SeuratObject not installed")

_PRELUDE = f"""
suppressPackageStartupMessages(library(SeuratObject))
source("{R_FILE}")
make_obj <- function(cells, sample = "S1") {{
    m <- Matrix::Matrix(1, nrow = 3, ncol = length(cells), sparse = TRUE,
                        dimnames = list(paste0("g", 1:3), cells))
    obj <- CreateSeuratObject(counts = m, project = sample)
    obj$celltype <- rep(c("B naive", "CD4 T", "Plasmablast", "pDC"),
                        length.out = length(cells))
    obj
}}
"""


def _r(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([RSCRIPT, "-e", _PRELUDE + code],
                          capture_output=True, text=True)


@needs_r
def test_the_file_parses() -> None:
    r = subprocess.run([RSCRIPT, "-e", f'invisible(parse("{R_FILE}"))'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A real caller run: 6 EBV+ B cells in sample S1."""
    out = tmp_path_factory.mktemp("run")
    header, writer = FORMS["prefixed_bare"]
    called, _ = _result(_fixture(out, header, writer))
    assert len(called) == N_POS
    return out


def _vector(cells: List[str]) -> str:
    return "c(" + ", ".join(f'"{c}"' for c in cells) + ")"


@needs_seurat
@pytest.mark.parametrize("answer_file", ["ebv_positive_cells.csv", "positive_cells.csv"])
@pytest.mark.parametrize("naming", ["{bc}-1", "S1_{bc}-1", "S1_{bc}"])
def test_calls_load_from_both_outputs_under_common_cell_names(
        run_dir: Path, answer_file: str, naming: str) -> None:
    cells = [naming.format(bc=bc) for bc in _barcodes(N_B, seed=0)]
    r = _r(f"""
obj <- add_rebveal_calls(make_obj({_vector(cells)}), "{run_dir / answer_file}")
stopifnot(is.logical(obj$rebveal_call))
cat("N_CALLED", sum(obj$rebveal_call), "\\n")
cat("N_LATENCY", sum(!is.na(obj$rebveal_latency)), "\\n")
cat("N_FDR", sum(!is.na(obj$rebveal_fdr[obj$rebveal_call])), "\\n")
cat("LEVELS", paste(sort(unique(na.omit(obj$rebveal_call_level))), collapse = ","), "\\n")
""")
    assert r.returncode == 0, r.stderr
    assert f"N_CALLED {N_POS}" in r.stdout
    assert f"N_LATENCY {N_POS}" in r.stdout
    assert f"N_FDR {N_POS}" in r.stdout
    with open(run_dir / "ebv_positive_cells.csv") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    if answer_file == "ebv_positive_cells.csv":
        want = sorted({row["call"] for row in rows
                       if row["barcode"] in set(_barcodes(N_B, seed=0))})
        assert f"LEVELS {','.join(want)}" in r.stdout
    else:
        assert "LEVELS high" in r.stdout


@needs_seurat
def test_cells_named_some_other_way_stop_with_examples(run_dir: Path) -> None:
    cells = [f"lane3_{bc}-1" for bc in _barcodes(N_B, seed=0)]
    r = _r(f"""
obj <- add_rebveal_calls(make_obj({_vector(cells)}), "{run_dir / 'ebv_positive_cells.csv'}")
""")
    assert r.returncode != 0
    assert cells[0] in r.stderr and "S1_" in r.stderr
    fixed = _r(f"""
obj <- make_obj({_vector(cells)})
obj$lib <- "S1"
obj <- add_rebveal_calls(obj, "{run_dir / 'ebv_positive_cells.csv'}", sample_col = "lib")
cat("N_CALLED", sum(obj$rebveal_call), "\\n")
""")
    assert fixed.returncode == 0, fixed.stderr
    assert f"N_CALLED {N_POS}" in fixed.stdout


@needs_seurat
def test_export_is_what_the_python_side_joins_on(tmp_path: Path) -> None:
    bcs = _barcodes(40, seed=3)
    cells = [f"{bc}-1" for bc in bcs]
    r = _r(f"""
export_for_rebveal(make_obj({_vector(cells)}), "{tmp_path}", "demo")
""")
    assert r.returncode == 0, r.stderr
    meta, ncount = tmp_path / "demo_metadata.csv", tmp_path / "demo_ncount.csv"
    _validate_user_metadata(str(meta))

    with open(meta, newline="") as f:
        rows = list(csv.DictReader(f))
    assert [row["cell"] for row in rows] == [f"S1_{bc}" for bc in bcs]
    assert {row["is_b_cell"] for row in rows} == {"TRUE", "FALSE"}
    by_type = {row["celltype"]: row["is_b_cell"] for row in rows}
    assert by_type == {"B naive": "TRUE", "CD4 T": "FALSE",
                       "Plasmablast": "TRUE", "pDC": "FALSE"}

    md_reader = CellKeyReader(["S1"], "metadata")
    nc_reader = CellKeyReader(["S1"], "ncount")
    md_keys = read_table_keys(str(meta), md_reader)
    nc_keys = read_table_keys(str(ncount), nc_reader)
    assert md_keys == nc_keys == {("S1", bc) for bc in bcs}
    check_table_join(md_reader, md_keys, nc_keys, "the depth table")
