"""The numbers a person reads in the answer file must add up.

`n_ebv_umi` counted distinct molecules while `n_latency_umi` summed
(gene, molecule) pairs. LMP2A and LMP2B share exons, so one molecule is
assigned to both and a cell could report more latency molecules than it has
molecules at all. These tests pin the reporting columns, and pin that the
statistics the caller tests on did not move with them.
"""
from __future__ import annotations

import csv
import pickle
import random
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import pytest

import rebveal
from rebveal._primary_output import write_primary_output
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"
N_POS, N_SHARED, N_LMP2A_ONLY, N_EBNA1 = 6, 8, 5, 3


def _umis(n: int, tag: str) -> Dict[str, int]:
    return {f"U{tag}{i:04d}": 2 for i in range(n)}


def _fixture(out: Path, latency: str = "[EBNA1, LMP1, LMP2A, LMP2B]") -> Path:
    """Six B cells whose LMP2 molecules sit under both LMP2A and LMP2B."""
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(3)

    def barcode() -> str:
        return "".join(rng.choice("ACGT") for _ in range(16))

    b = [barcode() for _ in range(60)]
    nb = [barcode() for _ in range(120)]
    em = [barcode() for _ in range(150)]
    inner: Dict[str, dict] = {}
    for i, bc in enumerate(b):
        if i >= N_POS:
            inner[bc] = {}
            continue
        shared = _umis(N_SHARED, f"S{i}")
        inner[bc] = {"LMP2A": {**shared, **_umis(N_LMP2A_ONLY, f"A{i}")},
                     "LMP2B": dict(shared),
                     "EBNA1": _umis(N_EBNA1, f"E{i}"),
                     "EBNA-LP_exon": _umis(2, f"L{i}"),
                     "BZLF1": _umis(1, f"Z{i}")}
    for i, bc in enumerate(nb):
        inner[bc] = {"EBNA1": _umis(2 if i < 10 else 1, f"N{i}")} if i < 40 else {}
    for i, bc in enumerate(em):
        inner[bc] = {"EBNA1": _umis(1, f"M{i}")}
    with open(out / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {t: inner for t in (0.1, 0.2, 0.3, 0.4)}}, f)
    mark_fragment_counted(out / "rebveal_cell_genes.pkl")
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        csv.writer(f).writerows(
            [("sample", "barcode", "nCount_RNA"),
             *[("S1", bc, 5000) for bc in b + nb], *[("S1", bc, 120) for bc in em]])
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        csv.writer(f).writerows(
            [("cell", "is_b_cell"), *[(f"S1_{bc}", "TRUE") for bc in b],
             *[(f"S1_{bc}", "FALSE") for bc in nb]])
    (out / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out}"\neber_policy: include\n'
        "pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n"
        f"latency_genes: {latency}\nlytic_genes: [BZLF1]\n")
    return out / "config.yaml"


@pytest.fixture(scope="module")
def run(tmp_path_factory: pytest.TempPathFactory) -> Tuple[Path, str]:
    out = tmp_path_factory.mktemp("shared")
    cfg = _fixture(out, "[EBNA1, EBNA-LP_exon, EBNA-LP_locus, LMP1, LMP2A, LMP2B]")
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    return out, r.stdout


def _answer(out: Path) -> Tuple[List[str], List[dict]]:
    lines = (out / "ebv_positive_cells.csv").read_text().splitlines()
    header = [line for line in lines if line.startswith("#")]
    body = [line for line in lines if not line.startswith("#")]
    return header, list(csv.DictReader(body))


def _high(out: Path) -> List[dict]:
    rows = [r for r in _answer(out)[1] if r["call"] == "high"]
    assert len(rows) == N_POS
    return rows


def test_latency_molecules_never_exceed_all_molecules(run: Tuple[Path, str]) -> None:
    distinct_latency = N_SHARED + N_LMP2A_ONLY + N_EBNA1 + 2
    for row in _high(run[0]):
        assert int(row["n_latency_umi"]) <= int(row["n_ebv_umi"])
        assert int(row["n_latency_umi"]) == distinct_latency
        assert int(row["n_ebv_umi"]) == distinct_latency + 1
        assert f"{distinct_latency} latency UMI" in row["why"]


def test_the_tested_statistic_still_counts_gene_molecule_pairs(
        run: Tuple[Path, str]) -> None:
    """`obs_latency` is what the model was fitted on; it must not move."""
    pairs = N_SHARED * 2 + N_LMP2A_ONLY + N_EBNA1 + 2
    with open(run[0] / "positive_cells.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == N_POS
    for row in rows:
        assert int(float(row["obs_latency"])) == pairs
        assert int(float(row["obs_total"])) == pairs + 1


def test_latency_loci_are_filled_in(run: Tuple[Path, str]) -> None:
    header, rows = _answer(run[0])
    for row in rows:
        if row["call"] == "high":
            # EBNA1, EBNA-LP, LMP2A, LMP2B: the composition filter's own count.
            assert row["n_latency_loci"] == "4"
        elif row["n_ebv_umi"]:
            assert row["n_latency_loci"] != ""
    legend = "\n".join(header)
    assert "n_latency_loci" in legend and "n_latency_umi" in legend


def test_each_gene_column_appears_once(run: Tuple[Path, str]) -> None:
    with open(run[0] / "positive_cells.csv", newline="") as f:
        reader = csv.reader(f)
        columns = next(reader)
        first = next(reader)
    assert len(columns) == len(set(columns)), sorted(
        c for c in set(columns) if columns.count(c) > 1)
    # Two spellings of one locus share a column; the count must survive it.
    assert first[columns.index("umi_EBNA-LP")] == "2"


def test_the_headline_names_the_column_it_counts(run: Tuple[Path, str]) -> None:
    header, _ = _answer(run[0])
    assert header[1].startswith(f"# EBV+ CELLS (call == high): {N_POS} of 60 B cells")
    assert "HIGH-CONFIDENCE" not in "\n".join(header)
    assert "`confidence` column of positive_cells.csv" in run[1]
    assert "\n  Confidence: high=" not in run[1]


_JARGON = ("IMPORTED", "DIFFERENT substrate", "POISSON BY ASSUMPTION",
           "phi forced", "<=~", "Younis", "T3 null")


def test_the_header_reads_without_a_glossary(run: Tuple[Path, str]) -> None:
    text = "\n".join(_answer(run[0])[0])
    for term in _JARGON:
        assert term not in text, term
    assert "\u2014" not in text and " -- " not in text


def test_a_small_bound_is_not_printed_as_about_zero(tmp_path: Path) -> None:
    path = tmp_path / "ebv_positive_cells.csv"
    decoy = {"calibrated": True, "n_fp": 0, "n_nonb": 180, "n_nonb_tested": 0,
             "tested_known": True, "samples": ["S1"]}
    write_primary_output(path, [], n_bcells=23, decoy=decoy)
    text = path.read_text()
    assert "fewer than 1 of 23 B cells" in text
    assert "2.03%" in text and "0 of 180" in text
