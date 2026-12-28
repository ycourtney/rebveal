"""Golden output: BAM -> count pickle -> `rebveal call`, at floors 1 and 2.

The fixture is a synthetic long-R1 library. Almost every sequenced read pair
is 2 alignments with one query name. The expected per-UMI read support and the
expected call rows are checked in beside this file
(`fixtures/golden_read_support/expected.json`).

This gate fails when read support goes back to counting alignments: the
per-UMI numbers double, and the cell whose molecules are each 1 read pair
comes back `high` at a floor of 2.

To rewrite the expectation after a deliberate change, run this file with
`REBVEAL_UPDATE_GOLDEN=1` and read the diff before committing it.
"""
from __future__ import annotations

import csv
import json
import os
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import pytest

from rebveal._build_pickle import build_cohort_pickle, load_gtf_intervals
from tests import test_eber_candidate_acceptance as acc
from tests._synthetic_bam import (Molecules, Read, primary_alignments_per_umi,
                                  read_pair, single_record, write_bam, write_gtf)

EXPECTED_PATH = (Path(__file__).parent / "fixtures" / "golden_read_support"
                 / "expected.json")
FLOORS = (1, 2)
ROW_FIELDS = ("barcode", "call", "tier", "n_ebv_umi", "n_latency_umi")

ONE_PAIR = "GOLDONEPAIR"      # 30 latency molecules, 1 read pair each
DEEP = "GOLDDEEP"             # 30 latency molecules, 3 read pairs each
MIXED = "GOLDMIXED"           # 12 latency molecules: 6 at 1 pair, 6 at 2 pairs
SHORT_R1 = "GOLDSHORTR1"      # 30 molecules, 2 single-record read pairs each
EBER_ONE_PAIR = "GOLDEBERONE"  # 1 EBER molecule, 1 read pair
EBER_TWO_PAIRS = "GOLDEBERTWO"  # 1 EBER molecule, 2 read pairs
GOLD_CELLS = (ONE_PAIR, DEEP, MIXED, SHORT_R1, EBER_ONE_PAIR, EBER_TWO_PAIRS)

SCENARIO = acc.Scenario(eber_candidates=True)
_PANEL = (("EBNA1", 10), ("LMP1", 8), ("LMP2A", 6), ("BYRF1_EBNA2", 6))


def _gold_molecules() -> Tuple[Molecules, Molecules]:
    """(read pairs written as 2 alignments, read pairs written as 1 record)."""
    paired: Molecules = {
        ONE_PAIR: {g: acc._clean_umis(n, f"one{g}", reads=1) for g, n in _PANEL},
        DEEP: {g: acc._clean_umis(n, f"deep{g}", reads=3) for g, n in _PANEL},
        MIXED: {},
        EBER_ONE_PAIR: {"EBER1": acc._clean_umis(1, "eberone", reads=1)},
        EBER_TWO_PAIRS: {"EBER1": acc._clean_umis(1, "ebertwo", reads=2)},
    }
    for gene in ("EBNA1", "LMP1", "LMP2A"):
        umis = acc._clean_umis(4, f"mixed{gene}", reads=1)
        for umi in sorted(umis)[:2]:
            umis[umi] = 2
        paired[MIXED][gene] = umis
    single: Molecules = {
        SHORT_R1: {g: acc._clean_umis(n, f"short{g}", reads=2) for g, n in _PANEL}}
    return paired, single


def _reads() -> List[Read]:
    """Every molecule of the fixture, in a fixed order."""
    background, _b, _nonb, _empties = acc._cells(SCENARIO)
    paired, single = _gold_molecules()
    reads: List[Read] = []
    for molecules, make in ((background, read_pair), (paired, read_pair),
                            (single, single_record)):
        for barcode in sorted(molecules):
            for gene in sorted(molecules[barcode]):
                for umi, n in sorted(molecules[barcode][gene].items()):
                    for i in range(n):
                        reads += make(f"{barcode}.{gene}.{umi}.{i}", gene, barcode, umi)
    return reads


def _genes() -> List[str]:
    background, _b, _nonb, _empties = acc._cells(SCENARIO)
    return sorted({g for cell in background.values() for g in cell})


def _run_floor(out_dir: Path, floor: int) -> Dict[str, object]:
    """Build the pickle from the BAM, call at `floor`, read the answer file."""
    cfg = acc._write_inputs(out_dir, SCENARIO)
    text = cfg.read_text()
    old = f"min_reads_per_umi: {acc.MIN_READS_PER_UMI}"
    assert text.count(old) == 1
    cfg.write_text(text.replace(old, f"min_reads_per_umi: {floor}"))

    genes = _genes()
    gtf = write_gtf(out_dir / "mini.gtf", genes)
    bam = write_bam(out_dir / "mini.bam", genes, _reads())
    pkl = out_dir / "rebveal_cell_genes.pkl"
    built = build_cohort_pickle([(acc.SAMPLE, bam)], load_gtf_intervals(gtf), pkl,
                                mask_bed=None, strand_mode="unstranded")
    at_threshold = built[acc.SAMPLE][acc.THRESHOLD]
    with open(pkl, "wb") as fh:    # the caller reads one threshold here
        pickle.dump({acc.SAMPLE: {acc.THRESHOLD: at_threshold}}, fh, protocol=4)
    for name, value in (("rebveal_ncount.csv", 5000), ("rebveal_metadata.csv", "TRUE")):
        with open(out_dir / name, "a", newline="") as fh:
            writer = csv.writer(fh)
            for barcode in GOLD_CELLS:
                writer.writerow([f"{acc.SAMPLE}_{barcode}", value])

    proc = subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "call", "--config", str(cfg),
         "--threshold", str(acc.THRESHOLD)],
        capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    lines = (out_dir / "ebv_positive_cells.csv").read_text().splitlines()
    rows = list(csv.DictReader(ln for ln in lines if not ln.startswith("#")))
    return {
        "rows": sorted(({f: r[f] for f in ROW_FIELDS} for r in rows),
                       key=lambda r: r["barcode"]),
        "n_calls": json.loads((out_dir / "summary.json").read_text())["n_calls"],
        "fragments": {bc: at_threshold.get(bc, {}) for bc in GOLD_CELLS},
        "alignments": primary_alignments_per_umi(bam, genes),
    }


@pytest.fixture(scope="module")
def observed(tmp_path_factory: pytest.TempPathFactory) -> Dict[str, object]:
    """What the current code produces, in the shape of expected.json."""
    runs = {floor: _run_floor(tmp_path_factory.mktemp(f"golden_floor{floor}"), floor)
            for floor in FLOORS}
    assert runs[1]["fragments"] == runs[2]["fragments"]
    return {
        "fragments_per_umi": runs[1]["fragments"],
        "primary_alignments_per_umi": {
            bc: runs[1]["alignments"][bc] for bc in GOLD_CELLS},
        "calls": {f"floor{floor}": {"n_calls": runs[floor]["n_calls"],
                                    "rows": runs[floor]["rows"]}
                  for floor in FLOORS},
    }


@pytest.fixture(scope="module")
def expected(observed: Dict[str, object]) -> Dict[str, object]:
    if os.environ.get("REBVEAL_UPDATE_GOLDEN") == "1":
        EXPECTED_PATH.parent.mkdir(parents=True, exist_ok=True)
        EXPECTED_PATH.write_text(json.dumps(observed, indent=1, sort_keys=True) + "\n")
    return json.loads(EXPECTED_PATH.read_text())


def _rows(block: Dict[str, object], floor: int) -> Dict[str, Dict[str, str]]:
    return {r["barcode"]: r for r in block["calls"][f"floor{floor}"]["rows"]}


def test_per_umi_read_support_matches_the_golden_file(
        observed: Dict, expected: Dict) -> None:
    assert observed["fragments_per_umi"] == expected["fragments_per_umi"]


def test_the_fixture_would_catch_an_alignment_counter(
        observed: Dict, expected: Dict) -> None:
    """Counted in alignments, the paired cells read exactly double."""
    assert (observed["primary_alignments_per_umi"]
            == expected["primary_alignments_per_umi"])
    frag, aln = expected["fragments_per_umi"], expected["primary_alignments_per_umi"]
    for cell in (ONE_PAIR, DEEP, MIXED, EBER_ONE_PAIR, EBER_TWO_PAIRS):
        for gene, umis in frag[cell].items():
            assert {u: 2 * n for u, n in umis.items()} == aln[cell][gene]
    assert frag[SHORT_R1] == aln[SHORT_R1]


@pytest.mark.parametrize("floor", FLOORS)
def test_call_rows_match_the_golden_file(observed: Dict, expected: Dict,
                                         floor: int) -> None:
    key = f"floor{floor}"
    assert observed["calls"][key]["rows"] == expected["calls"][key]["rows"]
    assert observed["calls"][key]["n_calls"] == expected["calls"][key]["n_calls"]


def test_golden_file_holds_the_calls_a_fragment_count_implies(expected: Dict) -> None:
    """Guards the checked-in file itself against a bad regeneration."""
    one, two = _rows(expected, 1), _rows(expected, 2)
    assert one[ONE_PAIR]["call"] == "high" and one[ONE_PAIR]["n_ebv_umi"] == "30"
    assert two.get(ONE_PAIR, {}).get("call") != "high"
    for floor_rows in (one, two):
        assert floor_rows[DEEP]["call"] == "high"
        assert floor_rows[SHORT_R1]["call"] == "high"
        assert floor_rows[EBER_TWO_PAIRS]["call"] == "eber_candidate"
        assert floor_rows.get(EBER_ONE_PAIR, {}).get("call") != "eber_candidate"
    assert one[MIXED]["n_ebv_umi"] == "12" and two[MIXED]["n_ebv_umi"] == "6"
    assert (expected["calls"]["floor1"]["n_calls"]
            == expected["calls"]["floor2"]["n_calls"] + 1)
