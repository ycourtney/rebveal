"""Black-box acceptance tests for the `eber_candidate` tier (rebveal 1.18.0).

Written from the specification alone, by someone who has not seen the
implementation. Nothing here imports or names a new internal: every test runs
the real `rebveal call` stage on a small synthetic run and reads the files it
writes (`ebv_positive_cells.csv`, `positive_cells.csv`, `summary.json`).

What the spec promises, in short. A B cell that was never tested (fewer than 2
latency-panel molecules) but holds at least one EBER1/EBER2 molecule with
enough reads and a clean UMI is written as `call = eber_candidate`. It is never
counted as EBV+: the `high` set, every `fdr`, `positive_cells.csv` and
`summary.json["n_calls"]` are identical with the tier on and off.

How configuration reaches the caller here (the implementation must match):

* inputs live in one directory: `rebveal_cell_genes.pkl` (v2,
  `{sample: {threshold: {barcode: {gene: {UMI: reads}}}}}`),
  `rebveal_ncount.csv`, `rebveal_metadata.csv` and `call_config.yaml`;
* `rebveal call --config <dir>/call_config.yaml --threshold 0.1`;
* `pipeline.eber_policy`, `pipeline.min_reads_per_umi` and the new
  `pipeline.eber_candidates` are keys of the `pipeline:` block of that YAML.
  When `eber_candidates` is absent the tier is on (spec: default true).
"""
from __future__ import annotations

import csv
import json
import pickle
import re
import subprocess
import sys
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Set, Tuple

import pytest

SAMPLE = "S1"
THRESHOLD = 0.1
MIN_READS_PER_UMI = 2
#: 10x template-switch oligo; a UMI sharing 8+ contiguous bases is an artifact.
TSO = "TTTCTTATATGGG"

LATENCY_GENES = ["EBNA1", "LMP1", "LMP2A", "BYRF1_EBNA2", "BART", "EBER1", "EBER2"]
LYTIC_GENES = ["BZLF1"]
#: Late/structural lytic ORFs. Six are seeded so the composition filter has a
#: reference to run against and one cell can be `filtered`.
LATE_LYTIC = ["BcLF1", "BLLF1", "BALF4", "BXLF2", "BFRF3", "BDLF1"]
SEED_GENES = LATENCY_GENES + LYTIC_GENES + LATE_LYTIC
#: gene -> the background B cell holding its single clean 5-read seed molecule.
SEED_CELL: Dict[str, str] = {g: f"BG{i:03d}" for i, g in enumerate(SEED_GENES)}

N_B_BACKGROUND = 200
N_NONB = 150
N_EMPTY = 60

#: Barcodes of the cells each test is about.
POSITIVES = ("POS1", "POS2")
CANDIDATE = "CAND"            # the real-data case from the spec
NONB_TWIN = "NONBTWIN"        # the same molecules in a non-B cell
TSO_CELL = "TSOCELL"          # only EBER molecule has the TSO-fragment UMI
HOMOPOLYMER_CELL = "HOMOCELL"  # only EBER molecule has a homopolymer UMI
N_BASE_CELL = "NBASECELL"     # only EBER molecule has an N in its UMI
ONE_READ_CELL = "ONEREAD"     # only EBER molecule has 1 read (floor is 2)
TESTED_CELL = "TESTED2"       # 2 clean EBER molecules: tested, not significant
PLAIN_CELL = "PLAINLMP1"      # 1 LMP1 molecule, no EBER: ordinary sub-threshold
FILTERED_CELL = "LATELYTIC"   # significant, late-lytic-dominant: `filtered`

CANDIDATE_MOLECULES: Dict[str, Dict[str, int]] = {
    "EBER1": {"TTCGTCTTTG": 4},
    "BART": {"GTGCACGGAT": 1},
}

#: Every B cell the spec makes a candidate when the tier runs: the real-data
#: case, plus the two seed cells holding exactly 1 clean, 5-read EBER molecule.
EXPECTED_CANDIDATES = frozenset(
    {CANDIDATE, SEED_CELL["EBER1"], SEED_CELL["EBER2"]})

KNOWN_CALLS = {"high", "filtered", "eber_candidate", "evidence_only"}
CALL_ORDER = ["high", "filtered", "eber_candidate", "evidence_only"]


# --------------------------------------------------------------------------
# building the synthetic run
# --------------------------------------------------------------------------
def _umi_is_clean(umi: str) -> bool:
    """The spec's UMI screen, restated here only to build clean test UMIs."""
    if set(umi) - set("ACGT"):
        return False
    if re.search(r"A{6}|C{6}|G{6}|T{6}", umi):
        return False
    return not any(umi[i:i + 8] in TSO for i in range(len(umi) - 7))


def _clean_umis(n: int, tag: str, reads: int = 5) -> Dict[str, int]:
    """`n` distinct, screen-passing 10 bp UMIs, each with `reads` reads.

    Deterministic (no RNG): a multiplicative walk over the 4**10 UMI space,
    seeded by the tag, skipping anything the screen would reject.
    """
    out: Dict[str, int] = {}
    x = zlib.crc32(tag.encode())
    while len(out) < n:
        x = (x * 2654435761 + 12345) % (4 ** 10)
        umi = "".join("ACGT"[(x >> (2 * i)) & 3] for i in range(10))
        if _umi_is_clean(umi):
            out[umi] = reads
    return out


@dataclass(frozen=True)
class Scenario:
    """One synthetic run. Frozen, so it can key the run cache."""

    eber_policy: str = "include"
    #: None leaves `pipeline.eber_candidates` out of the config (default on).
    eber_candidates: Optional[bool] = None
    #: False marks the spec's real-data barcode as a non-B cell.
    candidate_is_b: bool = True
    #: True writes a matrix-style pickle: placeholder UMIs, 1 read each.
    matrix_pickle: bool = False


@dataclass(frozen=True)
class RunResult:
    """Everything the caller wrote that these tests read."""

    out_dir: Path
    header: Tuple[str, ...]
    rows: Tuple[Dict[str, str], ...]
    summary: Dict[str, object]
    positive_cells_bytes: bytes
    positive_barcodes: Tuple[str, ...]

    def row(self, barcode: str) -> Optional[Dict[str, str]]:
        hits = [r for r in self.rows if r["barcode"] == barcode]
        assert len(hits) <= 1, f"{barcode} written {len(hits)} times"
        return hits[0] if hits else None

    def call_of(self, barcode: str) -> Optional[str]:
        """The `call` of a barcode, or None when it has no row."""
        row = self.row(barcode)
        return row["call"] if row else None

    def barcodes_with(self, call: str) -> Set[str]:
        return {r["barcode"] for r in self.rows if r["call"] == call}

    def header_lines(self, prefix: str) -> List[str]:
        return [h for h in self.header if h.startswith(prefix)]


def _cells(scn: Scenario) -> Tuple[Dict[str, Dict[str, Dict[str, int]]],
                                   List[str], List[str], List[str]]:
    """(molecules per barcode, B barcodes, non-B barcodes, empty droplets)."""
    inner: Dict[str, Dict[str, Dict[str, int]]] = {}
    b_cells = [f"BG{i:03d}" for i in range(N_B_BACKGROUND)]
    nonb = [f"NB{i:03d}" for i in range(N_NONB)]
    empties = [f"ED{i:03d}" for i in range(N_EMPTY)]
    for bc in b_cells + nonb + empties:
        inner[bc] = {}

    # One seed molecule per gene on background B cells, so every gene of the
    # panel is known to the caller whatever the special cells carry.
    for gene, bc in SEED_CELL.items():
        inner[bc] = {gene: _clean_umis(1, f"seed{gene}")}

    # Ambient EBER: a few non-B cells and empty droplets carry one clean EBER
    # molecule. This is what makes a 2-molecule B cell plausibly ambient, and
    # gives the header's ambient-context line something real to count.
    for i in range(0, N_NONB, 10):
        inner[nonb[i]] = {"EBER1": _clean_umis(1, f"nbamb{i}")}
    for i in range(0, N_EMPTY, 6):
        inner[empties[i]] = {"EBER1": _clean_umis(1, f"edamb{i}")}

    for pos in POSITIVES:
        inner[pos] = {
            "EBNA1": _clean_umis(10, f"{pos}e1"),
            "LMP1": _clean_umis(8, f"{pos}l1"),
            "LMP2A": _clean_umis(6, f"{pos}l2"),
            "BYRF1_EBNA2": _clean_umis(6, f"{pos}e2"),
            "EBER1": _clean_umis(5, f"{pos}eb"),
        }
    inner[CANDIDATE] = {g: dict(u) for g, u in CANDIDATE_MOLECULES.items()}
    inner[NONB_TWIN] = {g: dict(u) for g, u in CANDIDATE_MOLECULES.items()}
    inner[TSO_CELL] = {"EBER1": {"TCTTATATGG": 4}}
    inner[HOMOPOLYMER_CELL] = {"EBER1": {"AAAAAACGTA": 4}}
    inner[N_BASE_CELL] = {"EBER1": {"ACGTNCAGTC": 4}}
    inner[ONE_READ_CELL] = {"EBER1": _clean_umis(1, "oneread", reads=1)}
    inner[TESTED_CELL] = {"EBER1": _clean_umis(2, "tested", reads=4)}
    inner[PLAIN_CELL] = {"LMP1": _clean_umis(1, "plain", reads=4)}
    inner[FILTERED_CELL] = {"EBNA1": _clean_umis(9, "filt_lat"),
                            LATE_LYTIC[0]: _clean_umis(30, "filt_late")}

    b_cells += list(POSITIVES) + [TSO_CELL, HOMOPOLYMER_CELL, N_BASE_CELL,
                                  ONE_READ_CELL, TESTED_CELL, PLAIN_CELL,
                                  FILTERED_CELL]
    nonb.append(NONB_TWIN)
    (b_cells if scn.candidate_is_b else nonb).append(CANDIDATE)

    if scn.matrix_pickle:
        # What a STARsolo-matrix build stores: placeholder UMI names, 1 read.
        k = 0
        for bc, genes in inner.items():
            for gene, umis in list(genes.items()):
                genes[gene] = {f"u{k + j}": 1 for j in range(len(umis))}
                k += len(umis)
    return inner, b_cells, nonb, empties


def _write_inputs(out_dir: Path, scn: Scenario) -> Path:
    """Write the pickle, depth table, metadata and call_config.yaml."""
    out_dir.mkdir(parents=True, exist_ok=True)
    inner, b_cells, nonb, empties = _cells(scn)

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as fh:
        pickle.dump({SAMPLE: {THRESHOLD: inner}}, fh, protocol=4)
    if not scn.matrix_pickle:
        # The counts here are read pairs by construction, so the fixture says
        # what a 1.18.0 build would: without it `rebveal call` stops.
        (out_dir / "rebveal_cell_genes.pkl.reference.json").write_text(
            json.dumps({"read_support_unit": "fragment"}))

    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "nCount_RNA"])
        for bc in b_cells + nonb:
            w.writerow([f"{SAMPLE}_{bc}", 5000])
        for bc in empties:          # in the depth table, absent from metadata
            w.writerow([f"{SAMPLE}_{bc}", 80])

    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "is_b_cell"])
        for bc in b_cells:
            w.writerow([f"{SAMPLE}_{bc}", "TRUE"])
        for bc in nonb:
            w.writerow([f"{SAMPLE}_{bc}", "FALSE"])

    pipeline = ["fdr_t3: 0.01", "fdr_t4: 0.01", "paired: false",
                f"eber_policy: {scn.eber_policy}",
                f"min_reads_per_umi: {1 if scn.matrix_pickle else MIN_READS_PER_UMI}"]
    if scn.eber_candidates is not None:
        pipeline.append(f"eber_candidates: {'true' if scn.eber_candidates else 'false'}")
    cfg = out_dir / "call_config.yaml"
    cfg.write_text(
        f'samples:\n  - name: "{SAMPLE}"\n'
        f'output_dir: "{out_dir}"\n'
        "pipeline:\n" + "".join(f"  {line}\n" for line in pipeline)
        + f'latency_genes: [{", ".join(LATENCY_GENES)}]\n'
        f'lytic_genes: [{", ".join(LYTIC_GENES)}]\n')
    return cfg


def _run_call(out_dir: Path, scn: Scenario) -> RunResult:
    """Run `rebveal call` on a fresh copy of the scenario and read its outputs."""
    cfg = _write_inputs(out_dir, scn)
    proc = subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "call", "--config", str(cfg),
         "--threshold", str(THRESHOLD)],
        capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]

    answer = out_dir / "ebv_positive_cells.csv"
    assert answer.exists(), (
        "the caller wrote no ebv_positive_cells.csv:\n" + proc.stdout[-3000:])
    text = answer.read_text().splitlines()
    header = tuple(line for line in text if line.startswith("#"))
    rows = tuple(csv.DictReader(line for line in text if not line.startswith("#")))
    positive = out_dir / "positive_cells.csv"
    with open(positive, newline="") as fh:
        positive_barcodes = tuple(r["barcode"] for r in csv.DictReader(fh))
    return RunResult(
        out_dir=out_dir, header=header, rows=rows,
        summary=json.loads((out_dir / "summary.json").read_text()),
        positive_cells_bytes=positive.read_bytes(),
        positive_barcodes=positive_barcodes)


@pytest.fixture(scope="module")
def run(tmp_path_factory: pytest.TempPathFactory) -> Callable[[Scenario], RunResult]:
    """`run(Scenario(...))` -> RunResult, one caller invocation per scenario."""
    cache: Dict[Scenario, RunResult] = {}

    def _get(scn: Scenario) -> RunResult:
        if scn not in cache:
            cache[scn] = _run_call(tmp_path_factory.mktemp("eber_cand"), scn)
        return cache[scn]

    return _get


TIER_ON = Scenario(eber_candidates=True)
TIER_OFF = Scenario(eber_candidates=False)
TIER_DEFAULT = Scenario()
POLICY_EXCLUDE = Scenario(eber_policy="exclude")
CANDIDATE_NOT_B = Scenario(candidate_is_b=False)
MATRIX_PICKLE = Scenario(matrix_pickle=True)


def _candidates(result: RunResult) -> Set[str]:
    return result.barcodes_with("eber_candidate")


def _count_after(lines: Sequence[str], prefix: str) -> int:
    """The integer that follows `prefix` on the one header line starting with it."""
    assert len(lines) == 1, f"expected one header line starting {prefix!r}, got {lines}"
    m = re.match(r"\s*([\d,]+)", lines[0][len(prefix):])
    assert m, f"no number after {prefix!r} in {lines[0]!r}"
    return int(m.group(1).replace(",", ""))


HIGH_LINE = "# EBV+ CELLS (call == high):"
CANDIDATE_LINE = "# EBER CANDIDATES (call == eber_candidate):"


# --------------------------------------------------------------------------
# the fixture itself (passes before the feature exists)
# --------------------------------------------------------------------------
def test_fixture_runs_the_caller_and_calls_the_strong_positives_high(
        run: Callable[[Scenario], RunResult]) -> None:
    """Baseline: the synthetic run completes and its two real cells are `high`."""
    result = run(TIER_OFF)
    assert result.barcodes_with("high") == set(POSITIVES)
    assert set(result.positive_barcodes) == set(POSITIVES)
    assert result.summary["n_calls"] == len(POSITIVES)
    assert result.call_of(FILTERED_CELL) == "filtered"
    # The run has ambient to measure: empty droplets carrying EBV molecules.
    assert int(str(result.summary["n_empty_droplets"])) >= 1
    for pos in POSITIVES:
        row = result.row(pos)
        assert row is not None and row["fdr"] != ""


def test_strong_positives_stay_high_under_eber_policy_exclude(
        run: Callable[[Scenario], RunResult]) -> None:
    assert run(POLICY_EXCLUDE).barcodes_with("high") == set(POSITIVES)


# --------------------------------------------------------------------------
# 1. the real-data case
# --------------------------------------------------------------------------
def test_real_data_single_eber_molecule_b_cell_is_an_eber_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    """EBER1 on 1 UMI at 4 reads, BART on 1 read, floor 2, policy include."""
    row = run(TIER_ON).row(CANDIDATE)
    assert row is not None, "the cell has no row in ebv_positive_cells.csv"
    assert row["call"] == "eber_candidate"
    assert row["fdr"] == "", "a candidate was never tested, so it has no FDR"
    assert row["tier"] == ""
    assert row["n_latency_umi"] != ""
    # The BART molecule has 1 read and falls to the read floor, leaving EBER1.
    assert int(float(row["n_latency_umi"])) == 1


def test_candidate_why_names_eber_and_says_it_is_not_counted_as_ebv_positive(
        run: Callable[[Scenario], RunResult]) -> None:
    row = run(TIER_ON).row(CANDIDATE)
    assert row is not None and row["call"] == "eber_candidate"
    why = row["why"].lower()
    assert "eber" in why, why
    assert "not" in why, why
    assert "ebv+" in why or "ebv-positive" in why or "ebv positive" in why, why


def test_candidate_why_gives_the_gene_the_read_support_and_that_it_was_untested(
        run: Callable[[Scenario], RunResult]) -> None:
    """Spec: how many molecules, which gene(s), best read support, not tested."""
    row = run(TIER_ON).row(CANDIDATE)
    assert row is not None and row["call"] == "eber_candidate"
    why = row["why"].lower()
    assert "eber1" in why and "eber2" not in why, why
    assert re.search(r"\b4\b", why), f"best read support (4) not stated: {why}"
    assert "tested" in why, why


def test_exactly_the_untested_clean_eber_b_cells_are_candidates(
        run: Callable[[Scenario], RunResult]) -> None:
    """The rule is an `iff`: the real-data cell and the two cells holding one
    clean 5-read EBER1 / EBER2 molecule, and nothing else."""
    assert _candidates(run(TIER_ON)) == set(EXPECTED_CANDIDATES)


def test_tier_is_on_when_the_key_is_absent(
        run: Callable[[Scenario], RunResult]) -> None:
    """`pipeline.eber_candidates` defaults to true."""
    assert run(TIER_DEFAULT).call_of(CANDIDATE) == "eber_candidate"
    assert _candidates(run(TIER_DEFAULT)) == _candidates(run(TIER_ON)) != set()


# --------------------------------------------------------------------------
# 2-7. what must never become a candidate
# --------------------------------------------------------------------------
def test_no_candidate_under_eber_policy_exclude(
        run: Callable[[Scenario], RunResult]) -> None:
    result = run(POLICY_EXCLUDE)
    assert _candidates(result) == set()
    assert result.summary.get("n_eber_candidates", 0) == 0


def test_a_non_b_cell_is_never_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    """Same barcode, same molecules, labelled non-B; and a non-B twin beside
    the real candidate in the ordinary run."""
    assert run(CANDIDATE_NOT_B).call_of(CANDIDATE) != "eber_candidate"
    assert run(CANDIDATE_NOT_B).call_of(NONB_TWIN) != "eber_candidate"
    assert run(TIER_ON).call_of(NONB_TWIN) != "eber_candidate"
    # The run really did have the tier on: its B-cell counterpart is a candidate.
    assert run(TIER_ON).call_of(CANDIDATE) == "eber_candidate"


def test_tso_fragment_umi_is_evidence_only_not_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    result = run(TIER_ON)
    assert result.call_of(TSO_CELL) == "evidence_only"
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_homopolymer_umi_is_not_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    result = run(TIER_ON)
    assert result.call_of(HOMOPOLYMER_CELL) == "evidence_only"
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_umi_with_a_non_acgt_base_is_not_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    result = run(TIER_ON)
    assert result.call_of(N_BASE_CELL) == "evidence_only"
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_a_cell_whose_eber_was_all_screened_out_says_why(
        run: Callable[[Scenario], RunResult]) -> None:
    """Spec: such a cell stays `evidence_only`, and its `why` names the reason.

    Kept loose: the reason must differ from the one an ordinary sub-threshold
    cell gets, and must talk about the UMI.
    """
    result = run(TIER_ON)
    plain = result.row(PLAIN_CELL)
    assert plain is not None and plain["call"] == "evidence_only"
    for bc in (TSO_CELL, HOMOPOLYMER_CELL, N_BASE_CELL):
        row = result.row(bc)
        assert row is not None and row["call"] == "evidence_only", bc
        assert row["why"] != plain["why"], bc
        assert "umi" in row["why"].lower(), (bc, row["why"])


def test_eber_molecule_below_the_read_floor_is_not_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    """1 read under `min_reads_per_umi: 2` is not a molecule at all."""
    result = run(TIER_ON)
    assert result.call_of(ONE_READ_CELL) != "eber_candidate"
    assert result.call_of(ONE_READ_CELL) in (None, "evidence_only")
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_a_tested_non_significant_cell_stays_evidence_only(
        run: Callable[[Scenario], RunResult]) -> None:
    """2 clean EBER1 molecules: at the floor, so tested, and not significant.

    The cell sits exactly at the 2-molecule floor against a background in which
    1 non-B cell in 10 carries an EBER molecule; the caller does not call it.
    """
    result = run(TIER_ON)
    assert TESTED_CELL not in result.barcodes_with("high"), (
        "fixture drifted: the caller now calls the 2-EBER-molecule cell")
    assert result.call_of(TESTED_CELL) == "evidence_only"
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_a_sub_threshold_cell_without_eber_is_not_a_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    """1 LMP1 molecule: untested, but no EBER, so it is plain evidence_only."""
    result = run(TIER_ON)
    assert result.call_of(PLAIN_CELL) == "evidence_only"
    assert result.call_of(CANDIDATE) == "eber_candidate", "tier was not running"


def test_a_pickle_without_per_umi_read_support_yields_no_candidate(
        run: Callable[[Scenario], RunResult]) -> None:
    """A matrix-built pickle cannot be screened, so the tier is off for it,
    and the header says so."""
    result = run(MATRIX_PICKLE)
    assert _candidates(result) == set()
    reasons = ("read support", "per-umi", "per umi", "matrix", "could not",
               "cannot", "not run", "not screened", "unavailable")
    said = [h for h in result.header
            if "candidate" in h.lower() and any(w in h.lower() for w in reasons)]
    assert said, "the header does not say the EBER candidate tier could not run"


# --------------------------------------------------------------------------
# 8. the switch, and the invariants it must not disturb
# --------------------------------------------------------------------------
def test_switch_off_yields_zero_candidates(
        run: Callable[[Scenario], RunResult]) -> None:
    off = run(TIER_OFF)
    assert _candidates(off) == set()
    assert off.summary.get("n_eber_candidates", 0) == 0
    assert _candidates(run(TIER_ON)), "nothing to switch off: tier on found none"


def test_high_calls_fdr_positive_cells_and_n_calls_are_identical_on_and_off(
        run: Callable[[Scenario], RunResult]) -> None:
    on, off = run(TIER_ON), run(TIER_OFF)
    assert _candidates(on), "the tier produced no candidate, nothing is proven"
    assert on.barcodes_with("high") == off.barcodes_with("high") == set(POSITIVES)
    for bc in sorted(on.barcodes_with("high")):
        row_on, row_off = on.row(bc), off.row(bc)
        assert row_on is not None and row_off is not None
        assert row_on["fdr"] == row_off["fdr"], bc
    assert on.positive_cells_bytes == off.positive_cells_bytes
    assert on.summary["n_calls"] == off.summary["n_calls"]


def test_every_non_candidate_row_is_unchanged_by_the_tier(
        run: Callable[[Scenario], RunResult]) -> None:
    """The tier only relabels: no row appears, disappears, or changes `fdr`."""
    on, off = run(TIER_ON), run(TIER_OFF)
    assert {r["barcode"] for r in on.rows} == {r["barcode"] for r in off.rows}
    fdr_on = {r["barcode"]: r["fdr"] for r in on.rows if r["call"] != "eber_candidate"}
    fdr_off = {r["barcode"]: r["fdr"] for r in off.rows}
    assert all(fdr_off[bc] == fdr for bc, fdr in fdr_on.items())
    for bc in _candidates(on):
        assert off.call_of(bc) == "evidence_only", bc


# --------------------------------------------------------------------------
# 9-10. header and summary
# --------------------------------------------------------------------------
def test_header_high_count_and_rate_do_not_move_with_the_tier(
        run: Callable[[Scenario], RunResult]) -> None:
    on, off = run(TIER_ON), run(TIER_OFF)
    assert _candidates(on), "the tier produced no candidate, nothing is proven"
    assert on.header_lines(HIGH_LINE) == off.header_lines(HIGH_LINE)
    assert _count_after(on.header_lines(HIGH_LINE), HIGH_LINE) == len(POSITIVES)
    assert on.header_lines("#   rate:") == off.header_lines("#   rate:")


def test_header_reports_the_number_of_candidates(
        run: Callable[[Scenario], RunResult]) -> None:
    on = run(TIER_ON)
    n = _count_after(on.header_lines(CANDIDATE_LINE), CANDIDATE_LINE)
    assert n == len(_candidates(on)) >= 1


def test_header_candidate_line_sits_directly_under_the_rate(
        run: Callable[[Scenario], RunResult]) -> None:
    header = list(run(TIER_ON).header)
    (i_rate,) = [i for i, h in enumerate(header) if h.startswith("#   rate:")]
    assert header[i_rate + 1].startswith(CANDIDATE_LINE), header[i_rate:i_rate + 3]
    (i_high,) = [i for i, h in enumerate(header) if h.startswith(HIGH_LINE)]
    assert i_high < i_rate


def test_header_legend_documents_the_new_call_value(
        run: Callable[[Scenario], RunResult]) -> None:
    legend = "\n".join(run(TIER_ON).header)
    assert re.search(r"call\s*=\s*eber_candidate", legend), (
        "no `call=eber_candidate` entry in the legend")


def test_summary_counts_the_candidates(
        run: Callable[[Scenario], RunResult]) -> None:
    on = run(TIER_ON)
    assert "n_eber_candidates" in on.summary
    assert on.summary["n_eber_candidates"] == len(_candidates(on)) >= 1


# --------------------------------------------------------------------------
# 11-12. row order and the closed set of call values
# --------------------------------------------------------------------------
@pytest.mark.parametrize("scn", [TIER_ON, TIER_OFF, POLICY_EXCLUDE],
                         ids=["tier_on", "tier_off", "policy_exclude"])
def test_rows_are_sorted_high_filtered_candidate_evidence_only(
        run: Callable[[Scenario], RunResult], scn: Scenario) -> None:
    calls = [r["call"] for r in run(scn).rows]
    assert set(calls) <= KNOWN_CALLS
    ranks = [CALL_ORDER.index(c) for c in calls]
    assert ranks == sorted(ranks), calls


def test_candidate_rows_sit_between_the_calls_and_evidence_only(
        run: Callable[[Scenario], RunResult]) -> None:
    """The ordering test above is vacuous without a candidate row; this is not."""
    calls = [r["call"] for r in run(TIER_ON).rows]
    assert "eber_candidate" in calls
    first = calls.index("eber_candidate")
    last = len(calls) - 1 - calls[::-1].index("eber_candidate")
    assert set(calls[:first]) <= {"high", "filtered"}
    assert set(calls[last + 1:]) <= {"evidence_only"}
    assert "evidence_only" in calls[last + 1:]


@pytest.mark.parametrize(
    "scn", [TIER_ON, TIER_OFF, TIER_DEFAULT, POLICY_EXCLUDE, CANDIDATE_NOT_B],
    ids=["tier_on", "tier_off", "tier_default", "policy_exclude", "candidate_not_b"])
def test_call_values_are_a_closed_set(
        run: Callable[[Scenario], RunResult], scn: Scenario) -> None:
    assert {r["call"] for r in run(scn).rows} <= KNOWN_CALLS


# --------------------------------------------------------------------------
# 13. ambient context
# --------------------------------------------------------------------------
def test_header_gives_ambient_context_or_says_not_measured(
        run: Callable[[Scenario], RunResult]) -> None:
    """Best effort per the spec: empty-droplet counts, or "not measured"."""
    on = run(TIER_ON)
    about = [h.lower() for h in on.header
             if re.search(r"eber|ambient|empty", h, re.IGNORECASE)
             and not h.startswith(CANDIDATE_LINE)]
    measured = [h for h in about
                if re.search(r"empty[ -]droplet", h) and re.search(r"\d", h)]
    not_measured = [h for h in about if "not measured" in h]
    assert measured or not_measured, (
        "no header line gives empty-droplet counts for EBER, and none says "
        "the ambient rate was not measured")
