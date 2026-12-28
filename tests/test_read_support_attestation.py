"""An older count pickle meets a read floor only by rebuild or attestation.

Before 1.18.0 read support counted alignments, so a pickle from then can hold
2 reads for 1 read pair. `rebveal call` stops on it when read support is used.
These tests pin every branch around that stop: who is exempt (no molecules,
matrix-built, floor of 1), that a missing sidecar is no easier than an old
one, the recorded attestation that lifts the stop, what `rebveal merge`
carries through, and what `rebveal run` says when there is no BAM to recount.
"""
from __future__ import annotations

import gzip
import json
import logging
import pickle
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional

import click
import pytest

from rebveal._merge_arms import (PICKLE_NAME, merge_sample,
                                 merged_read_support_unit)
from rebveal._pickle_compat import carries_read_support, load_raw
from rebveal._read_support import (ATTEST_SINGLE_RECORD, check_read_support,
                                   read_support_unit,
                                   stale_read_support_message,
                                   validate_attestation)
from tests import test_eber_candidate_acceptance as acc

OLD_SIDECAR = {"contigs": ["NC_007605.1"], "libraries": {}}
FLOOR = ("min_reads_per_umi is 2",)
REAL = {"S1": {0.1: {"CELLA": {"EBER1": {"ACGTACGTAC": 2, "GATCCATGCA": 1}}}}}
MATRIX = {"S1": {0.1: {"CELLA": {"EBER1": {"u0": 1, "u1": 1}}}}}
EMPTY = {"S1": {0.1: {}}}


def _sidecar(pkl: Path) -> Path:
    return Path(str(pkl) + ".reference.json")


def _write(pkl: Path, raw: Dict, sidecar: Optional[Dict]) -> Path:
    pkl.parent.mkdir(parents=True, exist_ok=True)
    with open(pkl, "wb") as fh:
        pickle.dump(raw, fh, protocol=4)
    if sidecar is not None:
        _sidecar(pkl).write_text(json.dumps(sidecar))
    return pkl


def _check(pkl: Path, floor=FLOOR, attested: Optional[str] = None):
    raw = load_raw(pkl)
    return check_read_support(pkl, raw, carries_read_support(pkl, raw=raw),
                              floor_reasons=floor, attested=attested)


# --------------------------------------------------------------------------
# the check
# --------------------------------------------------------------------------
def test_a_fragment_counted_pickle_passes(tmp_path: Path) -> None:
    got = _check(_write(tmp_path / "a.pkl", REAL, {"read_support_unit": "fragment"}))
    assert (got.error, got.unit, got.source) == (None, "fragment", "recorded")


def test_an_older_pickle_stops_a_run_that_uses_read_support(tmp_path: Path) -> None:
    got = _check(_write(tmp_path / "a.pkl", REAL, OLD_SIDECAR))
    assert got.error and got.unit == "alignment"


def test_a_pickle_with_no_sidecar_stops_the_same_way(tmp_path: Path) -> None:
    """Deleting the sidecar must not be the easy way past the stop."""
    pkl = _write(tmp_path / "a.pkl", REAL, OLD_SIDECAR)
    assert _check(pkl).error
    _sidecar(pkl).unlink()
    got = _check(pkl)
    assert got.error and got.unit == "unknown"
    assert "no .reference.json sidecar" in got.error


def test_a_sidecar_naming_an_unknown_unit_stops(tmp_path: Path) -> None:
    got = _check(_write(tmp_path / "a.pkl", REAL, {"read_support_unit": "unknown"}))
    assert got.error and got.unit == "unknown"


@pytest.mark.parametrize("sidecar", [OLD_SIDECAR, None])
def test_a_pickle_with_no_molecules_never_stops(tmp_path: Path, sidecar) -> None:
    got = _check(_write(tmp_path / "a.pkl", EMPTY, sidecar))
    assert got.error is None and got.unit == "not_applicable"


def test_a_matrix_built_pickle_never_stops(tmp_path: Path) -> None:
    got = _check(_write(tmp_path / "a.pkl", MATRIX, OLD_SIDECAR), floor=())
    assert got.error is None and got.unit == "not_applicable"


@pytest.mark.parametrize("sidecar", [OLD_SIDECAR, None])
def test_a_floor_of_one_without_the_tier_is_unaffected(tmp_path: Path, sidecar) -> None:
    got = _check(_write(tmp_path / "a.pkl", REAL, sidecar), floor=())
    assert got.error is None
    assert got.unit in ("alignment", "unknown") and got.source != "attested"
    assert any("unaffected" in note for note in got.notes)


@pytest.mark.parametrize("sidecar", [OLD_SIDECAR, None,
                                     {"read_support_unit": "unknown"}])
def test_an_attestation_lifts_the_stop_and_is_recorded(tmp_path: Path, sidecar) -> None:
    got = _check(_write(tmp_path / "a.pkl", REAL, sidecar),
                 attested=ATTEST_SINGLE_RECORD)
    assert got.error is None
    assert (got.unit, got.source, got.attested) == (
        "fragment", "attested", ATTEST_SINGLE_RECORD)
    assert any("USER-ATTESTED, not measured" in note for note in got.notes)
    assert got.to_dict()["source"] == "attested"


def test_an_attestation_on_a_current_pickle_stays_recorded(tmp_path: Path) -> None:
    """Measured beats attested: the record must not say `attested`."""
    got = _check(_write(tmp_path / "a.pkl", REAL, {"read_support_unit": "fragment"}),
                 attested=ATTEST_SINGLE_RECORD)
    assert (got.source, got.attested) == ("recorded", None)
    assert any("not needed" in note for note in got.notes)


def test_only_the_named_attestation_is_accepted() -> None:
    assert validate_attestation(None) is None
    assert validate_attestation("") is None
    assert validate_attestation(False) is None
    assert validate_attestation(ATTEST_SINGLE_RECORD) == ATTEST_SINGLE_RECORD
    for bad in (True, "yes", "fragment", 1):
        with pytest.raises(ValueError, match="single_record_per_pair"):
            validate_attestation(bad)


@pytest.mark.parametrize("unit", ["alignment", None, "unknown"])
def test_the_message_says_what_changed_who_is_safe_and_what_to_do(unit) -> None:
    text = stale_read_support_message(Path("x.pkl"), unit, FLOOR)
    for needle in ("What changed", "counted alignments", "28 bp R1",
                   "without R1 cDNA recovery", "rebveal run",
                   "rebveal build-pickle",
                   "--read-support-attested single_record_per_pair",
                   "pipeline.read_support_attested: single_record_per_pair",
                   "attested by you and not measured",
                   "min_reads_per_umi: 1", "unaffected",
                   "min_reads_per_umi is 2"):
        assert needle in text, needle
    assert "\u2014" not in text


# --------------------------------------------------------------------------
# `rebveal call`
# --------------------------------------------------------------------------
def _call(cfg: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "call", "--config", str(cfg),
         "--threshold", str(acc.THRESHOLD), *extra],
        capture_output=True, text=True, check=False)


def _inputs(out_dir: Path, sidecar: Optional[Dict]) -> Path:
    """The acceptance fixture, with the sidecar this test wants."""
    cfg = acc._write_inputs(out_dir, acc.Scenario())
    side = _sidecar(out_dir / "rebveal_cell_genes.pkl")
    side.unlink()
    if sidecar is not None:
        side.write_text(json.dumps(sidecar))
    return cfg


def _header(out_dir: Path) -> List[str]:
    return [line for line in
            (out_dir / "ebv_positive_cells.csv").read_text().splitlines()
            if line.startswith("#")]


@pytest.mark.parametrize("sidecar", [OLD_SIDECAR, None])
def test_call_stops_with_or_without_a_sidecar(tmp_path: Path, sidecar) -> None:
    proc = _call(_inputs(tmp_path, sidecar))
    message = proc.stdout + proc.stderr
    assert proc.returncode != 0
    assert "Two ways forward" in message and "28 bp R1" in message
    assert "Traceback" not in message
    assert not (tmp_path / "ebv_positive_cells.csv").exists()


@pytest.fixture(scope="module")
def attested_runs(tmp_path_factory: pytest.TempPathFactory) -> Dict[str, Path]:
    """The same counts called 3 ways: current sidecar, flag, config key."""
    root = tmp_path_factory.mktemp("attested")
    runs: Dict[str, Path] = {}

    runs["measured"] = root / "measured"
    proc = _call(_inputs(runs["measured"], {"read_support_unit": "fragment"}))
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]

    runs["flag"] = root / "flag"
    proc = _call(_inputs(runs["flag"], OLD_SIDECAR),
                 "--read-support-attested", ATTEST_SINGLE_RECORD)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    assert "USER-ATTESTED, not measured" in proc.stdout

    runs["config"] = root / "config"
    cfg = _inputs(runs["config"], None)
    cfg.write_text(cfg.read_text().replace(
        "pipeline:\n",
        f"pipeline:\n  read_support_attested: {ATTEST_SINGLE_RECORD}\n"))
    proc = _call(cfg)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    assert "USER-ATTESTED, not measured" in proc.stdout
    assert "no effect" not in proc.stdout + proc.stderr   # the key is known
    return runs


@pytest.mark.parametrize("how", ["flag", "config"])
def test_an_attested_call_says_so_in_every_output(attested_runs, how: str) -> None:
    out = attested_runs[how]
    caveats = [line for line in _header(out) if line.startswith("# CAVEAT:")]
    assert any("USER-ATTESTED, not measured" in line
               and "read_support_attested: single_record_per_pair" in line
               for line in caveats)
    summary = json.loads((out / "summary.json").read_text())
    (record,) = summary["read_support_unit"]
    assert record["source"] == "attested"
    assert record["attested"] == ATTEST_SINGLE_RECORD
    assert record["unit"] == "fragment"
    assert ATTEST_SINGLE_RECORD in json.dumps(summary["provenance"])


def test_a_measured_call_carries_no_attestation(attested_runs) -> None:
    out = attested_runs["measured"]
    assert not any("ATTESTED" in line for line in _header(out))
    summary = json.loads((out / "summary.json").read_text())
    (record,) = summary["read_support_unit"]
    assert (record["source"], record["attested"]) == ("recorded", None)


@pytest.mark.parametrize("how", ["flag", "config"])
def test_an_attestation_changes_no_call(attested_runs, how: str) -> None:
    def rows(name: str) -> List[str]:
        text = (attested_runs[name] / "ebv_positive_cells.csv").read_text()
        return [line for line in text.splitlines() if not line.startswith("#")]

    assert rows(how) == rows("measured")
    assert ((attested_runs[how] / "positive_cells.csv").read_bytes()
            == (attested_runs["measured"] / "positive_cells.csv").read_bytes())


def test_call_refuses_an_attestation_it_does_not_know(tmp_path: Path) -> None:
    cfg = _inputs(tmp_path, OLD_SIDECAR)
    cfg.write_text(cfg.read_text().replace(
        "pipeline:\n", "pipeline:\n  read_support_attested: true\n"))
    proc = _call(cfg)
    message = proc.stdout + proc.stderr
    assert proc.returncode != 0
    assert "read_support_attested must be single_record_per_pair" in message
    assert "Traceback" not in message


def test_call_at_a_floor_of_one_without_the_tier_runs_on_an_older_pickle(
        tmp_path: Path) -> None:
    cfg = _inputs(tmp_path, OLD_SIDECAR)
    cfg.write_text(re.sub(r"min_reads_per_umi: \d+", "min_reads_per_umi: 1",
                          cfg.read_text()))
    proc = _call(cfg, "--no-eber-candidates")
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    summary = json.loads((tmp_path / "summary.json").read_text())
    (record,) = summary["read_support_unit"]
    assert (record["unit"], record["source"]) == ("alignment", "recorded")
    assert not any("ATTESTED" in line for line in _header(tmp_path))


def test_call_does_not_stop_on_a_pickle_with_no_molecules(tmp_path: Path) -> None:
    """Nothing in an empty pickle can be double-counted."""
    cfg = _inputs(tmp_path, OLD_SIDECAR)
    with open(tmp_path / "rebveal_cell_genes.pkl", "wb") as fh:
        pickle.dump({acc.SAMPLE: {acc.THRESHOLD: {}}}, fh, protocol=4)
    proc = _call(cfg)
    message = proc.stdout + proc.stderr
    assert "before 1.18.0" not in message
    assert "Two ways forward" not in message


def test_the_flag_is_in_the_help() -> None:
    proc = subprocess.run([sys.executable, "-m", "rebveal.cli", "call", "--help"],
                          capture_output=True, text=True, check=False)
    assert "--read-support-attested" in proc.stdout
    assert "single_record_per_pair" in proc.stdout


# --------------------------------------------------------------------------
# `rebveal merge`
# --------------------------------------------------------------------------
GEX = {"S": {0.1: {"bc1": {"BART": {"AAAC": 3}}}}}
EBER = {"S": {0.1: {"bc1": {"EBER1": {"CCCA": 2}}}}}
EBER_MATRIX = {"S": {0.1: {"bc1": {"EBER1": {"u0": 1}}}}}
FRAGMENT = {"read_support_unit": "fragment"}


def _merge(tmp_path: Path, gex_sidecar, eber_sidecar, eber=EBER) -> Dict:
    _write(tmp_path / "gex" / "S" / PICKLE_NAME, GEX, gex_sidecar)
    _write(tmp_path / "eber" / "S" / PICKLE_NAME, eber, eber_sidecar)
    return merge_sample({"gex": tmp_path / "gex", "eber": tmp_path / "eber"},
                        "S", tmp_path / "out")


@pytest.mark.parametrize("gex_sidecar, eber_sidecar, expected", [
    (FRAGMENT, FRAGMENT, "fragment"),
    (OLD_SIDECAR, OLD_SIDECAR, "alignment"),
    (FRAGMENT, OLD_SIDECAR, "unknown"),
    (FRAGMENT, None, "unknown"),
    (None, None, "unknown"),
])
def test_merge_carries_the_unit_when_the_arms_agree(
        tmp_path: Path, gex_sidecar, eber_sidecar, expected: str) -> None:
    stats = _merge(tmp_path, gex_sidecar, eber_sidecar)
    merged = tmp_path / "out" / "S" / PICKLE_NAME
    assert stats["read_support_unit"] == expected
    assert read_support_unit(merged) == expected
    record = json.loads(_sidecar(merged).read_text())
    assert set(record["read_support_unit_by_arm"]) == {"gex", "eber"}
    assert record["source"] == "rebveal merge"
    assert bool(_check(merged).error) == (expected != "fragment")


def test_merged_older_arms_can_still_be_attested(tmp_path: Path) -> None:
    _merge(tmp_path, OLD_SIDECAR, OLD_SIDECAR)
    got = _check(tmp_path / "out" / "S" / PICKLE_NAME,
                 attested=ATTEST_SINGLE_RECORD)
    assert got.error is None and got.source == "attested"


def test_a_matrix_built_arm_does_not_vote(tmp_path: Path) -> None:
    """It holds no read support, so it can't make the merge unknown."""
    stats = _merge(tmp_path, FRAGMENT, None, eber=EBER_MATRIX)
    assert stats["read_support_unit"] == "fragment"
    assert stats["read_support_unit_by_arm"]["eber"] == "not_applicable"


def test_merge_warns_when_the_unit_is_not_fragment(
        tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.WARNING, logger="rebveal._merge_arms"):
        _merge(tmp_path, FRAGMENT, OLD_SIDECAR)
    assert "read-support unit is unknown" in caplog.text


def test_merged_unit_rules() -> None:
    assert merged_read_support_unit({}) == "not_applicable"
    assert merged_read_support_unit({"a": "not_applicable"}) == "not_applicable"
    assert merged_read_support_unit({"a": "fragment", "b": "fragment"}) == "fragment"
    assert merged_read_support_unit({"a": "fragment", "b": "alignment"}) == "unknown"
    assert merged_read_support_unit({"a": "unknown"}) == "unknown"


# --------------------------------------------------------------------------
# `rebveal run`
# --------------------------------------------------------------------------
def test_run_reuses_a_pickle_with_no_molecules(tmp_path: Path) -> None:
    from rebveal._run import _pkl_reusable

    for sidecar in (OLD_SIDECAR, None):
        pkl = _write(tmp_path / str(bool(sidecar)) / PICKLE_NAME, EMPTY, sidecar)
        assert _pkl_reusable(str(pkl), ["S1"])


@pytest.fixture()
def stale_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Dict:
    """A finished pre-1.18.0 run directory with stubbed stages, BAM removed."""
    import rebveal._run as R
    from tests.test_run import _write_empty_ebv_bam

    calls: List[str] = []
    for stage in ("_extract", "_align", "_build", "_annotate", "_call",
                  "_splice_scan"):
        monkeypatch.setattr(
            R, stage, lambda *a, _s=stage, **k: calls.append(_s.strip("_")))
    out = tmp_path / "out"
    raw = out / "S1" / "star" / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
    raw.mkdir(parents=True)
    (raw / "barcodes.tsv").write_text("AAAA-1\n")
    (raw / "features.tsv").write_text("E_G1\tG1\tGene Expression\n")
    (raw / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 1\n")
    _write(out / PICKLE_NAME, REAL, OLD_SIDECAR)
    (out / "rebveal_ncount.csv").write_text("sample,barcode,nCount_RNA\nS1,AAAA,100\n")
    (out / "rebveal_metadata.csv").write_text("cell,is_b_cell\nS1_AAAA,TRUE\n")
    (out / "splice").mkdir()
    (out / "splice" / "splice_scanner.csv").write_text("sample,barcode\nS1,AAAA\n")
    cfg = {"output_dir": str(out), "enriched": False, "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}}
    return {"R": R, "cfg": cfg, "out": out, "calls": calls,
            "write_bam": lambda: _write_empty_ebv_bam(
                out / "S1" / "star" / "ebv_only.bam")}


def _write_extracted_fastqs(out: Path) -> None:
    for name in ("S1_R1.fq.gz", "S1_cdna.fq.gz"):
        with gzip.open(out / "S1" / name, "wt") as fh:
            fh.write("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")


def test_run_with_a_stale_pickle_and_nothing_to_recount_from_stops_clearly(
        stale_run: Dict) -> None:
    with pytest.raises(click.ClickException) as err:
        stale_run["R"].run_pipeline(stale_run["cfg"], force=False)
    text = err.value.message
    for needle in ("before 1.18.0", "nothing to recount from for: S1",
                   "ebv_only.bam is gone", "28 bp R1",
                   "--read-support-attested single_record_per_pair",
                   "call_config.yaml", "attested, not measured",
                   "min_reads_per_umi: 1"):
        assert needle in text, needle
    assert stale_run["calls"] == []          # stopped before extract


def test_run_with_a_stale_pickle_and_fastqs_says_it_will_realign(
        stale_run: Dict, caplog: pytest.LogCaptureFixture) -> None:
    _write_extracted_fastqs(stale_run["out"])
    with caplog.at_level(logging.WARNING, logger="rebveal._run"):
        stale_run["R"].run_pipeline(stale_run["cfg"], force=False)
    assert "ebv_only.bam is missing for S1" in caplog.text
    assert "aligned again" in caplog.text
    assert stale_run["calls"][:1] == ["align"]


def test_run_with_a_stale_pickle_and_its_bam_recounts(stale_run: Dict) -> None:
    _write_extracted_fastqs(stale_run["out"])
    stale_run["write_bam"]()
    stale_run["R"].run_pipeline(stale_run["cfg"], force=False)
    assert "build" in stale_run["calls"]
    assert "align" not in stale_run["calls"]


def test_run_config_refuses_an_unknown_attestation(tmp_path: Path) -> None:
    from rebveal._run import _check_read_support_attested

    _check_read_support_attested({"pipeline": {}})
    _check_read_support_attested(
        {"pipeline": {"read_support_attested": ATTEST_SINGLE_RECORD}})
    with pytest.raises(ValueError, match="pipeline.read_support_attested"):
        _check_read_support_attested({"pipeline": {"read_support_attested": "yes"}})
