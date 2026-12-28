"""The read floor and the ambient null are stated in the result itself.

Two runs that differ only in `min_reads_per_umi` used to write the same
`summary.json` and the same answer-file header. And `threshold_calibrated:
true` was read as "the null was measured" on libraries where no known
negative was ever tested. These tests pin the records and the header lines.
"""
from __future__ import annotations

import inspect
import json
from pathlib import Path
from typing import Any, Dict

import rebveal._call_internal as ci
from rebveal import _run_provenance as rp
from rebveal._primary_output import write_primary_output

BAM_RAW: Dict[str, Any] = {"s1": {0.1: {"AAAC": {"EBNA1": {"ACGTACGTAC": 3}}}}}
MATRIX_RAW: Dict[str, Any] = {"s1": {0.1: {"AAAC": {"EBNA1": {"u0": 1, "u1": 1}}}}}
EMPTY_RAW: Dict[str, Any] = {"s1": {0.1: {}}}


def _sidecar(tmp_path: Path, body: Dict[str, Any]) -> Path:
    pkl = tmp_path / "counts.pkl"
    pkl.write_bytes(b"")
    Path(str(pkl) + ".reference.json").write_text(json.dumps(body))
    return pkl


def _report(tested: Any, how: str = "calibrated") -> Dict[Any, Any]:
    status = "calibrated" if tested is not None else "too_few_nonb"
    chosen: Dict[str, Any] = {"status": status}
    if tested is not None:
        chosen.update(n_nonb=200, n_nonb_tested=tested, n_fp=0)
    return {0.1: chosen, "_selection": {"selected": 0.1, "how": how,
                                        "calibrated": how == "calibrated"}}


def _null(tested: Any, source: str, how: str = "calibrated",
          mean: str = "non_b_cells") -> Dict[str, Dict[str, Any]]:
    return rp.ambient_null_record(
        ["s1"], {"s1": _report(tested, how)},
        {"s1": {"source": source, "phi": 1.0}}, {"s1": mean},
        {"s1": 200}, {"s1": 0})


def test_substrate_is_read_off_the_molecules() -> None:
    assert rp.count_substrate(BAM_RAW) == "bam"
    assert rp.count_substrate(MATRIX_RAW) == "matrix"
    assert rp.count_substrate(EMPTY_RAW) == "unknown"
    assert rp.count_substrate(None) == "unknown"


def test_unit_comes_from_the_sidecar(tmp_path: Path) -> None:
    new = _sidecar(tmp_path, {"read_support_unit": "fragment"})
    assert rp.pickle_read_support(new, BAM_RAW) == {
        "read_support_unit": "fragment", "count_substrate": "bam"}
    old = _sidecar(tmp_path, {"build": "rescue"})
    assert rp.pickle_read_support(old, BAM_RAW)["read_support_unit"] == "alignment"
    bare = tmp_path / "no_sidecar.pkl"
    assert rp.pickle_read_support(bare, BAM_RAW)["read_support_unit"] == "unknown"
    assert rp.pickle_read_support(new, MATRIX_RAW)["read_support_unit"] == "not_applicable"


def test_two_floors_give_two_different_records_and_lines() -> None:
    one = rp.read_floor_record(1, 2, [{"read_support_unit": "fragment",
                                       "count_substrate": "bam"}])
    two = rp.read_floor_record(2, 2, [{"read_support_unit": "fragment",
                                       "count_substrate": "bam"}])
    assert one != two
    assert one == {"min_reads_per_umi": 1, "min_latency_umi": 2,
                   "read_support_unit": "fragment", "count_substrate": "bam"}
    assert "at least 1 read pair (" in rp.read_floor_lines(one)[0]
    assert "at least 2 read pairs (" in rp.read_floor_lines(two)[0]
    assert "min_latency_umi: 2" in rp.read_floor_lines(two)[1]


def test_floor_line_names_a_unit_it_cannot_vouch_for() -> None:
    def line(unit: str, substrate: str = "bam") -> str:
        return rp.read_floor_lines(rp.read_floor_record(
            2, 2, [{"read_support_unit": unit, "count_substrate": substrate}]))[0]
    assert "alignments" in line("alignment") and "twice" in line("alignment")
    assert "UNIT UNKNOWN" in line("unknown")
    assert "none applied" in line("not_applicable", "matrix")
    mixed = rp.read_floor_record(1, 2, [
        {"read_support_unit": "fragment", "count_substrate": "bam"},
        {"read_support_unit": "alignment", "count_substrate": "bam"}])
    assert mixed["read_support_unit"] == "mixed"
    assert "UNIT UNKNOWN" in rp.read_floor_lines(mixed)[0]
    assert rp.read_floor_lines(None) == []


def test_calibrated_with_no_negative_tested_is_not_measured() -> None:
    rec = _null(0, "insufficient_data")["s1"]
    assert rec["measured"] is False
    assert rec["reasons"] == [rp.REASON_NONE_TESTED, rp.REASON_POISSON]
    assert rec["threshold_selection"] == "calibrated"
    assert (rec["n_nonb_cells"], rec["n_nonb_tested"]) == (200, 0)


def test_measured_needs_tested_negatives_and_estimated_dispersion() -> None:
    assert _null(12, "non_b_cells")["s1"]["measured"] is True
    assert _null(12, "pooled")["s1"]["measured"] is True
    assert _null(12, "insufficient_data")["s1"]["reasons"] == [rp.REASON_POISSON]
    assert _null(0, "non_b_cells")["s1"]["reasons"] == [rp.REASON_NONE_TESTED]


def test_uncalibrated_and_b_cell_only_runs_are_not_measured() -> None:
    rec = _null(None, "b_cells_trimmed",
                how="fallback_uncalibrated_no_nonb_signal",
                mean="b_cells_trimmed")["s1"]
    assert rec["measured"] is False
    assert rec["n_nonb_tested"] is None
    assert rp.REASON_NOT_CALIBRATED in rec["reasons"]
    assert rp.REASON_MEAN_FROM_B in rec["reasons"]


def test_warning_only_when_a_null_was_assumed() -> None:
    assert rp.ambient_null_warning(_null(12, "non_b_cells")) == []
    assert rp.ambient_null_warning(None) == []
    (line,) = rp.ambient_null_warning(_null(0, "insufficient_data"))
    assert line.startswith("# WARNING: AMBIENT NULL ASSUMED, NOT MEASURED (s1)")
    assert "0 of 200 non-B cells" in line
    assert "ASSUMED Poisson" in line


def test_answer_file_warns_under_the_count_and_states_the_floor(tmp_path: Path) -> None:
    out = tmp_path / "ebv_positive_cells.csv"
    floor = rp.read_floor_record(2, 2, [{"read_support_unit": "fragment",
                                         "count_substrate": "bam"}])
    write_primary_output(out, [], n_bcells=100, read_floor=floor,
                         ambient_null=_null(0, "insufficient_data"))
    head = out.read_text().splitlines()
    assert head[1].startswith("# EBV+ CELLS")
    assert head[2].startswith("#   rate:")
    assert head[3].startswith("# WARNING: AMBIENT NULL ASSUMED")
    assert head[4].startswith("# read floor: every molecule seen in at least 2 read pairs")
    plain = tmp_path / "plain.csv"
    write_primary_output(plain, [], n_bcells=100)
    assert "read floor" not in plain.read_text()
    assert "AMBIENT NULL" not in plain.read_text()


def test_caller_writes_the_records_into_summary_json() -> None:
    src = inspect.getsource(ci.main)
    for key in ("'read_floor': _read_floor", "'ambient_null_measured':",
                "'ambient_null': _ambient_null",
                "'min_reads_per_umi': _read_floor['min_reads_per_umi']",
                "'read_support_unit': sd.get('read_support_unit')",
                "read_floor=read_floor, ambient_null=ambient_null"):
        assert key in src, key
    # The old key stays, with its old meaning, for existing readers.
    assert "'threshold_calibrated':" in src


def test_verify_prints_the_read_floor(tmp_path: Path) -> None:
    from click.testing import CliRunner

    from rebveal import __version__
    from rebveal.cli import verify

    floor = {"min_reads_per_umi": 2, "min_latency_umi": 2,
             "read_support_unit": "fragment", "count_substrate": "bam"}
    prov = {"rebveal_version": __version__, "read_floor": floor}
    (tmp_path / "summary.json").write_text(json.dumps({"provenance": prov}))
    shown = CliRunner().invoke(verify, [str(tmp_path)])
    assert shown.exit_code == 0, shown.output
    assert ("read floor: min_reads_per_umi 2, unit fragment, counted from bam"
            in shown.output)
    del prov["read_floor"]
    (tmp_path / "summary.json").write_text(json.dumps({"provenance": prov}))
    assert "read floor: NOT RECORDED" in CliRunner().invoke(
        verify, [str(tmp_path)]).output
