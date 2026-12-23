"""`ebv_positive_cells.csv` is the file a stranger opens first."""

from __future__ import annotations

import csv

from rebveal._primary_output import write_primary_output


def _rows():
    return [
        {"cell_id": "s1_AAA", "sample": "s1", "barcode": "AAA", "call": "filtered",
         "why": "late-lytic dominant", "n_latency_umi": 1, "latency_program": "Lytic"},
        {"cell_id": "s1_BBB", "sample": "s1", "barcode": "BBB", "call": "high",
         "why": "2 latency loci", "n_latency_umi": 9, "latency_program": "Latency_III"},
        {"cell_id": "s1_CCC", "sample": "s1", "barcode": "CCC", "call": "high",
         "why": "splice-certain", "n_latency_umi": 22, "latency_program": "Latency_II"},
    ]


def _read(path):
    text = path.read_text()
    header = [l for l in text.splitlines() if l.startswith("#")]
    body = [l for l in text.splitlines() if not l.startswith("#")]
    return header, list(csv.DictReader(body))


class TestPrimaryOutput:
    def test_returns_and_reports_the_high_confidence_count(self, tmp_path):
        p = tmp_path / "ebv_positive_cells.csv"
        assert write_primary_output(p, _rows(), n_bcells=1000) == 2
        header, _ = _read(p)
        assert any("EBV+ CELLS (call == high): 2" in h for h in header)

    def test_filtered_cells_are_present_not_discarded(self, tmp_path):
        """The whole point: 37 significant cells must not vanish into a count."""
        p = tmp_path / "o.csv"
        write_primary_output(p, _rows())
        _, data = _read(p)
        assert {r["call"] for r in data} == {"high", "filtered"}
        assert len(data) == 3

    def test_high_confidence_rows_sort_first(self, tmp_path):
        p = tmp_path / "o.csv"
        write_primary_output(p, _rows())
        _, data = _read(p)
        assert [r["call"] for r in data][:2] == ["high", "high"]

    def test_rate_is_computed_only_with_a_denominator(self, tmp_path):
        p = tmp_path / "a.csv"
        write_primary_output(p, _rows(), n_bcells=10000)
        assert any("per 10,000" in h for h in _read(p)[0])

        q = tmp_path / "b.csv"
        write_primary_output(q, _rows())
        assert not any("per 10,000" in h for h in _read(q)[0]), (
            "a rate against an unknown denominator is worse than no rate")

    def test_caveats_travel_with_the_number(self, tmp_path):
        p = tmp_path / "o.csv"
        write_primary_output(p, _rows(), n_bcells=100,
                             caveats=["threshold uncalibrated (828 non-B)"])
        assert any("uncalibrated" in h for h in _read(p)[0])

    def test_zero_calls_still_writes_the_file(self, tmp_path):
        """An absent file reads as 'the tool did not run', which is not the
        same claim as 'no EBV+ cells were found'."""
        p = tmp_path / "o.csv"
        assert write_primary_output(p, [], n_bcells=5000) == 0
        assert p.exists()
        header, data = _read(p)
        assert data == []
        assert any("EBV+ CELLS (call == high): 0" in h for h in header)

    def test_header_explains_what_filtered_means(self, tmp_path):
        p = tmp_path / "o.csv"
        write_primary_output(p, _rows())
        blob = "\n".join(_read(p)[0]).lower()
        assert "not necessarily false" in blob

    def test_missing_columns_do_not_drop_the_row(self, tmp_path):
        p = tmp_path / "o.csv"
        write_primary_output(p, [{"cell_id": "x", "call": "high"}])
        _, data = _read(p)
        assert len(data) == 1 and data[0]["sample"] == ""


class TestCaveatsFromThresholdReports:
    """The bug this exists to prevent.

    `_call_internal` referenced `threshold_report` (SINGULAR) which does not
    exist -- the variable is `threshold_reports`. The NameError was swallowed by
    the try/except guarding the answer file, so a real 27-minute run completed
    "successfully" and simply never wrote ebv_positive_cells.csv.

    The wiring test that was supposed to catch this only grepped the source for
    "caveats=", which was present and wrong. Only executing the path finds it.
    """

    def test_uncalibrated_sample_produces_a_caveat(self):
        from rebveal._primary_output import caveats_from_threshold_reports
        reports = {"sampleC2_hyb": {
            "_selection": {"how": "fallback_uncalibrated_no_nonb_signal"}}}
        got = caveats_from_threshold_reports(reports)
        assert len(got) == 1
        assert "not quotable" in got[0]
        assert "sampleC2_hyb" in got[0]

    def test_calibrated_sample_produces_no_caveat(self):
        from rebveal._primary_output import caveats_from_threshold_reports
        assert caveats_from_threshold_reports(
            {"s1": {"_selection": {"how": "calibrated"}}}) == []

    def test_the_real_structure_is_selection_how_not_reason(self):
        """The first attempt looked for `reason` at the top level. The status
        lives at report['_selection']['how']; looking in the wrong place would
        silently produce no caveats on an uncalibrated run."""
        from rebveal._primary_output import caveats_from_threshold_reports
        assert caveats_from_threshold_reports(
            {"s1": {"reason": "fallback_uncalibrated_no_nonb_signal"}}) == []

    def test_missing_or_malformed_input_does_not_raise(self):
        from rebveal._primary_output import caveats_from_threshold_reports
        for bad in (None, {}, [], {"s1": None}, {"s1": {}}, "nonsense"):
            assert caveats_from_threshold_reports(bad) == []

    def test_multiple_uncalibrated_samples_are_all_named(self):
        from rebveal._primary_output import caveats_from_threshold_reports
        reports = {s: {"_selection": {"how": "fallback_uncalibrated_x"}}
                   for s in ("b", "a")}
        got = caveats_from_threshold_reports(reports)[0]
        assert "a, b" in got            # sorted, so the message is stable


class TestCallInternalUsesTheRealVariable:
    def test_the_undefined_singular_name_is_gone(self):
        """1.17.2 gave `caveats_from_threshold_reports` a second argument
        (`fdr_target`, so the clamp caveat can name the target it missed), and
        the call moved onto two lines. The old assertion was the substring
        `caveats_from_threshold_reports(threshold_reports)`, which pinned the
        call's FORMATTING rather than the property it exists to defend: that
        the PLURAL name is what gets passed, never the undefined singular.
        Parsing the call is strictly stronger than grepping for it, because a
        substring cannot tell a real call from a comment or a docstring.
        """
        import ast
        import inspect

        from rebveal import _call_internal

        src = inspect.getsource(_call_internal)
        assert "threshold_report if isinstance" not in src, (
            "_call_internal still references the undefined singular "
            "`threshold_report`")
        calls = [n for n in ast.walk(ast.parse(src))
                 if isinstance(n, ast.Call)
                 and getattr(n.func, "id", None)
                 == "caveats_from_threshold_reports"]
        assert len(calls) == 1, (
            f"expected exactly one call to the caveat helper, found "
            f"{len(calls)}")
        first = calls[0].args[0]
        assert isinstance(first, ast.Name) and first.id == "threshold_reports", (
            "_call_internal must pass the PLURAL `threshold_reports`; the "
            "singular is undefined and the try/except swallows the NameError, "
            "which is how the answer file once silently vanished")
