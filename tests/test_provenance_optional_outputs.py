"""A file the pipeline never writes must not be reported as unreadable.

`_call_internal` declares `splice_pergene_csv` and `splice_junction_csv` in CFG
unconditionally, but on the STANDARD path only `splice_scanner.csv` is ever
written -- `run_splice_scan` produces that one file. The other two come from
`_splice_scan.main()`, the standalone cohort script, under different names
(`{cohort}_junction_freq.csv`).

So every standard run's provenance manifest carried:

    "splice_junction_csv": {"status": "unreadable: FileNotFoundError"}

which reads as a failed read of a file that was expected. It was never
expected. A provenance record that cries wolf on two entries trains the reader
to skim the rest of it, and the rest of it is the part that matters.
"""

from __future__ import annotations

from rebveal._call_internal import file_fingerprint


class TestOptionalOutputs:
    def test_absent_optional_file_is_not_reported_as_unreadable(self, tmp_path):
        rec = file_fingerprint(str(tmp_path / "never_written.csv"), optional=True)
        assert "unreadable" not in rec["status"], (
            f"status {rec['status']!r} implies a failed read of a file this "
            "pipeline does not produce")
        assert rec["status"] == "not_produced"

    def test_absent_required_file_is_still_reported_as_unreadable(self, tmp_path):
        """The warning must survive where it is real."""
        rec = file_fingerprint(str(tmp_path / "should_exist.csv"))
        assert rec["status"] == "unreadable: FileNotFoundError"

    def test_present_optional_file_is_hashed_normally(self, tmp_path):
        p = tmp_path / "written.csv"
        p.write_text("a,b\n1,2\n")
        rec = file_fingerprint(str(p), optional=True)
        assert rec["status"] == "ok"
        assert rec["sha256"]

    def test_unconfigured_still_reports_not_configured(self):
        assert file_fingerprint(None, optional=True)["status"] == "not_configured"
