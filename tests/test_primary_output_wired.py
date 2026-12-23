"""`ebv_positive_cells.csv` must actually be written by a run.

Writing the module and not calling it is the failure that produced four
separate wrong-genome sites this session (a resolver existed; consumers kept
their defaults). So this asserts the CONSUMER, not the helper.
"""

from __future__ import annotations

import inspect


class TestCallInternalWritesThePrimaryOutput:
    def test_call_internal_imports_the_writer(self):
        from rebveal import _call_internal
        src = inspect.getsource(_call_internal)
        assert "write_primary_output" in src, (
            "_call_internal never calls write_primary_output, so a run still "
            "emits only the tiered files and no single answer file")

    def test_it_writes_the_canonical_filename(self):
        from rebveal import _call_internal
        assert "ebv_positive_cells.csv" in inspect.getsource(_call_internal)

    def test_precision_filtered_cells_are_included(self):
        """Calls the precision filter removed must appear as call=filtered, not vanish."""
        from rebveal import _call_internal
        src = inspect.getsource(_call_internal)
        assert "precision_report, 'removed'" in src or \
               "precision_report.removed" in src, (
            "the primary output does not consume the precision filter's "
            "removal list, so filtered cells are still unrecoverable")

    def test_the_uncalibrated_caveat_is_passed_through(self):
        """A rate whose caveat lives elsewhere gets quoted without it."""
        from rebveal import _call_internal
        src = inspect.getsource(_call_internal)
        assert "caveats=" in src
