"""The read-support gate on the splice-certain tier.

The measurement these tests encode: across two cohorts every doubtful
splice-certain call rested on a SINGLE canonical read, while the well-supported
ones carried 4 to 198. See rebveal._splice_certain and
docs/validation_results.md.
"""

import pytest

from rebveal._splice_certain import (
    DEFAULT_MIN_LATENCY_JUNCTION_READS,
    max_latency_junction_reads,
    parse_junction_read_counts,
    passes_read_gate,
)


class FakeClassifier:
    """Calls a fixed set of junctions latency-diagnostic, nothing else."""

    def __init__(self, latency=(), explode=False):
        self.latency = set(latency)
        self.explode = explode
        self.seen = []

    def classify_cell(self, junction_coords_str):
        if self.explode:
            raise RuntimeError("classifier blew up")
        self.seen.append(junction_coords_str)

        class R:
            pass

        r = R()
        r.counters = {
            "n_latency_junctions": 1 if junction_coords_str in self.latency else 0
        }
        return r


class TestParseJunctionReadCounts:
    def test_empty_inputs_give_nothing(self):
        for raw in (None, "", "   "):
            assert parse_junction_read_counts(raw) == {}

    def test_one_junction(self):
        assert parse_junction_read_counts("516-5938:1") == {(516, 5938): 1}

    def test_several_junctions(self):
        got = parse_junction_read_counts("516-5938:1|6611-9857:4")
        assert got == {(516, 5938): 1, (6611, 9857): 4}

    def test_malformed_entries_are_skipped_not_raised(self):
        got = parse_junction_read_counts("516-5938:1|rubbish|7-8:x|9-10:3")
        assert got == {(516, 5938): 1, (9, 10): 3}

    def test_whitespace_tolerated(self):
        assert parse_junction_read_counts(" 516-5938:2 | 1-2:3 ") == {
            (516, 5938): 2, (1, 2): 3}

    def test_an_entry_without_a_count_is_skipped(self):
        # junction_coords, passed here by mistake, must not read as a count.
        assert parse_junction_read_counts("516-5938|6611-9857") == {}


class TestMaxLatencyJunctionReads:
    def test_reads_on_the_latency_junction_not_the_other_one(self):
        """A cell can carry a well-covered junction that is NOT latency."""
        entry = {"junction_read_counts": "516-5938:1|6611-9857:40"}
        clf = FakeClassifier(latency={"516-5938"})
        assert max_latency_junction_reads(entry, clf) == 1

    def test_zero_when_no_junction_is_latency(self):
        entry = {"junction_read_counts": "6611-9857:40"}
        assert max_latency_junction_reads(entry, FakeClassifier()) == 0

    def test_takes_the_best_supported_latency_junction(self):
        entry = {"junction_read_counts": "1-2:3|3-4:9|5-6:7"}
        clf = FakeClassifier(latency={"3-4", "5-6"})
        assert max_latency_junction_reads(entry, clf) == 9

    def test_junctions_are_classified_one_at_a_time(self):
        """Never a sum over junctions that only together look like latency."""
        entry = {"junction_read_counts": "1-2:3|3-4:9"}
        clf = FakeClassifier(latency={"3-4"})
        max_latency_junction_reads(entry, clf)
        assert all("|" not in seen for seen in clf.seen)

    def test_a_classifier_failure_is_not_a_call(self):
        entry = {"junction_read_counts": "1-2:3"}
        assert max_latency_junction_reads(entry, FakeClassifier(explode=True)) == 0


class TestOldScannerCsvFallback:
    """A CSV from before 1.18.0 has no per-junction column."""

    def test_a_lone_latency_junction_with_one_read_is_known_to_be_one(self):
        entry = {"canonical_spliced": 1, "junction_coords": "516-5938"}
        clf = FakeClassifier(latency={"516-5938"})
        assert max_latency_junction_reads(entry, clf) == 1

    def test_a_lone_non_latency_junction_is_zero(self):
        entry = {"canonical_spliced": 1, "junction_coords": "6611-9857"}
        assert max_latency_junction_reads(entry, FakeClassifier()) == 0

    def test_no_canonical_reads_is_zero(self):
        entry = {"canonical_spliced": 0, "junction_coords": ""}
        assert max_latency_junction_reads(entry, FakeClassifier()) == 0

    def test_several_reads_with_an_unknown_split_is_none_not_a_guess(self):
        entry = {"canonical_spliced": 5, "junction_coords": "1-2|3-4"}
        clf = FakeClassifier(latency={"1-2"})
        assert max_latency_junction_reads(entry, clf) is None

    def test_one_read_but_several_junctions_is_none(self):
        """Inconsistent row: do not invent which junction holds the read."""
        entry = {"canonical_spliced": 1, "junction_coords": "1-2|3-4"}
        clf = FakeClassifier(latency={"1-2"})
        assert max_latency_junction_reads(entry, clf) is None

    def test_an_unparsable_total_is_none(self):
        entry = {"canonical_spliced": "lots", "junction_coords": "1-2"}
        assert max_latency_junction_reads(entry, FakeClassifier()) is None


class TestPassesReadGate:
    def test_the_measured_anca_cell_is_held_back(self):
        """1 read on LMP2_TRfusion, the one cell the tier added in 62 libraries."""
        entry = {"junction_read_counts": "516-5938:1"}
        clf = FakeClassifier(latency={"516-5938"})
        ok, why = passes_read_gate(entry, clf, 2)
        assert ok is False
        assert "1 read" in why
        assert "min_latency_junction_reads: 2" in why

    @pytest.mark.parametrize("n_reads", [2, 4, 5, 6, 31, 86, 132, 198])
    def test_the_well_supported_cells_all_pass(self, n_reads):
        """Every junction read count measured on a defensible call."""
        entry = {"junction_read_counts": f"516-5938:{n_reads}"}
        clf = FakeClassifier(latency={"516-5938"})
        ok, why = passes_read_gate(entry, clf, 2)
        assert ok is True
        assert str(n_reads) in why

    def test_min_reads_of_one_restores_the_old_behaviour(self):
        entry = {"junction_read_counts": "516-5938:1"}
        clf = FakeClassifier(latency={"516-5938"})
        assert passes_read_gate(entry, clf, 1)[0] is True

    def test_min_reads_of_one_does_not_even_consult_the_classifier(self):
        clf = FakeClassifier()
        passes_read_gate({"junction_read_counts": "1-2:1"}, clf, 1)
        assert clf.seen == []

    def test_an_old_csv_above_the_floor_is_refused_with_advice(self):
        entry = {"canonical_spliced": 5, "junction_coords": "1-2|3-4"}
        clf = FakeClassifier(latency={"1-2"})
        ok, why = passes_read_gate(entry, clf, 2)
        assert ok is False
        assert "junction_read_counts" in why
        assert "min_latency_junction_reads: 1" in why

    def test_the_default_is_two(self):
        assert DEFAULT_MIN_LATENCY_JUNCTION_READS == 2
