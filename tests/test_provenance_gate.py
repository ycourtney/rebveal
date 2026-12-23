"""The consumer-side provenance gate.

A rebveal result set that cannot say which version produced it must not be
readable by accident. Four different EBV call sets for the same cohort once
coexisted on disk (861 / 139 / 59 / 8 cells) because nothing downstream ever
asked a result file what made it.
"""
import json
import os

import pytest

from rebveal.provenance import (
    ProvenanceError,
    load_summary,
    parse_version,
    require_provenance,
)


def _write(tmp_path, payload, name="summary.json"):
    """Write a summary.json into a results dir and return that dir."""
    out = tmp_path / "results"
    out.mkdir(exist_ok=True)
    p = out / name
    p.write_text(json.dumps(payload) if not isinstance(payload, str) else payload)
    return out


STAMPED = {
    "provenance": {
        "rebveal_version": "1.14.0",
        "caller_algorithm": "v10",
        "git": {"sha": "5726219", "dirty": False},
    },
    "n_calls": 12,
}

UNSTAMPED = {"version": "v10", "n_calls": 861}


class TestVersionParsing:
    def test_numeric_not_lexical(self):
        """1.9.0 must sort BELOW 1.14.0. String comparison gets this backwards."""
        assert parse_version("1.9.0") < parse_version("1.14.0")
        assert "1.9.0" > "1.14.0"  # the trap this exists to avoid

    def test_orders_the_real_release_ladder(self):
        ladder = ["1.6.0", "1.7.0", "1.9.0", "1.10.2", "1.13.0", "1.13.2", "1.14.0"]
        parsed = [parse_version(v) for v in ladder]
        assert parsed == sorted(parsed)

    def test_tolerates_dev_and_local_suffixes(self):
        assert parse_version("1.14.0.dev9+g5726219") >= parse_version("1.13.2")

    def test_rejects_unparseable(self):
        with pytest.raises(ProvenanceError):
            parse_version("not-a-version")


class TestRequireProvenance:
    def test_missing_summary_raises(self, tmp_path):
        with pytest.raises(ProvenanceError, match="no summary.json"):
            require_provenance(tmp_path / "nope")

    def test_malformed_json_raises(self, tmp_path):
        out = _write(tmp_path, "{not json")
        with pytest.raises(ProvenanceError, match="not valid JSON"):
            require_provenance(out)

    def test_unstamped_raises_by_default(self, tmp_path):
        out = _write(tmp_path, UNSTAMPED)
        with pytest.raises(ProvenanceError, match="no provenance block"):
            require_provenance(out)

    def test_unstamped_passes_with_explicit_override(self, tmp_path):
        out = _write(tmp_path, UNSTAMPED)
        prov = require_provenance(out, allow_unstamped=True)
        assert prov["rebveal_version"] is None

    def test_unstamped_passes_with_env_override(self, tmp_path, monkeypatch):
        out = _write(tmp_path, UNSTAMPED)
        monkeypatch.setenv("REBVEAL_ALLOW_UNSTAMPED", "1")
        prov = require_provenance(out)
        assert prov["rebveal_version"] is None

    def test_env_override_ignores_falsy_values(self, tmp_path, monkeypatch):
        out = _write(tmp_path, UNSTAMPED)
        monkeypatch.setenv("REBVEAL_ALLOW_UNSTAMPED", "0")
        with pytest.raises(ProvenanceError):
            require_provenance(out)

    def test_stamped_returns_the_block(self, tmp_path):
        out = _write(tmp_path, STAMPED)
        prov = require_provenance(out)
        assert prov["rebveal_version"] == "1.14.0"
        assert prov["git"]["sha"] == "5726219"

    def test_version_below_floor_raises(self, tmp_path):
        out = _write(tmp_path, STAMPED)
        with pytest.raises(ProvenanceError, match="older than the required"):
            require_provenance(out, min_version="1.15.0")

    def test_version_at_floor_passes(self, tmp_path):
        out = _write(tmp_path, STAMPED)
        assert require_provenance(out, min_version="1.14.0")

    def test_floor_uses_numeric_ordering(self, tmp_path):
        """A 1.9.0 result must fail a 1.14.0 floor, which lexical compare would pass."""
        payload = json.loads(json.dumps(STAMPED))
        payload["provenance"]["rebveal_version"] = "1.9.0"
        out = _write(tmp_path, payload)
        with pytest.raises(ProvenanceError, match="older than the required"):
            require_provenance(out, min_version="1.14.0")

    def test_override_does_not_bypass_the_version_floor(self, tmp_path):
        """allow_unstamped forgives a MISSING block, never a too-old one."""
        payload = json.loads(json.dumps(STAMPED))
        payload["provenance"]["rebveal_version"] = "1.9.0"
        out = _write(tmp_path, payload)
        with pytest.raises(ProvenanceError, match="older than the required"):
            require_provenance(out, min_version="1.14.0", allow_unstamped=True)

    def test_accepts_a_direct_path_to_summary_json(self, tmp_path):
        out = _write(tmp_path, STAMPED)
        assert require_provenance(out / "summary.json")["rebveal_version"] == "1.14.0"

    def test_error_names_the_path(self, tmp_path):
        out = _write(tmp_path, UNSTAMPED)
        with pytest.raises(ProvenanceError) as exc:
            require_provenance(out)
        assert "summary.json" in str(exc.value)


class TestLoadSummary:
    def test_returns_summary_and_gates_it(self, tmp_path):
        out = _write(tmp_path, STAMPED)
        summary = load_summary(out)
        assert summary["n_calls"] == 12

    def test_gate_applies(self, tmp_path):
        out = _write(tmp_path, UNSTAMPED)
        with pytest.raises(ProvenanceError):
            load_summary(out)
