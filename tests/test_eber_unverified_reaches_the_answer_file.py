"""An EBER exclusion that was never checked must say so on the answer file.

`_assert_eber_policy_matches_data` RAISES when the per-library detector says
EBER is genuine and the policy excludes it. But that detector cannot run on
enriched / Solo.out builds -- they carry no per-UMI read support -- and there
the guard logs a warning and proceeds. A warning is invisible in a long run,
which is the argument the guard itself uses to justify raising elsewhere.

Measured cost of getting this wrong, on Younis 2025 realigned on correct
substrate: 23.19 -> 0.43 EBV+ B cells per 10K.
"""
import json
from pathlib import Path

import pytest

from rebveal._primary_output import eber_caveats, write_primary_output
from rebveal._run import _assert_eber_policy_matches_data


def _sidecar(tmp_path, verdict=None, judged=True):
    pkl = tmp_path / "rebveal_cell_genes.pkl"
    pkl.write_bytes(b"")
    facts = {"strand_purity": 0.99}
    if judged:
        facts["eber_policy_suggested"] = verdict
        facts["eber_verdict"] = "looks genuine" if verdict == "include" else "amplicon"
    (tmp_path / "rebveal_cell_genes.pkl.reference.json").write_text(
        json.dumps({"libraries": {"sampleG6": facts}}))
    return pkl


# --------------------------------------------------------------------------- #
# the guard now reports HOW it checked
# --------------------------------------------------------------------------- #

def test_include_policy_is_not_applicable(tmp_path):
    assert _assert_eber_policy_matches_data(
        _sidecar(tmp_path, "include"), "include", {}) == "not_applicable"


def test_ack_is_reported_as_acked(tmp_path):
    assert _assert_eber_policy_matches_data(
        _sidecar(tmp_path, "include"), "exclude",
        {"eber_policy_ack": True}) == "acked"


def test_a_real_check_is_reported_as_verified(tmp_path):
    assert _assert_eber_policy_matches_data(
        _sidecar(tmp_path, "exclude"), "exclude", {}) == "verified"


def test_unjudged_libraries_are_reported_as_unverifiable(tmp_path):
    """The enriched / Solo.out path: detector cannot run, so nothing is judged."""
    assert _assert_eber_policy_matches_data(
        _sidecar(tmp_path, judged=False), "exclude", {}) == "unverifiable"


def test_missing_sidecar_is_unverifiable_not_verified(tmp_path):
    pkl = tmp_path / "rebveal_cell_genes.pkl"
    pkl.write_bytes(b"")
    assert _assert_eber_policy_matches_data(pkl, "exclude", {}) == "unverifiable"


def test_it_still_raises_when_the_data_contradicts_the_policy(tmp_path):
    with pytest.raises(ValueError, match="GENUINE"):
        _assert_eber_policy_matches_data(
            _sidecar(tmp_path, "include"), "exclude", {})


# --------------------------------------------------------------------------- #
# and the status becomes a caveat
# --------------------------------------------------------------------------- #

def test_unverifiable_exclusion_produces_a_caveat():
    c = eber_caveats("exclude", "unverifiable")
    assert len(c) == 1
    assert "could NOT be checked" in c[0]
    assert "more than tenfold too low" in c[0]
    assert "eber_policy: include" in c[0]


def test_acked_exclusion_is_recorded_as_deliberate():
    c = eber_caveats("exclude", "acked")
    assert len(c) == 1 and "deliberately" in c[0]


@pytest.mark.parametrize("check", ["verified", "not_applicable", None])
def test_a_checked_or_irrelevant_policy_adds_no_noise(check):
    assert eber_caveats("exclude", check) == [] or check == "unverifiable"


def test_include_policy_never_caveats():
    for check in ("verified", "acked", "unverifiable", "not_applicable", None):
        assert eber_caveats("include", check) == []


def test_the_caveat_lands_on_the_answer_file(tmp_path):
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(p, [], n_bcells=20000,
                         caveats=eber_caveats("exclude", "unverifiable"))
    text = p.read_text()
    assert "# CAVEAT: eber_policy is 'exclude' but could NOT be checked" in text
