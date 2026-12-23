"""Tests for rebveal._pickle_compat -- v2-only loader.

v1 legacy format was dropped in rebveal v1.0. Any pickle in the wild must be
rebuilt with ``python -m rebveal._build_pickle`` to be loadable by the caller.
"""
from __future__ import annotations

import pickle
from pathlib import Path

import pytest

from rebveal._pickle_compat import detect_format_version, load_pickle


def _v2_pickle() -> dict:
    """v2 shape: innermost value is a {umi: read_count} dict."""
    return {
        "sample_A": {
            0.1: {
                "BC1": {
                    "EBNA1": {"UMI_1": 5, "UMI_2": 1, "UMI_3": 3},
                    "LMP1": {"UMI_4": 4},
                },
                "BC2": {
                    "EBER1": {"UMI_5": 1, "UMI_6": 1},
                },
            },
            0.5: {
                "BC1": {"EBNA1": {"UMI_1": 5}},
            },
        }
    }


def _v1_pickle() -> dict:
    return {"sample_A": {0.1: {"BC1": {"EBNA1": 3}}}}


def test_load_v2_collapses_to_umi_counts(tmp_path: Path):
    p = tmp_path / "v2.pkl"
    with p.open("wb") as f:
        pickle.dump(_v2_pickle(), f)

    loaded = load_pickle(p)
    assert loaded["sample_A"][0.1]["BC1"] == {"EBNA1": 3, "LMP1": 1}
    assert loaded["sample_A"][0.1]["BC2"] == {"EBER1": 2}
    assert loaded["sample_A"][0.5]["BC1"] == {"EBNA1": 1}


def test_detect_v2(tmp_path: Path):
    p = tmp_path / "v2.pkl"
    with p.open("wb") as f:
        pickle.dump(_v2_pickle(), f)
    assert detect_format_version(p) == 2


def test_detect_v1_raises(tmp_path: Path):
    p = tmp_path / "v1.pkl"
    with p.open("wb") as f:
        pickle.dump(_v1_pickle(), f)
    with pytest.raises(ValueError, match="legacy v1 format"):
        detect_format_version(p)


def test_detect_raises_on_empty_pickle(tmp_path: Path):
    p = tmp_path / "empty.pkl"
    with p.open("wb") as f:
        pickle.dump({}, f)
    with pytest.raises(ValueError):
        detect_format_version(p)
