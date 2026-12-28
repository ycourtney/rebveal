"""EBER must not be default per-cell evidence.

In this dataset EBER reads are a BULK AMPLICON: they carry EBER1's own
sequence where the cell barcode belongs, so they were never single-cell
evidence at all. EBER (6,629-7,128) is also an ambient magnet -- the highest
per-cell coverage of any EBV locus in an ambient-dominated droplet run.

`_run.py`'s default latency panel used to include EBER1/EBER2, and
`_call_internal.py` weights them 10 (the highest of any gene) and will return
`Latency_I` on EBER-alone evidence.

CROSS-TEAM DEPENDENCY (deliberately not tested here): the weighting and the
`Latency_I`-on-EBER-alone cascade live in `_call_internal.py`, which this work
does not own. `eber_policy` is written into `call_config.yaml` so that logic
can honour it once wired up; until then the default panel is the only lever.
"""
from __future__ import annotations

import pytest
import yaml

import rebveal._run as R
from rebveal._run import (
    DEFAULT_EBER_POLICY,
    EBER_GENES,
    _DEF_LATENCY,
    _DEF_LATENCY_NO_EBER,
    load_run_config,
)


def _write_cfg(tmp_path, extra: str = "") -> str:
    cfg = tmp_path / "study.yaml"
    cfg.write_text(
        f'output_dir: "{tmp_path}/out"\n'
        f'star_index: "{tmp_path}/idx"\n'
        'library_prep: v1\n'
        # 1.17.1 made a GEX channel mandatory for an enrichment cohort
        # (`assert_gex_present`). These tests are about eber_policy, not about
        # cross-arm completeness, so they acknowledge the absence rather than
        # carry a second sample that the assertions would have to ignore.
        'gex_absent_ack: true\n'
        f'whitelist: "{tmp_path}/wl.txt"\n'
        "samples:\n"
        f'  - {{name: S1, cellranger_dir: "{tmp_path}/S1"}}\n'
        + extra
    )
    return str(cfg)


def test_default_policy_is_exclude():
    assert DEFAULT_EBER_POLICY == "exclude"
    assert set(EBER_GENES) == {"EBER1", "EBER2"}


def test_default_latency_panel_has_no_eber(tmp_path):
    cfg = load_run_config(_write_cfg(tmp_path))
    assert cfg["eber_policy"] == "exclude"
    assert not set(cfg["latency_genes"]) & set(EBER_GENES)
    # Everything else survives -- this removes two genes, it doesn't rewrite
    # the panel.
    assert set(cfg["latency_genes"]) == set(_DEF_LATENCY) - set(EBER_GENES)
    assert cfg["latency_genes"] == _DEF_LATENCY_NO_EBER


def test_eber_policy_include_restores_them(tmp_path):
    cfg = load_run_config(_write_cfg(tmp_path, "eber_policy: include\n"))
    assert cfg["latency_genes"] == _DEF_LATENCY
    assert set(EBER_GENES) <= set(cfg["latency_genes"])


def test_explicit_latency_genes_are_still_filtered_under_exclude(tmp_path):
    """A user panel that lists EBER while the policy says exclude is
    contradictory; the policy wins, loudly (a WARNING is logged)."""
    cfg = load_run_config(
        _write_cfg(tmp_path, "latency_genes: [EBER1, EBER2, LMP1, EBNA1]\n"))
    assert cfg["latency_genes"] == ["LMP1", "EBNA1"]


def test_explicit_latency_genes_survive_under_include(tmp_path):
    cfg = load_run_config(
        _write_cfg(tmp_path,
                   "eber_policy: include\nlatency_genes: [EBER1, LMP1]\n"))
    assert cfg["latency_genes"] == ["EBER1", "LMP1"]


def test_invalid_eber_policy_is_a_named_error(tmp_path):
    with pytest.raises(ValueError, match="eber_policy"):
        load_run_config(_write_cfg(tmp_path, "eber_policy: maybe\n"))


def test_call_config_written_by_run_pipeline_carries_the_policy(tmp_path, monkeypatch):
    """The cross-module handoff: whatever `_call_internal.py` eventually does
    with EBER, the policy is on disk next to the data that produced it."""
    written = {}

    def fake_call(path):
        written["cfg"] = yaml.safe_load(open(path))

    for stage in ("_extract", "_align", "_splice_scan", "_build", "_annotate"):
        monkeypatch.setattr(R, stage, lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", fake_call)

    out = tmp_path / "out"
    cfg = {"output_dir": str(out), "enriched": True, "library_prep": "v1", "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}}
    R.run_pipeline(cfg, force=False)

    assert written["cfg"]["eber_policy"] == "exclude"
    assert not set(written["cfg"]["latency_genes"]) & set(EBER_GENES)


def test_run_pipeline_applies_the_policy_to_a_raw_library_dict(tmp_path, monkeypatch):
    """A library caller can hand `run_pipeline` a dict that never went through
    `load_run_config`; the policy must still apply."""
    written = {}
    for stage in ("_extract", "_align", "_splice_scan", "_build", "_annotate"):
        monkeypatch.setattr(R, stage, lambda *a, **k: None)
    monkeypatch.setattr(R, "_call",
                        lambda path: written.update(yaml.safe_load(open(path))))

    cfg = {"output_dir": str(tmp_path / "out"), "enriched": True, "library_prep": "v1", "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01},
           "latency_genes": ["EBER1", "EBER2", "LMP1"]}
    R.run_pipeline(cfg, force=False)

    assert written["latency_genes"] == ["LMP1"]


def test_run_pipeline_rejects_a_bad_policy_from_a_raw_dict(tmp_path, monkeypatch):
    for stage in ("_extract", "_align", "_splice_scan", "_build", "_annotate", "_call"):
        monkeypatch.setattr(R, stage, lambda *a, **k: None)
    cfg = {"output_dir": str(tmp_path / "out"), "enriched": True, "library_prep": "v1", "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}, "eber_policy": "sometimes"}
    with pytest.raises(ValueError, match="eber_policy"):
        R.run_pipeline(cfg, force=False)


# --- 1.18.0: the default follows the library prep ----------------------------

def _write_cfg_for(tmp_path, prep: str, extra: str = "") -> str:
    cfg = tmp_path / f"study_{prep.replace('.', '_')}.yaml"
    cfg.write_text(
        f'output_dir: "{tmp_path}/out"\n'
        f'star_index: "{tmp_path}/idx"\n'
        f'library_prep: {prep}\n'
        + ('' if prep == 'none' else 'gex_absent_ack: true\n')
        + f'whitelist: "{tmp_path}/wl.txt"\n'
        "samples:\n"
        f'  - {{name: S1, cellranger_dir: "{tmp_path}/S1"}}\n'
        + extra
    )
    return str(cfg)


def test_default_eber_policy_follows_the_prep():
    from rebveal._run import LIBRARY_PREPS, default_eber_policy
    assert default_eber_policy("none") == "include"
    for prep in LIBRARY_PREPS:
        if prep != "none":
            assert default_eber_policy(prep) == "exclude", prep
    assert default_eber_policy(None) == "exclude"


def test_standard_library_includes_eber_by_default(tmp_path):
    cfg = load_run_config(_write_cfg_for(tmp_path, "none"))
    assert cfg["eber_policy"] == "include"
    assert set(EBER_GENES) <= set(cfg["latency_genes"])


def test_enriched_library_still_excludes_eber_by_default(tmp_path):
    cfg = load_run_config(_write_cfg_for(tmp_path, "v1"))
    assert cfg["eber_policy"] == "exclude"
    assert not set(cfg["latency_genes"]) & set(EBER_GENES)


def test_an_explicit_policy_beats_the_prep_default(tmp_path):
    cfg = load_run_config(_write_cfg_for(tmp_path, "none", "eber_policy: exclude\n"))
    assert cfg["eber_policy"] == "exclude"
    assert not set(cfg["latency_genes"]) & set(EBER_GENES)
    cfg = load_run_config(_write_cfg_for(tmp_path, "v1", "eber_policy: include\n"))
    assert cfg["eber_policy"] == "include"
