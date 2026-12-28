"""Regressions from the adversarial review of the `eber_candidate` tier.

Each test is one finding: what the ambient line may call an empty droplet,
how `eber_policy` is resolved and recorded, what the UMI screen and the
candidate row say, and what a malformed input does.
"""
from __future__ import annotations

import csv
import json
import logging
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import pytest
import yaml
from click.testing import CliRunner

import rebveal
import rebveal._run as run_mod
from rebveal._build_pickle import sidecar_path
from rebveal._config_keys import config_key_warnings
from rebveal._eber_ambient import (
    MIN_EMPTY_DROPLETS,
    ambient_context,
    empty_droplets,
)
from rebveal._eber_candidates import EberMolecules, collect_eber_molecules
from rebveal._primary_output import eber_caveats
from rebveal.cli import main as cli_main
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"
_HEAD = "# EBER CANDIDATES (call == eber_candidate): "
_LATENCY = ["BYRF1_EBNA2", "EBER1", "EBER2", "LMP1", "BART"]
GOOD = "TTCGTCTTTG"
Cells = Dict[str, Dict]


def _b_cells() -> Cells:
    """200 quiet B cells, 2 seed cells and 1 clean single-EBER cell."""
    cells: Cells = {f"BG{i:03d}": {} for i in range(200)}
    cells["BG000"] = {"LMP1": {"ACGGTCAGTC": 2}}
    cells["BG001"] = {"BART": {"CAGTTGACCA": 2}}
    cells["CAND"] = {"EBER1": {GOOD: 4}}
    return cells


def _cohort(out: Path, samples: Dict[str, Cells], *, pipeline: Optional[Dict] = None,
            top: Optional[Dict] = None,
            extra_depth: Sequence[Sequence] = (),
            raw: Optional[Dict] = None) -> Path:
    """Write pickle, depth table, metadata and a `rebveal call` config."""
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump(raw or {s: {0.1: cells} for s, cells in samples.items()}, f)
    mark_fragment_counted(out / "rebveal_cell_genes.pkl")
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        for s, cells in samples.items():
            w.writerows([f"{s}_{bc}", 5000] for bc in cells)
        w.writerows(extra_depth)
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for s, cells in samples.items():
            w.writerows([f"{s}_{bc}", "TRUE"] for bc in cells)
    pipe = {"fdr_t3": 0.01, "fdr_t4": 0.01, "paired": False,
            "min_reads_per_umi": 2, "eber_policy": "include"}
    pipe.update(pipeline or {})
    cfg = {"samples": [{"name": s} for s in samples], "output_dir": str(out),
           "pipeline": {k: v for k, v in pipe.items() if v is not None},
           "latency_genes": _LATENCY, "lytic_genes": ["BZLF1"]}
    cfg.update(top or {})
    path = out / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


def _call(cfg: Path, *flags: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                           "--threshold", "0.1", *flags],
                          capture_output=True, text=True)


def _ok(cfg: Path, *flags: str) -> Path:
    r = _call(cfg, *flags)
    assert r.returncode == 0, r.stderr
    return cfg.parent


def _rows(out: Path) -> List[Dict[str, str]]:
    with open(out / "ebv_positive_cells.csv", newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def _row(out: Path, barcode: str, sample: str = "S1") -> Dict[str, str]:
    (row,) = [r for r in _rows(out)
              if r["barcode"] == barcode and r["sample"] == sample]
    return row


def _header(out: Path) -> List[str]:
    with open(out / "ebv_positive_cells.csv") as f:
        return [line.rstrip("\n") for line in f if line.startswith("#")]


def _summary(out: Path) -> Dict:
    return json.loads((out / "summary.json").read_text())


# --------------------------------------------------------------------------
# C1: what counts as an empty droplet
# --------------------------------------------------------------------------
def test_unannotated_cells_are_not_empty_droplets(tmp_path: Path) -> None:
    """40 barcodes as deep as cells, missing from the metadata, hold EBER."""
    cells = _b_cells()
    pkl = dict(cells)
    depth = []
    for i in range(40):
        pkl[f"QCFAIL{i:02d}"] = {"EBER1": {GOOD: 3}}
        depth.append([f"S1_QCFAIL{i:02d}", 9000])
    cfg = _cohort(tmp_path / "qc", {"S1": cells}, extra_depth=depth,
                  raw={"S1": {0.1: pkl}})
    out = _ok(cfg)
    (line,) = [h for h in _header(out) if "ambient context" in h]
    assert "not measured" in line and "100 or more" in line
    assert _summary(out)["eber_candidate_tier"]["ambient"] is None


def test_the_depth_window_and_the_minimum_count() -> None:
    cells = {("S1", f"C{i}") for i in range(200)}
    depth = {k: 5000.0 for k in cells}
    depth.update({("S1", f"E{i}"): 40.0 for i in range(120)})
    depth[("S1", "TOO_SHALLOW")] = 9.0
    depth[("S1", "TOO_DEEP")] = 501.0
    depth[("S1", "AT_CEILING")] = 500.0
    depth[("S1", "EXCLUDED")] = 40.0
    depth[("S2", "OTHER")] = 40.0
    got = empty_droplets("S1", depth, cells, excluded=[("S1", "EXCLUDED")])
    assert len(got) == 121 and ("S1", "AT_CEILING") in got
    assert not {("S1", "TOO_SHALLOW"), ("S1", "TOO_DEEP"), ("S1", "EXCLUDED")} & set(got)
    assert empty_droplets("S2", depth, cells) == [], "no cells, so no ceiling"

    found = {("S1", 0.1, "E0"): EberMolecules(n_pass=1)}
    amb = ambient_context(["S1"], depth, cells, [("S1", "EXCLUDED")],
                          cells, found, {"S1": 0.1})
    assert (amb["n_empty_droplets"], amb["n_empty_droplets_with_eber"]) == (121, 1)
    few = {k: v for k, v in depth.items()
           if k in cells or k[1] in {f"E{i}" for i in range(MIN_EMPTY_DROPLETS - 1)}}
    assert ambient_context(["S1"], few, cells, [], cells, found, {"S1": 0.1}) is None


def test_one_samples_rate_is_not_applied_to_another_samples_b_cells(
        tmp_path: Path) -> None:
    """S1 has 120 empty droplets, S2 has none: S2's B cells stay out."""
    s1, s2 = _b_cells(), _b_cells()
    pkl1 = dict(s1, EMPTY000={"EBER1": {"CAGTCAGGTC": 2}})
    depth = [[f"S1_EMPTY{i:03d}", 40] for i in range(120)]
    cfg = _cohort(tmp_path / "two", {"S1": s1, "S2": s2}, extra_depth=depth,
                  raw={"S1": {0.1: pkl1}, "S2": {0.1: s2}})
    out = _ok(cfg)
    amb = _summary(out)["eber_candidate_tier"]["ambient"]
    assert amb["samples"] == ["S1"] and amb["n_samples_total"] == 2
    assert amb["n_b_cells"] == len(s1)
    assert amb["expected_b_cells_with_eber"] == pytest.approx(len(s1) / 120)
    (line,) = [h for h in _header(out) if "ambient context" in h]
    assert "1 of 120 empty droplets" in line
    assert "Covers 1 of 2 samples (S1)" in line
    assert f"among {len(s1)} B cells" in line


# --------------------------------------------------------------------------
# I1: `rebveal call --eber-policy`
# --------------------------------------------------------------------------
def test_rebveal_call_takes_eber_policy(tmp_path: Path) -> None:
    cfg = _cohort(tmp_path / "flag", {"S1": _b_cells()},
                  pipeline={"eber_policy": None})
    runner = CliRunner()
    assert "--eber-policy" in runner.invoke(cli_main, ["call", "--help"]).output
    bad = runner.invoke(cli_main, ["call", "--config", str(cfg),
                                   "--eber-policy", "downweight"])
    assert bad.exit_code != 0
    r = subprocess.run([sys.executable, "-m", "rebveal.cli", "call", "--config",
                        str(cfg), "--threshold", "0.1", "--eber-policy", "include"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    summary = _summary(cfg.parent)
    assert (summary["eber_policy"], summary["eber_policy_source"]) == ("include", "cli")
    assert _row(cfg.parent, "CAND")["call"] == "eber_candidate"
    assert "# eber_policy: include (set with --eber-policy)" in _header(cfg.parent)


# --------------------------------------------------------------------------
# I2, I3a, M3 at config load
# --------------------------------------------------------------------------
def _study(tmp_path: Path, body: str, prep: str = "none",
           samples: Optional[str] = None) -> str:
    path = tmp_path / "study.yaml"
    samples = samples or f'  - {{name: S1, cellranger_dir: "{tmp_path}/S1"}}\n'
    path.write_text(
        f'output_dir: "{tmp_path}/out"\nstar_index: "{tmp_path}/idx"\n'
        f'whitelist: "{tmp_path}/wl.txt"\nlibrary_prep: {prep}\n'
        + ("" if prep == "none" else "gex_absent_ack: true\n")
        + f"samples:\n{samples}{body}")
    return str(path)


def test_pipeline_eber_policy_is_hoisted_to_the_one_effective_policy(
        tmp_path: Path) -> None:
    cfg = run_mod.load_run_config(
        _study(tmp_path, "pipeline:\n  eber_policy: exclude\n"))
    assert cfg["eber_policy"] == "exclude"
    assert cfg["eber_policy_source"] == "config"
    assert "eber_policy" not in cfg["pipeline"]
    assert "EBER1" not in cfg["latency_genes"]


def test_two_different_eber_policies_are_a_config_error(tmp_path: Path) -> None:
    with pytest.raises(ValueError) as err:
        run_mod.load_run_config(_study(
            tmp_path, "eber_policy: include\npipeline:\n  eber_policy: exclude\n"))
    assert "eber_policy: 'include'" in str(err.value)
    assert "pipeline.eber_policy: 'exclude'" in str(err.value)
    same = run_mod.load_run_config(_study(
        tmp_path, "eber_policy: include\npipeline:\n  eber_policy: include\n"))
    assert same["eber_policy"] == "include" and "eber_policy" not in same["pipeline"]


def test_pipeline_eber_policy_is_validated_like_the_top_level_key(
        tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="eber_policy must be one of"):
        run_mod.load_run_config(
            _study(tmp_path, "pipeline:\n  eber_policy: downweight\n"))


def test_the_caller_refuses_two_different_policies_too(tmp_path: Path) -> None:
    cfg = _cohort(tmp_path / "both", {"S1": _b_cells()},
                  pipeline={"eber_policy": "exclude"},
                  top={"eber_policy": "include"})
    r = _call(cfg)
    assert r.returncode != 0 and "set twice" in r.stderr
    assert "Traceback" not in r.stderr


def test_a_defaulted_policy_is_recorded_as_a_default(tmp_path: Path) -> None:
    cfg = run_mod.load_run_config(_study(tmp_path, ""))
    assert (cfg["eber_policy"], cfg["eber_policy_source"]) == ("include", "default")
    enriched = run_mod.load_run_config(_study(tmp_path, "", prep="v1"))
    assert (enriched["eber_policy"], enriched["eber_policy_source"]) == ("exclude", "default")
    typed = run_mod.load_run_config(
        _study(tmp_path, "eber_policy: include\neber_policy_source: default\n"))
    assert typed["eber_policy_source"] == "config", "a typed source is not believed"


@pytest.mark.parametrize("sample", [
    '{{name: E, cellranger_dir: "{d}/E", library: eber, donor: D1}}',
    '{{name: E, cellranger_dir: "{d}/E", enriched: true}}',
])
def test_a_defaulted_include_stops_on_a_non_gex_sample(tmp_path: Path,
                                                       sample: str) -> None:
    samples = (f'  - {{name: G, cellranger_dir: "{tmp_path}/G", library: gex, '
               f'donor: D1}}\n  - {sample.format(d=tmp_path)}\n')
    with pytest.raises(ValueError) as err:
        run_mod.load_run_config(_study(tmp_path, "", samples=samples))
    assert "eber_policy is not set" in str(err.value)
    assert "E" in str(err.value) and "bulk amplicon" in str(err.value)
    for policy in ("include", "exclude"):
        cfg = run_mod.load_run_config(
            _study(tmp_path, f"eber_policy: {policy}\n", samples=samples))
        assert cfg["eber_policy"] == policy


def test_eber_candidates_must_be_a_boolean(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="pipeline.eber_candidates must be true or false"):
        run_mod.load_run_config(
            _study(tmp_path, "pipeline:\n  eber_candidates: nope\n"))
    ok = run_mod.load_run_config(
        _study(tmp_path, "pipeline:\n  eber_candidates: false\n"))
    assert ok["pipeline"]["eber_candidates"] is False
    cfg = _cohort(tmp_path / "nope", {"S1": _b_cells()},
                  pipeline={"eber_candidates": "nope"})
    r = _call(cfg)
    assert r.returncode != 0
    assert "pipeline.eber_candidates must be true or false" in r.stderr
    assert "Traceback" not in r.stderr


def test_a_top_level_eber_candidates_key_is_pointed_at_pipeline() -> None:
    (line,) = config_key_warnings({"eber_candidates": False}, context="run")
    assert "'eber_candidates'" in line and "`pipeline:`" in line


# --------------------------------------------------------------------------
# I3b: include over a library whose EBER looks like an amplicon
# --------------------------------------------------------------------------
def _sidecar(tmp_path: Path, suggested: str, **facts: object) -> Path:
    pkl = tmp_path / "rebveal_cell_genes.pkl"
    pkl.write_bytes(pickle.dumps({}))
    lib = {"eber_policy_suggested": suggested,
           "eber_verdict": "one barcode holds 98% of EBER molecules"}
    lib.update(facts)
    sidecar_path(pkl).write_text(json.dumps({"libraries": {"LIB1": lib}}))
    return pkl


def test_too_few_eber_barcodes_to_judge_is_not_an_amplicon(tmp_path: Path) -> None:
    """The detector suggests exclude when it cannot decide. That is silence."""
    undecided = _sidecar(tmp_path, "exclude", eber_is_amplicon=None)
    assert run_mod._assert_eber_policy_matches_data(
        undecided, "include", {}) == "not_applicable"
    old = _sidecar(tmp_path, "exclude", eber_verdict=(
        "only 2 EBER-carrying barcode(s): too few to tell (unknown)"))
    assert run_mod._assert_eber_policy_matches_data(
        old, "include", {}) == "not_applicable"
    positive = _sidecar(tmp_path, "exclude", eber_is_amplicon=True)
    assert run_mod._assert_eber_policy_matches_data(
        positive, "include", {}) == "amplicon_suspected"


def test_include_over_an_amplicon_warns_and_does_not_stop(
        tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    pkl = _sidecar(tmp_path, "exclude")
    with caplog.at_level(logging.WARNING, logger=run_mod.logger.name):
        status = run_mod._assert_eber_policy_matches_data(pkl, "include", {})
    assert status == "amplicon_suspected"
    assert "BULK AMPLICON" in caplog.text and "LIB1" in caplog.text
    assert run_mod._assert_eber_policy_matches_data(
        pkl, "include", {"eber_policy_ack": True}) == "acked"
    assert run_mod._assert_eber_policy_matches_data(
        _sidecar(tmp_path, "include"), "include", {}) == "not_applicable"
    assert eber_caveats("include", "acked") == []
    (caveat,) = eber_caveats("include", "amplicon_suspected", libraries=["LIB1"])
    assert "LIB1" in caveat and "SUSPECT" in caveat and "eber_policy_ack" in caveat


def test_the_amplicon_caveat_reaches_the_answer_file(tmp_path: Path) -> None:
    cfg = _cohort(tmp_path / "amp", {"S1": _b_cells()}, top={
        "eber_policy_check": "amplicon_suspected",
        "eber_policy_check_libraries": ["S1"]})
    out = _ok(cfg)
    (caveat,) = [h for h in _header(out)
                 if h.startswith("# CAVEAT:") and "AMPLICON" in h]
    assert "S1" in caveat and "eber_candidate" in caveat
    assert _summary(out)["eber_policy_check"] == "amplicon_suspected"


# --------------------------------------------------------------------------
# I4, M4, M6: what the screen and the row say
# --------------------------------------------------------------------------
def test_a_umi_shared_with_another_gene_is_rejected(tmp_path: Path) -> None:
    found = collect_eber_molecules(
        {"S1": {0.1: {"BC": {"EBER1": {GOOD: 4}, "BZLF1": {GOOD: 4}}}}})
    hit = found[("S1", 0.1, "BC")]
    assert hit.n_pass == 0
    assert hit.rejected == ((GOOD, "is also assigned to BZLF1, so it is one "
                                   "ambiguously placed molecule"),)
    both = collect_eber_molecules(
        {"S1": {0.1: {"BC": {"EBER1": {GOOD: 4}, "EBER2": {GOOD: 4}}}}})
    assert both[("S1", 0.1, "BC")].n_pass == 1, "EBER1+EBER2 is not ambiguous"

    cells = _b_cells()
    cells["CHIM"] = {"EBER1": {"ACGTCAGTCA": 4}, "BZLF1": {"ACGTCAGTCA": 4}}
    cells["BOTH"] = {"EBER1": {"GACTTGCAAC": 4}, "EBER2": {"GACTTGCAAC": 4}}
    out = _ok(_cohort(tmp_path / "chim", {"S1": cells}))
    row = _row(out, "CHIM")
    assert row["call"] == "evidence_only"
    assert "the same UMI is also assigned to BZLF1" in row["why"]
    assert "one ambiguously placed molecule" in row["why"]
    # The caller counts the shared UMI once per gene: 2 latency molecules,
    # so the cell is tested and is never a candidate.
    assert _row(out, "BOTH")["call"] == "evidence_only"
    assert "eber_candidate" not in _row(out, "BOTH")["why"]


def test_a_candidate_row_shows_its_lytic_molecules(tmp_path: Path) -> None:
    cells = _b_cells()
    umis = ["".join("ACGT"[(i >> s) & 3] for s in (0, 2, 4)) + "GTCAGAC"
            for i in range(30)]
    cells["DEBRIS"] = {"EBER1": {GOOD: 4}, "BZLF1": {u: 3 for u in umis}}
    out = _ok(_cohort(tmp_path / "lytic", {"S1": cells}))
    row = _row(out, "DEBRIS")
    assert row["call"] == "eber_candidate"
    assert "also holds 30 EBV molecules off the latency panel" in row["why"]
    assert "off the latency panel" not in _row(out, "CAND")["why"]


# --------------------------------------------------------------------------
# M1, M2, M5, M7
# --------------------------------------------------------------------------
def test_downweight_is_not_described_as_no_evidence(tmp_path: Path) -> None:
    out = _ok(_cohort(tmp_path / "down", {"S1": _b_cells()},
                      pipeline={"eber_policy": "downweight"}))
    (line,) = [h for h in _header(out) if h.startswith(_HEAD)]
    assert "downweight" in line and "not per-cell evidence" not in line
    assert _summary(out)["n_eber_candidates"] == 0


@pytest.mark.parametrize("top,pipeline,source,words", [
    ({"eber_policy": "include", "eber_policy_source": "default",
      "library_prep": "none"}, {"eber_policy": None}, "default",
     "# eber_policy: include (default for library_prep: none)"),
    ({}, {"eber_policy": "include"}, "config",
     "# eber_policy: include (set in the config)"),
    ({}, {"eber_policy": None}, "default",
     "# eber_policy: exclude (default of `rebveal call`; no policy was set)"),
])
def test_the_answer_file_says_where_the_policy_came_from(
        tmp_path: Path, top: Dict, pipeline: Dict, source: str, words: str) -> None:
    out = _ok(_cohort(tmp_path / "src", {"S1": _b_cells()}, top=top,
                      pipeline=pipeline))
    assert _summary(out)["eber_policy_source"] == source
    assert words in _header(out)


def test_a_matrix_sample_beside_a_bam_sample_is_named(tmp_path: Path) -> None:
    s1, s2 = _b_cells(), _b_cells()
    s2 = {bc: {g: {f"u{i}": 1 for i, _ in enumerate(u)} for g, u in genes.items()}
          for bc, genes in s2.items()}
    s1["CAND"] = {"EBER1": {GOOD: 4}}
    depth = [[f"S2_EMPTY{i:03d}", 40] for i in range(120)]
    out = _ok(_cohort(tmp_path / "mixed", {"S1": s1, "S2": s2},
                      pipeline={"min_reads_per_umi": 1}, extra_depth=depth))
    tier = _summary(out)["eber_candidate_tier"]
    assert tier["status"] == "on" and tier["unscreened_samples"] == ["S2"]
    assert tier["ambient"] is None, "S2's empty droplets are not screenable"
    (line,) = [h for h in _header(out) if "could NOT run for" in h]
    assert "S2" in line and "per-UMI read support" in line
    assert _row(out, "CAND", "S1")["call"] == "eber_candidate"
    assert _row(out, "CAND", "S2")["call"] == "evidence_only"


def test_a_v1_pickle_is_a_one_line_error(tmp_path: Path) -> None:
    cells = _b_cells()
    v1 = {"S1": {0.1: {bc: {g: len(u) for g, u in genes.items()}
                       for bc, genes in cells.items() if genes}}}
    r = _call(_cohort(tmp_path / "v1", {"S1": cells}, raw=v1,
                      pipeline={"min_reads_per_umi": 1}))
    assert r.returncode != 0
    assert "Traceback" not in r.stderr
    assert "legacy v1 format" in r.stderr and "Rebuild" in r.stderr
