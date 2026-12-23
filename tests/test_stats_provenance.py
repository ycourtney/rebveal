"""summary.json has to say which run produced it.

It used to open with a hardcoded ``'version': 'v10'`` that had no relationship
to ``rebveal.__version__`` and told a reader nothing about the code, the inputs,
or the configuration behind the numbers. A figure built from that file could not
be traced back to the run that made it.
"""
from __future__ import annotations

import csv
import hashlib
import json
import pickle
import subprocess
import sys
from pathlib import Path

import pytest

import rebveal
from rebveal._call_internal import build_provenance, file_fingerprint, git_describe

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"


# --------------------------------------------------------------------------
# the pieces
# --------------------------------------------------------------------------
def test_file_fingerprint_hashes_content(tmp_path):
    p = tmp_path / "x.bin"
    p.write_bytes(b"rebveal" * 1000)
    rec = file_fingerprint(str(p))
    assert rec["status"] == "ok"
    assert rec["sha256"] == hashlib.sha256(b"rebveal" * 1000).hexdigest()
    assert rec["size_bytes"] == 7000
    assert rec["path"] == str(p)
    assert rec["mtime_utc"].endswith("Z")


def test_file_fingerprint_changes_when_content_changes(tmp_path):
    p = tmp_path / "x.bin"
    p.write_bytes(b"a")
    first = file_fingerprint(str(p))["sha256"]
    p.write_bytes(b"b")
    assert file_fingerprint(str(p))["sha256"] != first


def test_file_fingerprint_explains_itself_instead_of_failing(tmp_path):
    """A missing or unconfigured input is recorded as such, never silently."""
    assert file_fingerprint(None)["status"] == "not_configured"
    missing = file_fingerprint(str(tmp_path / "nope"))
    assert missing["status"].startswith("unreadable")
    assert "sha256" not in missing

    big = tmp_path / "big.bin"
    big.write_bytes(b"0" * 4096)
    rec = file_fingerprint(str(big), max_bytes=10)
    assert rec["status"].startswith("not_hashed")
    assert rec["size_bytes"] == 4096, "size is still recorded when the hash is skipped"


def test_git_describe_reports_a_sha_or_says_why_not():
    g = git_describe(rebveal.__file__)
    assert "status" in g
    if g["status"] == "ok":
        assert len(g["sha"]) == 40
        assert isinstance(g["dirty"], bool)
    else:
        assert g["status"] in ("not_a_git_checkout", "git_unavailable")


def test_build_provenance_shape(tmp_path):
    inp = tmp_path / "in.pkl"
    inp.write_bytes(b"x")
    prov = build_provenance(
        resolved_config={"fdr_t3": 0.01},
        seed=42,
        inputs={"pickle": str(inp), "absent": None},
        reference={"gtf": str(inp)},
        extra={"glm_latency_source": "non_b_cells"},
    )
    assert prov["rebveal_version"] == rebveal.__version__
    assert prov["seed"] == 42
    assert prov["resolved_config"]["fdr_t3"] == 0.01
    assert prov["inputs"]["pickle"]["sha256"]
    assert prov["inputs"]["absent"]["status"] == "not_configured"
    assert prov["reference"]["gtf"]["md5"]      # md5 for reference files
    assert prov["environment"]["numpy"] and prov["environment"]["scipy"]
    assert prov["environment"]["python"] and prov["environment"]["platform"]
    assert prov["run_utc"].startswith("20")
    assert prov["command_line"]
    assert prov["glm_latency_source"] == "non_b_cells"


# --------------------------------------------------------------------------
# end to end
# --------------------------------------------------------------------------
def _minimal_cohort(out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    bcs = ["TARGET"] + [f"BG{i:03d}" for i in range(120)]
    inner = {bc: {} for bc in bcs}
    inner["TARGET"] = {"LMP1": {f"U{i}": 1 for i in range(9)},
                       "EBNA1": {f"V{i}": 1 for i in range(9)}}
    inner["BG000"] = {"LMP1": {"s1": 1}}
    inner["BG001"] = {"EBNA1": {"s2": 1}}
    inner["BG002"] = {"LMP2A": {"s3": 1}}
    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)
    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        for bc in bcs:
            w.writerow([f"S1_{bc}", 5000])
    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for bc in bcs:
            w.writerow([f"S1_{bc}", "TRUE"])
    (out_dir / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n'
        'latency_genes: [LMP1, LMP2A, EBNA1, EBER1]\nlytic_genes: [BZLF1]\n')
    return out_dir / "config.yaml"


@pytest.fixture(scope="module")
def summary(tmp_path_factory):
    out = tmp_path_factory.mktemp("prov")
    cfg = _minimal_cohort(out)
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg),
                        "--threshold", "0.1"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads((out / "summary.json").read_text()), out


def test_summary_carries_a_provenance_block(summary):
    s, _ = summary
    assert "provenance" in s, "summary.json must be self-describing"


def test_provenance_pins_the_code(summary):
    s, _ = summary
    p = s["provenance"]
    assert p["rebveal_version"] == rebveal.__version__
    assert s["rebveal_version"] == rebveal.__version__
    assert p["caller_algorithm"] == "v10", (
        "the old hardcoded 'v10' is an algorithm label, kept but no longer "
        "masquerading as a package version")
    assert "status" in p["git"]
    assert p["environment"]["numpy"] and p["environment"]["scipy"]


def test_provenance_pins_the_inputs(summary):
    s, out = summary
    inputs = s["provenance"]["inputs"]
    pkl = inputs["pickle"]
    assert pkl["status"] == "ok"
    expected = hashlib.sha256((out / "rebveal_cell_genes.pkl").read_bytes()).hexdigest()
    assert pkl["sha256"] == expected
    for label in ("ncount_csv", "metadata_csv", "config_yaml"):
        assert inputs[label]["status"] == "ok", label
        assert inputs[label]["sha256"]
    # inputs that were not configured are present and labelled, not omitted
    assert inputs["vdj_csv"]["status"] in ("not_configured", "unreadable: FileNotFoundError")


def test_provenance_pins_the_reference(summary):
    s, _ = summary
    gtf = s["provenance"]["reference"]["gtf"]
    assert gtf["path"].endswith(".gtf")
    assert gtf["status"] == "ok" and len(gtf["md5"]) == 32


def test_provenance_pins_the_resolved_config_and_seed(summary):
    s, _ = summary
    p = s["provenance"]
    assert p["seed"] == s["seed"]
    cfg = p["resolved_config"]
    assert cfg["fdr_t3"] == 0.01
    assert cfg["eber_policy"] == "exclude"
    assert cfg["min_latency_umi"] == 2
    assert cfg["n_sim"] >= 1000
    assert "NB1" in cfg["nb_parameterisation"]
    assert cfg["latency_genes_used"] and cfg["lytic_genes"]
    assert cfg["sample_thresholds"] == {"S1": 0.1}


def test_provenance_records_which_null_the_glm_was_fit_on(summary):
    """C1's audit trail: a reader can tell whether the ambient null was real."""
    s, _ = summary
    assert s["provenance"]["glm_latency_source"] in ("non_b_cells", "b_cells_trimmed")
    assert s["glm_latency_source"] == s["provenance"]["glm_latency_source"]
    # this fixture is B-cells-only, so it must have taken the honest fallback
    assert s["glm_latency_source"] == "b_cells_trimmed"


def test_provenance_records_a_timestamp_and_the_command_line(summary):
    s, _ = summary
    p = s["provenance"]
    assert p["run_utc"].startswith("20") and "T" in p["run_utc"]
    assert any("_call_internal" in a for a in p["command_line"])
