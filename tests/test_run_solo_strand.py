"""`solo_strand` must reach STARsolo from study.yaml.

`rebveal align` has always accepted `--solo-strand`, but `rebveal run` never
forwarded it, so every config-driven run was pinned to `Reverse`. That is
right for 10x 5' (R2 reads antisense to the transcript) and wrong for 10x 3'
(R2 reads sense, STARsolo wants `Forward`). On a 3' library `Reverse` counts
each read against the gene on the OPPOSITE strand, which at the BART locus
means the antisense BALF lytic ORFs. Nothing errors.
"""
from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import pytest

import rebveal._run as R
from rebveal._run import load_run_config


def _yaml(tmp_path: Path, extra: str = "", sample_extra: str = "") -> str:
    cfg = tmp_path / "study.yaml"
    cfg.write_text(
        f'library_prep: none\noutput_dir: "{tmp_path}/out"\nstar_index: "{tmp_path}/idx"\n'
        f'whitelist: "{tmp_path}/wl.txt"\n{extra}'
        f'samples:\n  - {{name: S1, cellranger_dir: "{tmp_path}/S1"{sample_extra}}}\n')
    return str(cfg)


def _run_cfg(tmp_path: Path, monkeypatch, top: dict | None = None,
             sample: dict | None = None, hyb: bool = False) -> list[str]:
    """Run the pipeline with subprocess stubbed; return the align argv."""
    calls: list[list[str]] = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)
    monkeypatch.setattr(R, "_capture_call", lambda *a, **k: ({}, {}))

    cr_dir = tmp_path / "cellranger" / "S1"
    filtered = cr_dir / "filtered_feature_bc_matrix"
    filtered.mkdir(parents=True)
    with gzip.open(filtered / "barcodes.tsv.gz", "wt") as f:
        f.write("AAAA-1\n")
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "star_index": "idx",
        "whitelist": "wl",
        "samples": [dict({"name": "S1", "cellranger_dir": str(cr_dir),
                          "r1": str(raw_r1), "r2": str(raw_r2)}, **(sample or {}))],
        "pipeline": {"fdr_t3": 0.01},
    }
    cfg.update({"capture_mode": "hyb"} if hyb else {"enriched": True})
    cfg.update(top or {})
    R.run_pipeline(cfg, force=False)
    align_cmd = calls[1]
    assert "align" in align_cmd
    return align_cmd


def _strand(cmd: list[str]) -> str:
    assert "--solo-strand" in cmd, "run never told align which strand to use"
    return cmd[cmd.index("--solo-strand") + 1]


def test_config_defaults_solo_strand_to_auto(tmp_path):
    assert load_run_config(_yaml(tmp_path))["solo_strand"] == "auto"


def test_config_honors_forward(tmp_path):
    cfg = load_run_config(_yaml(tmp_path, "solo_strand: Forward\n"))
    assert cfg["solo_strand"] == "Forward"


def test_config_rejects_a_bogus_study_value(tmp_path):
    with pytest.raises(ValueError, match="solo_strand"):
        load_run_config(_yaml(tmp_path, "solo_strand: forward\n"))


def test_config_rejects_a_bogus_sample_value(tmp_path):
    with pytest.raises(ValueError, match="S1"):
        load_run_config(_yaml(tmp_path, sample_extra=", solo_strand: Fwd"))


def test_run_passes_reverse_by_default(tmp_path, monkeypatch):
    assert _strand(_run_cfg(tmp_path, monkeypatch)) == "Reverse"


def test_run_threads_forward_into_align(tmp_path, monkeypatch):
    cmd = _run_cfg(tmp_path, monkeypatch, top={"solo_strand": "Forward"})
    assert _strand(cmd) == "Forward"


def test_sample_value_overrides_the_study_value(tmp_path, monkeypatch):
    """A cohort can mix 5' and 3' libraries; strand belongs to the sample."""
    cmd = _run_cfg(tmp_path, monkeypatch, top={"solo_strand": "Reverse"},
                   sample={"solo_strand": "Forward"})
    assert _strand(cmd) == "Forward"


def test_run_threads_forward_into_align_hyb(tmp_path, monkeypatch):
    cmd = _run_cfg(tmp_path, monkeypatch, top={"solo_strand": "Forward"}, hyb=True)
    assert "--capture-mode" in cmd
    assert _strand(cmd) == "Forward"


# --- auto: read the chemistry off R1 when R1 is long enough to show it ----- #

def _fastq(path: Path, umi_len: int, after_umi: str, n: int = 200) -> str:
    import random
    rng = random.Random(3)
    with gzip.open(path, "wt") as f:
        for i in range(n):
            seq = "".join(rng.choice("ACGT") for _ in range(16 + umi_len)) + after_umi
            f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return str(path)


POLY_DT = "T" * 30 + "GATTACAGGC" * 8
TSO = "TTTCTTATATGGG" + "GATTACAGGC" * 8


def test_auto_picks_forward_for_a_visibly_three_prime_r1(tmp_path):
    r1 = _fastq(tmp_path / "r1.fq.gz", 12, POLY_DT)
    assert R._resolve_solo_strand({"name": "S1", "r1": r1}, "auto") == "Forward"


def test_auto_picks_reverse_for_a_visibly_five_prime_r1(tmp_path):
    r1 = _fastq(tmp_path / "r1.fq.gz", 12, TSO)
    assert R._resolve_solo_strand({"name": "S1", "r1": r1}, "auto") == "Reverse"


def test_auto_falls_back_to_reverse_and_says_so_on_a_barcode_only_r1(tmp_path, capsys):
    r1 = _fastq(tmp_path / "r1.fq.gz", 12, "")
    assert R._resolve_solo_strand({"name": "S1", "r1": r1}, "auto") == "Reverse"
    assert "solo_strand" in capsys.readouterr().out


def test_explicit_reverse_on_a_three_prime_r1_is_honoured_but_loud(tmp_path, capsys):
    r1 = _fastq(tmp_path / "r1.fq.gz", 12, POLY_DT)
    assert R._resolve_solo_strand({"name": "S1", "r1": r1}, "Reverse") == "Reverse"
    assert "WARNING" in capsys.readouterr().out


def test_three_prime_v2_umi_length_is_read_off_r1(tmp_path):
    r1 = _fastq(tmp_path / "r1.fq.gz", 10, POLY_DT)
    assert R._resolve_umi_len({"name": "S1", "r1": r1}, 12) == 10


# --- after alignment: the one check that works at any R1 length ------------ #

def _sidecar(tmp_path: Path, libs: dict) -> str:
    import json

    from rebveal._build_pickle import sidecar_path
    pkl = tmp_path / "counts.pkl"
    sidecar_path(pkl).write_text(json.dumps({"libraries": libs}))
    return str(pkl)


def test_measured_sense_reads_contradict_reverse(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"strand_filter": "sense", "strand_purity": 0.02,
                                     "strand_purity_n": 900}})
    assert list(R._solo_strand_contradictions(pkl, {"S1": "Reverse"})) == ["S1"]


def test_measured_antisense_reads_contradict_forward(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"strand_filter": "antisense"}})
    assert list(R._solo_strand_contradictions(pkl, {"S1": "Forward"})) == ["S1"]


def test_agreeing_or_unmeasured_strand_is_not_a_contradiction(tmp_path):
    pkl = _sidecar(tmp_path, {"A": {"strand_filter": "antisense"},
                              "B": {"strand_filter": "unstranded"},
                              "C": {"strand_filter": "sense"}})
    got = R._solo_strand_contradictions(
        pkl, {"A": "Reverse", "B": "Reverse", "C": "Forward"})
    assert not got
