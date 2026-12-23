"""A config key that is accepted and then ignored must say so.

`pipeline.min_latency_umi` and `pipeline.restrict_to_bcells` were defaulted
into every config and read by nothing: the latency floor is a fixed constant.
Someone who writes `min_latency_umi: 1` believes it took effect. The same goes
for any misspelt key, which YAML accepts without comment.

These are warnings, never errors: no config that loads today may stop loading.
"""
from __future__ import annotations

import logging
import re
import subprocess
import sys
from pathlib import Path
from typing import List

import pytest
import yaml

import rebveal
from rebveal._config_keys import config_key_warnings
from rebveal._run import load_run_config

REPO = Path(__file__).resolve().parents[1]
_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

BASE = {
    "library_prep": "none", "output_dir": "out", "star_index": "idx",
    "whitelist": "wl", "samples": [{"name": "S1", "r1": "a", "r2": "b",
                                    "cellranger_dir": "c"}],
}


def _warn(extra: dict, context: str = "run") -> List[str]:
    return config_key_warnings({**BASE, **extra}, context=context)


class TestIgnoredKeys:
    @pytest.mark.parametrize("key,value", [
        ("min_latency_umi", 1), ("min_latency_umi", 3),
        ("restrict_to_bcells", False), ("seed", 7),
    ])
    def test_a_value_that_would_change_nothing_is_named(self, key: str, value: object) -> None:
        (line,) = _warn({"pipeline": {key: value}})
        assert f"pipeline.{key}" in line and "ignored" in line

    @pytest.mark.parametrize("key,value", [
        ("min_latency_umi", 2), ("restrict_to_bcells", True), ("seed", 42),
    ])
    def test_restating_what_already_happens_is_quiet(self, key: str, value: object) -> None:
        assert _warn({"pipeline": {key: value}}) == []

    def test_panel_is_derived_not_read(self) -> None:
        (line,) = _warn({"panel": "v2.2"})
        assert "panel" in line and "library_prep" in line

    @pytest.mark.parametrize("key", ["min_reads_per_umi", "precision_filter"])
    def test_run_reads_caller_settings_only_under_pipeline(self, key: str) -> None:
        (line,) = _warn({key: 2})
        assert "pipeline:" in line and key in line
        assert _warn({"pipeline": {key: 2}}) == []
        assert _warn({key: 2}, context="call") == []


class TestUnknownKeys:
    def test_top_level_typo_gets_a_suggestion(self) -> None:
        (line,) = _warn({"star_idx": "x"})
        assert "'star_idx'" in line and "star_index" in line

    def test_pipeline_typo_gets_a_suggestion(self) -> None:
        (line,) = _warn({"pipeline": {"fdr_t33": 0.05}})
        assert "pipeline.fdr_t33" in line and "fdr_t3" in line

    def test_sample_typo_names_the_sample(self) -> None:
        cfg = dict(BASE)
        cfg["samples"] = [{**BASE["samples"][0], "cellranger_dirr": "x"}]
        (line,) = config_key_warnings(cfg)
        assert "S1" in line and "cellranger_dir" in line

    def test_a_key_at_the_wrong_level_says_where_it_belongs(self) -> None:
        cfg = dict(BASE)
        cfg["samples"] = [{**BASE["samples"][0], "eber_policy": "include"}]
        (line,) = config_key_warnings(cfg)
        assert "top level" in line

    def test_nothing_to_suggest_still_warns(self) -> None:
        (line,) = _warn({"zzzz": 1})
        assert "'zzzz'" in line and "not a key rebveal reads" in line

    def test_malformed_sections_do_not_crash(self) -> None:
        assert isinstance(config_key_warnings({"pipeline": None, "samples": "S1"}), list)
        assert isinstance(config_key_warnings({"samples": [None, "S1"]}), list)


def _yaml_keys_read_by(*modules: str) -> set:
    """String keys the given modules read off a config mapping."""
    found = set()
    pat = re.compile(
        r"\b(?:cfg|_yaml|_pipe|pipeline|pipeline_cfg|p|s|_s|sample)"
        r"(?:\.(?:get|setdefault)\(\s*|\[)[\"']([a-z_0-9.]+)[\"']")
    for name in modules:
        found |= set(pat.findall((Path(rebveal.__file__).parent / name).read_text()))
    return found


class TestNoValidConfigWarns:
    def test_every_key_the_code_reads_is_known(self) -> None:
        """Guards the allow-list against drift: a key added to the code and not
        to the list would make a valid config warn."""
        from rebveal import _config_keys as ck
        known = ck.TOP_LEVEL | ck.PIPELINE | ck.PER_SAMPLE | set(ck.IGNORED_PIPELINE)
        # Keys of diagnostics/summary records that share a variable name with
        # the config in `_run.py`; none of them is read from a study config.
        not_config = {
            "strand_filter", "strand_purity", "strand_purity_n", "n_primary",
            "n_strand_from_motif", "n_strand_motif_disagreed", "bam_references",
            "n_motif_no_contig_seq", "dropped_ebv_by_contig", "primary_by_contig",
            "reference_fasta_contigs", "n_trjunc_unprojectable", "n_total",
            "n_trjunc_projected", "n_trjunc_crossing", "n_pass_quality",
            "n_in_amplicon", "n_gene_assigned", "n_dropped_wrong_contig",
            "n_dropped_no_gene", "n_dropped_lowcomplexity", "eber_verdict",
            "eber_policy_suggested", "high", "medium", "pickles",
        }
        read = _yaml_keys_read_by("_run.py", "_cohort_schema.py") - not_config
        assert read - known == set()

    @pytest.mark.parametrize("rel,context", [
        ("examples/slurm/study_cohort.yaml", "run"),
        ("examples/mini/mini.yaml", "call"),
    ])
    def test_shipped_example_configs_are_clean(self, rel: str, context: str) -> None:
        cfg = yaml.safe_load((REPO / rel).read_text())
        assert config_key_warnings(cfg, context=context) == []

    def test_commented_out_options_in_the_cohort_example_are_known(self) -> None:
        text = (REPO / "examples/slurm/study_cohort.yaml").read_text()
        for key in re.findall(r"^# ([a-z_]+): ", text, flags=re.M):
            assert _warn({key: 1}) == [] or "pipeline" in _warn({key: 1})[0], key


class TestWiring:
    def _study(self, tmp_path: Path, extra: str) -> str:
        path = tmp_path / "study.yaml"
        path.write_text(yaml.safe_dump(BASE) + extra)
        return str(path)

    def test_run_config_loading_warns_and_still_loads(
            self, tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
        with caplog.at_level(logging.WARNING, logger="rebveal._run"):
            cfg = load_run_config(self._study(
                tmp_path, "pipeline:\n  min_latency_umi: 1\nstar_idx: nope\n"))
        text = caplog.text
        assert "pipeline.min_latency_umi" in text and "star_idx" in text
        assert cfg["samples"][0]["name"] == "S1"

    def test_a_clean_config_loads_quietly(
            self, tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
        with caplog.at_level(logging.WARNING, logger="rebveal._run"):
            load_run_config(self._study(tmp_path, ""))
        assert "config key" not in caplog.text

    def test_the_caller_warns_too(self, tmp_path: Path) -> None:
        """`rebveal call --config` reads the file itself; it has to warn itself.
        It exits on the missing pickle afterwards, which is fine here."""
        cfg = tmp_path / "config.yaml"
        cfg.write_text(f'samples:\n  - name: "S1"\noutput_dir: "{tmp_path}"\n'
                       "pipeline: {min_latency_umi: 1, fdr_t33: 0.05}\n")
        r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg)],
                           capture_output=True, text=True)
        out = r.stdout + r.stderr
        assert "pipeline.min_latency_umi" in out and "pipeline.fdr_t33" in out
