"""Config mistakes are reported before any alignment, in words a user can act on."""
from __future__ import annotations

import csv
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from rebveal import _run, cli
from tests.test_safety_preflight import _good_cfg


def _write(tmp_path: Path, cfg: dict) -> Path:
    path = tmp_path / "study.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


class TestTwistNeedsAnNc007605Index:
    def _cfg(self, tmp_path: Path, contigs: str) -> dict:
        cfg = _good_cfg(tmp_path)
        cfg["library_prep"] = "twist"
        cfg["gex_absent_ack"] = True
        (Path(cfg["star_index"]) / "chrName.txt").write_text(contigs)
        return cfg

    def test_preflight_names_the_index_and_the_fix(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(_run, "check_tool", lambda tool, why: None)
        monkeypatch.setattr(_run, "check_python_imports", lambda: [])
        path = _write(tmp_path, self._cfg(tmp_path, "chr1\nV01555.2\n"))
        started = []
        monkeypatch.setattr(_run, "run_pipeline",
                            lambda c, force=False: started.append(c))
        result = CliRunner().invoke(cli.main, ["run", "--config", str(path)])
        assert result.exit_code != 0 and not started
        assert "Traceback" not in result.output
        assert "V01555.2" in result.output and "NC_007605" in result.output
        assert "rebveal build-index" in result.output
        assert "Previously measured" not in result.output
        assert "46,195" not in result.output

    def test_a_matching_index_passes(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(_run, "check_tool", lambda tool, why: None)
        monkeypatch.setattr(_run, "check_python_imports", lambda: [])
        cfg = _run.load_run_config(str(_write(
            tmp_path, self._cfg(tmp_path, "chr1\nNC_007605.1\n"))))
        with pytest.warns(UserWarning, match="paired_cellranger_dir"):
            assert _run.preflight_run_config(cfg) == []


class TestEnrichedWithoutGex:
    """Each option the message names has to load."""

    def _enriched(self, tmp_path: Path) -> dict:
        cfg = _good_cfg(tmp_path)
        cfg["library_prep"] = "v1"
        return cfg

    def test_enriched_only_stops_with_the_supported_options(
            self, tmp_path: Path) -> None:
        with pytest.raises(ValueError) as exc:
            _run.load_run_config(str(_write(tmp_path, self._enriched(tmp_path))))
        text = str(exc.value)
        assert "gex_absent_ack: true" in text and "library_prep: none" in text
        assert "paired_cellranger_dir" in text and "rebveal merge" in text

    def test_option_1_enriched_config_with_ack_and_pair_loads(
            self, tmp_path: Path) -> None:
        cfg = self._enriched(tmp_path)
        cfg["gex_absent_ack"] = True
        cfg["samples"][0]["paired_cellranger_dir"] = cfg["samples"][0]["cellranger_dir"]
        loaded = _run.load_run_config(str(_write(tmp_path, cfg)))
        assert loaded["enriched"] is True
        assert loaded["samples"][0]["library"] == "ebvseq"

    def test_option_1_gex_config_loads(self, tmp_path: Path) -> None:
        loaded = _run.load_run_config(str(_write(tmp_path, _good_cfg(tmp_path))))
        assert loaded["samples"][0]["library"] == "gex"

    def test_option_2_ack_alone_loads(self, tmp_path: Path) -> None:
        cfg = self._enriched(tmp_path)
        cfg["gex_absent_ack"] = True
        assert _run.load_run_config(str(_write(tmp_path, cfg)))["enriched"] is True


class TestMetadataMessages:
    def test_messages_name_the_config_key_and_no_internals(
            self, tmp_path: Path) -> None:
        for header, value in (("cell,seurat_clusters", "3"),
                              ("cell,celltype", "cluster_7"),
                              ("cell,celltype", "Monocyte")):
            path = tmp_path / "meta.csv"
            path.write_text(f"{header}\nS1_ACGTACGTACGTACGT-1,{value}\n")
            with pytest.raises(ValueError) as exc:
                _run._validate_user_metadata(str(path))
            text = str(exc.value)
            assert text.startswith("`metadata:` file")
            for internal in ("_call_internal", "all_are_bcells", "ASC", "--metadata"):
                assert internal not in text, internal


def test_scanner_flags_are_filled_from_the_final_metadata(tmp_path: Path) -> None:
    scanner = tmp_path / "splice_scanner.csv"
    fields = ["sample", "barcode", "cell_key", "canonical_spliced",
              "is_known_cell", "is_b_cell"]
    rows = [("S1", "AAAACCCCGGGGTTTT", "S1_AAAACCCCGGGGTTTT", 3, False, False),
            ("S1", "CCCCAAAAGGGGTTTT", "S1_CCCCAAAAGGGGTTTT", 2, False, False),
            ("S1", "GGGGAAAACCCCTTTT", "S1_GGGGAAAACCCCTTTT", 1, False, False)]
    with open(scanner, "w", newline="") as f:
        csv.writer(f).writerows([fields, *rows])
    meta = tmp_path / "rebveal_metadata.csv"
    meta.write_text("cell,is_b_cell\nS1_AAAACCCCGGGGTTTT-1,TRUE\n"
                    "S1_CCCCAAAAGGGGTTTT-1,FALSE\n")
    assert _run._fill_scanner_cell_flags(str(scanner), str(meta), ["S1"]) == 2
    with open(scanner, newline="") as f:
        got = {r["barcode"]: (r["is_known_cell"], r["is_b_cell"], r["canonical_spliced"])
               for r in csv.DictReader(f)}
    assert got == {"AAAACCCCGGGGTTTT": ("True", "True", "3"),
                   "CCCCAAAAGGGGTTTT": ("True", "False", "2"),
                   "GGGGAAAACCCCTTTT": ("False", "False", "1")}


def test_the_floor_report_spells_out_its_assumptions() -> None:
    from rebveal._detection_floor import detection_floor
    report = detection_floor(5000, 0, capture_enriched=False).report
    assert "per 10,000 B cells" in report and "detects 55%" in report
    for shorthand in ("prior x", "sensitivity gap", "10K"):
        assert shorthand not in report
