"""External panel directory, and what happens when a panel is not installed.

Only the published v1 panel ships with the public package. The v2, v2.2 and
latency16 panels are distributed separately and are found through
`REBVEAL_PANEL_DIR` or `panel_dir:` in a study.yaml.

Every panel written here is SYNTHETIC: made-up names, made-up coordinates and
obviously fake sequences. The `public_only` fixture points the packaged
directory at a copy that holds v1 alone, so these tests behave the same in a
checkout that carries every panel and in one that does not.
"""
from __future__ import annotations

import shutil
import textwrap
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from rebveal import _build_pickle, _enriched, _run, cli
from rebveal._config_keys import config_key_warnings
from rebveal._enriched import (PANEL_DIR_ENV, PanelNotInstalledError,
                               installed_panels, load_panel)

FAKE_SEQ = "ACGTACGTACGTACGTACGT"
NC = "NC_007605.1"
V = "V01555.2"


def _write_panel(path: Path, name: str, reference: str, gene: str = "FAKE1",
                 start: int = 1000, caveat: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = textwrap.dedent(f"""\
        panel: {name}
        reference: {reference}
        amplicons:
          - name: {gene}
            gene: {gene}
            primer_seq: {FAKE_SEQ}
            strand: "+"
            amplicon_start: {start}
            amplicon_end: {start + 320}
            provenance: "synthetic test panel"
        """)
    if caveat:
        body += f"caveats:\n  - \"{caveat}\"\n"
    path.write_text(body)
    return path


@pytest.fixture
def public_only(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A packaged panel directory that holds the published v1 panel alone."""
    real = _enriched._PACKAGE_DIR / "reference" / "primers"
    packaged = tmp_path / "packaged"
    (packaged / "nc007605").mkdir(parents=True)
    shutil.copy(real / "v1.yaml", packaged / "v1.yaml")
    shutil.copy(real / "nc007605" / "v1.yaml", packaged / "nc007605" / "v1.yaml")
    monkeypatch.setattr(_enriched, "_PRIMER_DIR", packaged / "nc007605")
    return packaged


@pytest.fixture
def ext(tmp_path: Path) -> Path:
    d = tmp_path / "my_panels"
    d.mkdir()
    return d


def _study(tmp_path: Path, body: str) -> str:
    path = tmp_path / "study.yaml"
    path.write_text(
        f"gex_absent_ack: true\n{body}"
        f'output_dir: "{tmp_path}/out"\nstar_index: "{tmp_path}/idx"\n'
        f'whitelist: "{tmp_path}/wl.txt"\n'
        f'samples:\n  - {{name: S1, cellranger_dir: "{tmp_path}/S1"}}\n')
    return str(path)


def _assert_is_the_not_installed_message(text: str, panel: str) -> None:
    assert f"'{panel}'" in text
    assert "is not installed" in text
    assert "not distributed with the public rebveal package" in text
    assert "available from the author on request" in text
    assert PANEL_DIR_ENV in text and "panel_dir:" in text
    assert "--panel" in text
    assert "Traceback" not in text


# --------------------------------------------------------------------------- #
# b. the external panel directory
# --------------------------------------------------------------------------- #
class TestExternalPanelDir:
    def test_env_var_finds_a_panel_in_the_nc_layout(self, public_only, ext, monkeypatch):
        _write_panel(ext / "nc007605" / "mypanel.yaml", "mypanel", NC)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        panel = load_panel("mypanel")
        assert (panel.name, panel.reference) == ("mypanel", NC)
        assert load_panel("mypanel", reference=NC) == panel

    def test_env_var_finds_a_panel_in_the_v01555_layout(self, public_only, ext, monkeypatch):
        _write_panel(ext / "mypanel.yaml", "mypanel", V, start=2000)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        panel = load_panel("mypanel", reference=V)
        assert panel.reference == V and panel.amplicons[0].start == 2000

    def test_each_frame_gets_its_own_build(self, public_only, ext, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC, start=1000)
        _write_panel(ext / "v2.yaml", "v2", V, start=5000)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        assert load_panel("v2", reference=NC).amplicons[0].start == 1000
        assert load_panel("v2", reference=V).amplicons[0].start == 5000
        assert installed_panels()["v2"] == [NC, V]

    def test_external_dir_is_searched_before_the_packaged_one(
            self, public_only, ext, monkeypatch):
        assert len(load_panel("v1").amplicons) > 1
        _write_panel(ext / "nc007605" / "v1.yaml", "v1", NC, gene="OVERRIDE")
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        assert [a.gene for a in load_panel("v1").amplicons] == ["OVERRIDE"]

    def test_aliases_resolve_in_the_external_dir(self, public_only, ext, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.2_physical.yaml", "v2.2", NC)
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        assert load_panel("v2.2").name == "v2.2"
        assert load_panel("ebvio").name == "v2"

    def test_a_file_declaring_another_frame_is_not_used(self, public_only, ext, monkeypatch):
        """The directory is a convention; the file's own `reference:` decides."""
        _write_panel(ext / "v2.yaml", "v2", NC)       # NC file in the V01555.2 slot
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        with pytest.raises(FileNotFoundError):
            load_panel("v2", reference=V)

    def test_an_explicit_yaml_path_needs_no_panel_dir(self, public_only, tmp_path):
        path = _write_panel(tmp_path / "anywhere" / "custom.yaml", "custom", NC)
        assert load_panel(str(path)).name == "custom"

    def test_study_yaml_panel_dir_key(self, public_only, ext, tmp_path):
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        cfg = _run.load_run_config(
            _study(tmp_path, f'library_prep: v2\npanel_dir: "{ext}"\n'))
        assert cfg["panel"] == "v2" and cfg["enriched"] is True

    def test_panel_dir_key_wins_over_the_environment(
            self, public_only, ext, tmp_path, monkeypatch):
        elsewhere = tmp_path / "empty"
        elsewhere.mkdir()
        monkeypatch.setenv(PANEL_DIR_ENV, str(elsewhere))
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        _run.load_run_config(_study(tmp_path, f'library_prep: v2\npanel_dir: "{ext}"\n'))
        assert _enriched.external_panel_dir() == ext.resolve()

    def test_panel_dir_is_a_known_config_key(self, ext):
        assert config_key_warnings({"library_prep": "v1", "panel_dir": str(ext)}) == []

    def test_panel_dir_that_is_not_a_directory_is_a_named_error(self, public_only, tmp_path):
        with pytest.raises(ValueError, match="panel_dir"):
            _run.load_run_config(
                _study(tmp_path, 'library_prep: v1\npanel_dir: "/no/such/dir"\n'))

    def test_a_panels_own_caveats_still_surface(self, public_only, ext, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC, caveat="synthetic caveat")
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        with pytest.warns(UserWarning, match="synthetic caveat"):
            load_panel("v2")


# --------------------------------------------------------------------------- #
# c. a panel that is not installed stops the run early, with instructions
# --------------------------------------------------------------------------- #
class TestPanelNotInstalled:
    @pytest.mark.parametrize("name", ["v2", "v2.2", "latency16", "ebvio", "v2.2_physical"])
    def test_load_panel_says_what_to_do(self, public_only, name):
        with pytest.raises(PanelNotInstalledError) as err:
            load_panel(name)
        _assert_is_the_not_installed_message(str(err.value), name)

    def test_load_panel_with_a_frame_says_the_same(self, public_only):
        with pytest.raises(PanelNotInstalledError) as err:
            load_panel("v2.2", reference=NC)
        _assert_is_the_not_installed_message(str(err.value), "v2.2")

    def test_the_alias_target_file_is_named(self, public_only):
        with pytest.raises(PanelNotInstalledError, match=r"v2\.2_physical\.yaml"):
            load_panel("v2.2")

    def test_an_unknown_name_is_not_called_a_missing_private_panel(self, public_only):
        with pytest.raises(FileNotFoundError) as err:
            load_panel("does-not-exist")
        assert not isinstance(err.value, PanelNotInstalledError)
        assert "v1" in str(err.value)

    def test_no_fallback_to_another_frame(self, public_only, ext, monkeypatch):
        """Installed for NC_007605 only: a V01555.2 request is refused, and
        the refusal says where the panel does exist."""
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        with pytest.raises(FileNotFoundError) as err:
            load_panel("v2", reference=V)
        assert not isinstance(err.value, PanelNotInstalledError)
        assert NC in str(err.value)

    @pytest.mark.parametrize("prep", ["v2", "v2.2", "latency16"])
    def test_run_config_load_refuses_the_prep(self, public_only, tmp_path, prep):
        with pytest.raises(ValueError) as err:
            _run.load_run_config(_study(tmp_path, f"library_prep: {prep}\n"))
        text = str(err.value)
        assert f"library_prep: '{prep}'" in text
        _assert_is_the_not_installed_message(text, prep)

    def test_rebveal_run_stops_before_any_work(self, public_only, tmp_path, monkeypatch):
        started = []
        monkeypatch.setattr(_run, "run_pipeline", lambda c, force=False: started.append(c))
        monkeypatch.setattr(_run, "preflight_run_config", lambda c: started.append("preflight"))
        result = CliRunner().invoke(
            cli.main, ["run", "--config", _study(tmp_path, "library_prep: v2.2\n")])
        assert result.exit_code == 1 and not started
        _assert_is_the_not_installed_message(result.output, "v2.2")

    @pytest.mark.parametrize("args,panel", [
        (["--library-prep", "v2.2"], "v2.2"),
        (["--library-prep", "v2"], "v2"),
        (["--library-prep", "latency16"], "latency16"),
        (["--enriched", "--panel", "v2"], "v2"),
        (["--enriched", "--panel", "ebvio"], "ebvio"),
    ])
    def test_build_pickle_stops_before_opening_a_bam(
            self, public_only, tmp_path, monkeypatch, args, panel):
        called = []
        monkeypatch.setattr(_build_pickle, "main", lambda argv: called.append(argv) or 0)
        bam = tmp_path / "s.bam"
        bam.write_text("placeholder")
        result = CliRunner().invoke(
            cli.main, ["build-pickle", "--bam", str(bam), "--sample-id", "S",
                       "--out", str(tmp_path / "o.pkl"), *args])
        assert result.exit_code == 1 and not called
        _assert_is_the_not_installed_message(result.output, panel)

    def test_build_pickle_goes_ahead_once_the_panel_dir_is_set(
            self, public_only, ext, tmp_path, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.2_physical.yaml", "v2.2", NC)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        called = []
        monkeypatch.setattr(_build_pickle, "main", lambda argv: called.append(argv) or 0)
        bam = tmp_path / "s.bam"
        bam.write_text("placeholder")
        result = CliRunner().invoke(
            cli.main, ["build-pickle", "--bam", str(bam), "--sample-id", "S",
                       "--out", str(tmp_path / "o.pkl"), "--library-prep", "v2.2"])
        assert result.exit_code == 0, result.output
        assert called and called[0][-3:] == ["--enriched", "--panel", "v2.2"]

    def test_build_pickle_reads_panel_dir_from_its_config(
            self, public_only, ext, tmp_path, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        conf = tmp_path / "config.yaml"
        conf.write_text(f'panel_dir: "{ext}"\n')
        called = []
        monkeypatch.setattr(_build_pickle, "main", lambda argv: called.append(argv) or 0)
        bam = tmp_path / "s.bam"
        bam.write_text("placeholder")
        result = CliRunner().invoke(
            cli.main, ["build-pickle", "--bam", str(bam), "--sample-id", "S",
                       "--out", str(tmp_path / "o.pkl"), "--config", str(conf),
                       "--library-prep", "v2"])
        assert result.exit_code == 0, result.output
        assert called

    def test_build_step_itself_returns_an_error_code_not_a_traceback(
            self, public_only, tmp_path, caplog):
        """`pipeline.panel` in --config reaches the build step without passing
        the CLI check. It must still end in one message."""
        bam = tmp_path / "ebv_only.bam"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"},
                  "SQ": [{"SN": NC, "LN": 171823}]}
        with pysam.AlignmentFile(str(bam), "wb", header=header):
            pass
        pysam.index(str(bam))
        conf = tmp_path / "config.yaml"
        conf.write_text("pipeline:\n  enriched: true\n  panel: v2\n")
        with caplog.at_level("ERROR"):
            code = _build_pickle.main(["--bam", str(bam), "--sample-id", "S",
                                       "--out", str(tmp_path / "o.pkl"),
                                       "--config", str(conf)])
        assert code == 2
        _assert_is_the_not_installed_message(caplog.text, "v2")
        assert not (tmp_path / "o.pkl").exists()


# --------------------------------------------------------------------------- #
# d. everything that needs no private panel works without them
# --------------------------------------------------------------------------- #
class TestWorksWithoutPrivatePanels:
    @pytest.mark.parametrize("prep,panel", [("none", None), ("v1", "v1"), ("twist", None)])
    def test_out_of_the_box_preps_load(self, public_only, tmp_path, prep, panel):
        cfg = _run.load_run_config(_study(tmp_path, f"library_prep: {prep}\n"))
        assert cfg["panel"] == panel

    def test_v1_loads_in_both_frames(self, public_only):
        assert load_panel("v1").reference == NC
        assert load_panel("v1", reference=V).reference == V

    def test_selftest_passes_and_reports_the_optional_panels(self, public_only):
        result = CliRunner().invoke(cli.main, ["selftest"])
        assert result.exit_code == 0, result.output
        assert "selftest PASSED" in result.output
        assert "[PASS] v1: NC_007605.1 build parses" in result.output
        for name in ("v2", "v2.2_physical", "latency16"):
            assert f"[SKIP] {name}: not installed (optional)" in result.output
        assert "FAIL" not in result.output

    def test_selftest_checks_an_installed_external_panel(self, public_only, ext, monkeypatch):
        _write_panel(ext / "nc007605" / "v2.yaml", "v2", NC)
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        result = CliRunner().invoke(cli.main, ["selftest"])
        assert result.exit_code == 0, result.output
        assert "[PASS] v2: NC_007605.1 build parses" in result.output
        assert str(ext) in result.output

    def test_selftest_fails_on_a_broken_installed_panel(self, public_only, ext, monkeypatch):
        bad = ext / "nc007605" / "v2.yaml"
        bad.parent.mkdir(parents=True)
        bad.write_text(f"panel: v2\nreference: {NC}\namplicons: []\n")
        monkeypatch.setenv(PANEL_DIR_ENV, str(ext))
        result = CliRunner().invoke(cli.main, ["selftest"])
        assert result.exit_code != 0
        assert "[FAIL] v2: NC_007605.1 build parses" in result.output

    @pytest.mark.parametrize("argv", [["--help"], ["run", "--help"],
                                      ["build-pickle", "--help"], ["--version"]])
    def test_help_and_version_work(self, public_only, argv):
        result = CliRunner().invoke(cli.main, argv)
        assert result.exit_code == 0, result.output

    def test_missing_library_prep_message_says_which_preps_need_files(self, tmp_path):
        with pytest.raises(ValueError) as err:
            _run.load_run_config(_study(tmp_path, ""))
        assert "none, v1 and twist work out of the box" in str(err.value)
