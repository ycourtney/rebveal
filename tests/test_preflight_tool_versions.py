"""Preflight reads the STAR and samtools versions, and only ever warns.

Nothing checked the versions before, so an old cluster module ran until
something version-specific broke hours in. The minimums are the documented
ones (STAR 2.7.11b, samtools 1.17).

Two rules. An old or unreadable version is a WARNING, never a preflight
failure: plenty of older builds work, and the user may have no newer one. And
no version text, however odd, may raise; an earlier preflight crashed with a
UnicodeDecodeError on a samtools banner.
"""
from __future__ import annotations

import logging
from typing import Optional

import pytest

from rebveal import _resources as res


class _Proc:
    def __init__(self, stdout: object = "", stderr: object = "", returncode: int = 0) -> None:
        self.stdout, self.stderr, self.returncode = stdout, stderr, returncode


SAMTOOLS_BANNER = (
    "samtools 1.{minor}\nUsing htslib 1.{minor}\nCopyright (C) 2023 Genome Research Ltd.\n"
    "Samtools compilation details:\n    CFLAGS: -g -O2 -ffile-prefix-map=\ufffd=. \n")


@pytest.mark.parametrize("text,expected", [
    ("2.7.11b\n", (2, 7, 11, "b")),
    ("2.7.11b_alpha_2024-02-09\n", (2, 7, 11, "b")),
    ("STAR_2.7.4a\n", (2, 7, 4, "a")),
    ("2.7.10a\n", (2, 7, 10, "a")),
    ("2.7.11\n", (2, 7, 11, "")),
    ("STAR version=2.7.9a\n", (2, 7, 9, "a")),
])
def test_star_versions_parse(text: str, expected: tuple) -> None:
    assert res.tool_version("STAR", text) == expected


@pytest.mark.parametrize("text,expected", [
    ("samtools 1.17\nUsing htslib 1.17\n", (1, 17, 0, "")),
    ("samtools 1.9\n", (1, 9, 0, "")),
    ("samtools 1.19.2\nUsing htslib 1.19.1\n", (1, 19, 2, "")),
    ("samtools 1.21-5-gabc123 (using htslib 1.21)\n", (1, 21, 0, "")),
    ("Version: 1.13 (using htslib 1.13)\n", (1, 13, 0, "")),
])
def test_samtools_versions_parse(text: str, expected: tuple) -> None:
    assert res.tool_version("samtools", text) == expected


@pytest.mark.parametrize("tool,text,warns", [
    ("STAR", "2.7.11b", False), ("STAR", "2.7.11a", True), ("STAR", "2.7.11", True),
    ("STAR", "2.7.10b", True), ("STAR", "2.7.11c", False), ("STAR", "2.8.0a", False),
    ("STAR", "3.0.0", False), ("STAR", "2.7.4a", True),
    ("samtools", "samtools 1.17", False), ("samtools", "samtools 1.16.1", True),
    ("samtools", "samtools 1.9", True), ("samtools", "samtools 1.21", False),
    ("samtools", "samtools 2.0", False),
])
def test_only_versions_below_the_minimum_warn(tool: str, text: str, warns: bool) -> None:
    message = res.tool_version_warning(tool, text)
    assert (message is not None) is warns
    if warns:
        assert tool in message and res.minimum_version_text(tool) in message


@pytest.mark.parametrize("text", [
    "", "\n\n", "garbage", "samtools", "v", "1", "\ufffd\ufffd\x00\x01", "9" * 5000,
    "version unknown (built from git)",
])
@pytest.mark.parametrize("tool", ["STAR", "samtools", "some-other-tool"])
def test_unparseable_text_never_raises(tool: str, text: str) -> None:
    assert res.tool_version(tool, text) is None or isinstance(
        res.tool_version(tool, text), tuple)
    message = res.tool_version_warning(tool, text)
    assert message is None or "could not" in message or tool in message


@pytest.mark.parametrize("stdout", [None, b"samtools 1.9\xff\xfe", 12, object()])
def test_non_text_output_never_raises(stdout: object) -> None:
    assert res.check_tool("samtools", "indexing",
                          runner=lambda *a, **k: _Proc(stdout=stdout)) is None


def _check(tool: str, stdout: str, caplog: pytest.LogCaptureFixture) -> Optional[str]:
    with caplog.at_level(logging.WARNING, logger="rebveal._resources"):
        return res.check_tool(tool, "testing", runner=lambda *a, **k: _Proc(stdout=stdout))


def test_an_old_star_warns_and_does_not_fail(caplog: pytest.LogCaptureFixture) -> None:
    assert _check("STAR", "2.7.9a\n", caplog) is None
    assert "STAR 2.7.9a" in caplog.text and "2.7.11b" in caplog.text


def test_an_old_samtools_warns_and_does_not_fail(caplog: pytest.LogCaptureFixture) -> None:
    assert _check("samtools", SAMTOOLS_BANNER.format(minor=9), caplog) is None
    assert "samtools 1.9" in caplog.text and "1.17" in caplog.text


def test_current_versions_are_quiet(caplog: pytest.LogCaptureFixture) -> None:
    assert _check("STAR", "2.7.11b\n", caplog) is None
    assert _check("samtools", SAMTOOLS_BANNER.format(minor=21), caplog) is None
    assert caplog.text == ""


def test_an_unreadable_version_says_so_without_failing(
        caplog: pytest.LogCaptureFixture) -> None:
    assert _check("STAR", "built from source, no tag\n", caplog) is None
    assert "could not" in caplog.text and "2.7.11b" in caplog.text


def test_the_install_hint_uses_the_same_minimums() -> None:
    assert res.minimum_version_text("STAR") in res._CONDA_SPEC["STAR"]
    assert res.minimum_version_text("samtools") in res._CONDA_SPEC["samtools"]
