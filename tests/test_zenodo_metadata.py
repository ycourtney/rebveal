"""`.zenodo.json` describes the software record Zenodo builds from a release.

It must stay valid JSON and agree with CITATION.cff and pyproject.toml, and it
must not pin a version or a date: Zenodo takes both from the release tag.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent


def _zenodo() -> dict:
    return json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))


def _cff() -> dict:
    return yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))


def test_one_creator_who_agrees_with_the_citation_file() -> None:
    (creator,) = _zenodo()["creators"]
    (author,) = _cff()["authors"]
    assert creator["name"] == f"{author['family-names']}, {author['given-names']}"
    assert creator["affiliation"] == author["affiliation"]
    assert re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]", creator["orcid"])
    assert author["orcid"] == f"https://orcid.org/{creator['orcid']}"


def test_no_version_or_date_is_pinned() -> None:
    meta = _zenodo()
    assert "version" not in meta
    assert "publication_date" not in meta


def test_it_is_a_software_record_with_the_citation_title_and_licence() -> None:
    meta, cff = _zenodo(), _cff()
    assert meta["upload_type"] == "software"
    assert meta["title"] == cff["title"]
    assert meta["license"] == cff["license"]
    assert meta["access_right"] == "open"
    assert "<" not in meta["description"]


def test_keywords_match_pyproject() -> None:
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    line = re.search(r"^keywords\s*=\s*(\[.*\])\s*$", text, re.M).group(1)
    assert _zenodo()["keywords"] == json.loads(line)


def test_the_star_index_is_required_as_a_dataset() -> None:
    from rebveal._fetch_index import ZENODO_RECORD
    related = _zenodo()["related_identifiers"]
    assert {"identifier": f"10.5281/zenodo.{ZENODO_RECORD}", "relation": "requires",
            "resource_type": "dataset"} in related


def test_fetch_index_tells_the_user_how_to_cite_the_index() -> None:
    from rebveal import _fetch_index
    assert _fetch_index.INDEX_CITATION_DOI in _fetch_index.INDEX_CITATION
    assert _fetch_index.INDEX_CITATION_DOI in (ROOT / "README.md").read_text(encoding="utf-8")
