"""Consumer-side provenance gate for rebveal result sets.

Every rebveal run stamps ``summary.json`` with a ``provenance`` block naming the
package version, the git SHA, the resolved config and a fingerprint of every
input. Nothing downstream ever checked for it, so result sets produced by
different versions -- or by pipelines that were not rebveal at all -- sat side
by side on disk and were read interchangeably. One cohort accumulated four
mutually inconsistent call sets that way.

This module is the check. It has no third-party dependencies so that a script
can gate a result set without importing the whole calling stack.

    from rebveal.provenance import load_summary
    summary = load_summary("results/", min_version="1.14.0")

Set ``allow_unstamped=True`` (or ``REBVEAL_ALLOW_UNSTAMPED=1``) to read a
pre-provenance result. The override forgives a *missing* block; it never
forgives a version below ``min_version``.
"""
from __future__ import annotations

import json
import logging
import os
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple, Union

logger = logging.getLogger(__name__)

__all__ = [
    "ProvenanceError",
    "load_summary",
    "parse_version",
    "require_provenance",
]

SUMMARY_NAME = "summary.json"
ALLOW_ENV = "REBVEAL_ALLOW_UNSTAMPED"

# "1.14.0", "1.14.0.dev9+g5726219", "1.14" -- leading dotted integers only.
_VERSION_RE = re.compile(r"^\s*(\d+(?:\.\d+)*)")

PathLike = Union[str, "os.PathLike[str]", Path]


class ProvenanceError(RuntimeError):
    """A result set could not prove which rebveal version produced it."""


def parse_version(version: str) -> Tuple[int, ...]:
    """Parse a version string into a tuple of ints for ordering.

    String comparison orders ``"1.9.0"`` above ``"1.14.0"``, which is the
    inverse of the truth and exactly the mistake this project already made.
    Always compare parsed tuples.

    Trailing ``.devN``, ``+local`` and similar suffixes are ignored, so
    ``1.14.0.dev9+g5726219`` compares equal to ``1.14.0``. That is deliberate:
    a dev build off a tag is treated as that release for gating purposes.

    Args:
        version: A version string, e.g. "1.14.0" or "1.14.0.dev9+g5726219".

    Returns:
        Tuple of integers, e.g. (1, 14, 0).

    Raises:
        ProvenanceError: If no leading dotted-integer version can be read.
    """
    if not isinstance(version, str):
        raise ProvenanceError(f"version is not a string: {version!r}")
    match = _VERSION_RE.match(version)
    if not match:
        raise ProvenanceError(f"could not parse version {version!r}")
    return tuple(int(part) for part in match.group(1).split("."))


def _override_active(allow_unstamped: bool) -> bool:
    """Whether the unstamped-result override is in effect."""
    if allow_unstamped:
        return True
    return os.environ.get(ALLOW_ENV, "").strip().lower() in {"1", "true", "yes", "on"}


def _resolve_summary_path(results: PathLike) -> Path:
    """Resolve a results directory or a direct summary.json path to a file.

    Args:
        results: Either a run's output directory or the summary.json inside it.

    Returns:
        Path to the summary.json.

    Raises:
        ProvenanceError: If no summary.json exists there.
    """
    path = Path(results)
    if path.is_dir():
        path = path / SUMMARY_NAME
    if not path.is_file():
        raise ProvenanceError(
            f"no {SUMMARY_NAME} at {path}: this is not a rebveal result set. "
            f"If it came from another pipeline, do not read it as one."
        )
    return path


def _read_summary(path: Path) -> Dict[str, Any]:
    """Load a summary.json, converting any read failure into ProvenanceError."""
    try:
        with open(path) as handle:
            summary = json.load(handle)
    except json.JSONDecodeError as exc:
        raise ProvenanceError(f"{path} is not valid JSON: {exc}") from exc
    except OSError as exc:
        raise ProvenanceError(f"could not read {path}: {exc}") from exc
    if not isinstance(summary, dict):
        raise ProvenanceError(f"{path} is not a JSON object")
    return summary


def _check_floor(version: Optional[str], min_version: Optional[str], path: Path) -> None:
    """Raise if `version` is below `min_version`. A missing version fails a floor.

    Raises:
        ProvenanceError: If the floor is set and the result does not meet it.
    """
    if min_version is None:
        return
    floor = parse_version(min_version)
    if version is None:
        raise ProvenanceError(
            f"{path} carries no rebveal version, so it cannot be shown to meet "
            f"the required minimum {min_version}. Re-run the analysis."
        )
    if parse_version(version) < floor:
        raise ProvenanceError(
            f"{path} was produced by rebveal {version}, which is older than the "
            f"required minimum {min_version}. Re-run it before using these calls."
        )


def require_provenance(
    results: PathLike,
    min_version: Optional[str] = None,
    allow_unstamped: bool = False,
) -> Dict[str, Any]:
    """Return the provenance block of a rebveal result set, or refuse to.

    Args:
        results: A run's output directory, or the summary.json inside it.
        min_version: Lowest acceptable rebveal version, e.g. "1.14.0". None
            accepts any stamped version.
        allow_unstamped: Read a result that predates provenance stamping. Also
            settable via the REBVEAL_ALLOW_UNSTAMPED environment variable. This
            forgives a missing block only; a version below `min_version` still
            raises.

    Returns:
        The provenance dict. For an allowed unstamped result, a synthetic block
        with ``rebveal_version=None`` and ``unstamped=True``.

    Raises:
        ProvenanceError: If summary.json is missing, unreadable, unstamped
            without an override, or below `min_version`.
    """
    path = _resolve_summary_path(results)
    summary = _read_summary(path)

    provenance = summary.get("provenance")
    if not isinstance(provenance, dict) or not provenance:
        if not _override_active(allow_unstamped):
            raise ProvenanceError(
                f"{path} has no provenance block, so there is no way to tell "
                f"which version or reference produced it. Re-run it, or pass "
                f"allow_unstamped=True / {ALLOW_ENV}=1 to read it anyway."
            )
        logger.warning(
            "%s has no provenance block; reading it under an explicit override. "
            "These calls cannot be attributed to a rebveal version.", path
        )
        _check_floor(None, min_version, path)
        return {"rebveal_version": None, "unstamped": True, "path": str(path)}

    version = provenance.get("rebveal_version")
    _check_floor(version, min_version, path)
    return provenance


def load_summary(
    results: PathLike,
    min_version: Optional[str] = None,
    allow_unstamped: bool = False,
) -> Dict[str, Any]:
    """Load a rebveal summary.json only if its provenance passes the gate.

    Args:
        results: A run's output directory, or the summary.json inside it.
        min_version: Lowest acceptable rebveal version.
        allow_unstamped: See `require_provenance`.

    Returns:
        The parsed summary.json.

    Raises:
        ProvenanceError: On any gate failure.
    """
    path = _resolve_summary_path(results)
    require_provenance(path, min_version=min_version, allow_unstamped=allow_unstamped)
    return _read_summary(path)
