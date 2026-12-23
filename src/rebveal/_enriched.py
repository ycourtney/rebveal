"""EBVseq / primer-enriched support (v1.4).

Admits sub-50bp match reads at BLAST-validated primer-amplicon sites that
also pass a low-complexity guard. Mirrors the SHORT_INTRON_TARGETS idiom in
_splice_scan.py one filter up. See docs/pipeline.md (enriched section).
"""
from __future__ import annotations

import logging
import math
import os
import warnings
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import yaml

logger = logging.getLogger(__name__)

_PACKAGE_DIR = Path(__file__).resolve().parent
#: Canonical reference decision (2026-07-27): NC_007605. Builtin panel names
#: resolve into the nc007605 subdir. The V01555.2 panels sit one level up, at
#: reference/primers/*.yaml, and are reached by name only when the caller
#: passes ``reference="V01555.2"`` (or by explicit path).
_PRIMER_DIR = _PACKAGE_DIR / "reference" / "primers" / "nc007605"

#: `ebvio` is a legacy alias of the v2 panel, not a separate file.
#:
#: `v2.2` -> `v2.2_physical`. An earlier `v2.2` file was derived from the v2.0
#: primer sequences rather than from the oligos physically present in the v2.2
#: pool, which placed several amplicons on the wrong locus (the LMP2A one
#: inside BNRF1) and listed amplicons that were never in the pool.
#: `v2.2_physical` describes the 16 oligos that were synthesised. The
#: superseded file is kept as `v2.2_insilico_v20seq` so older runs stay
#: reproducible, but it must be requested by that explicit name.
_PANEL_ALIASES = {"ebvio": "v2", "v2.2": "v2.2_physical"}

#: Environment variable naming an EXTERNAL panel directory, searched before the
#: packaged one. It mirrors the packaged layout: ``<dir>/<name>.yaml`` holds
#: panels in V01555.2 coordinates, ``<dir>/nc007605/<name>.yaml`` holds panels
#: in NC_007605 coordinates. The study.yaml key ``panel_dir:`` sets the same
#: thing (see :func:`set_panel_dir`).
PANEL_DIR_ENV: str = "REBVEAL_PANEL_DIR"

#: Panels that are not part of the public package. They are distributed
#: separately (available from the author on request) and are found through
#: :data:`PANEL_DIR_ENV` / ``panel_dir:``. A private checkout carries them
#: in-tree, where they resolve exactly like a packaged panel.
SEPARATELY_DISTRIBUTED: Tuple[str, ...] = (
    "v2", "v2.1", "v2.2_physical", "v2.2_insilico_v20seq", "v2.3", "latency16",
)

#: Panels every install carries.
PACKAGED_PANELS: Tuple[str, ...] = ("v1",)

#: Sub-directory of a panel directory that holds each build's panels.
_FRAME_SUBDIR: Dict[str, str] = {
    "NC_007605.1": "nc007605",
    "NC_007605": "nc007605",
    # The V01555.2 panels sit directly under the panel directory.
    "V01555.2": "",
}


class PanelNotInstalledError(FileNotFoundError):
    """A separately distributed primer panel was requested and is not installed."""


def panel_not_installed_message(name: str) -> str:
    """The one message shown when a separately distributed panel is absent."""
    resolved = _PANEL_ALIASES.get(name, name)
    shown = f"'{name}'" if resolved == name else f"'{name}' (file {resolved}.yaml)"
    return (
        f"Primer panel {shown} is not installed. It is not distributed with "
        f"the public rebveal package; it is available from the author on "
        f"request. Once you have the panel files, point rebveal at them in "
        f"one of these ways: set the environment variable "
        f"{PANEL_DIR_ENV}=/path/to/panels, or add `panel_dir: /path/to/panels` "
        f"to your study.yaml (layout: <dir>/<name>.yaml for V01555.2 "
        f"coordinates, <dir>/nc007605/<name>.yaml for NC_007605 coordinates), "
        f"or pass the panel YAML path itself to `rebveal build-pickle --panel`. "
        f"`library_prep: none`, `v1` and `twist` need no extra files."
    )


def set_panel_dir(path: Optional[str]) -> Optional[Path]:
    """Register an external panel directory (the study.yaml ``panel_dir:`` key).

    Exported through :data:`PANEL_DIR_ENV` so stages run as child processes see
    the same directory. A config value therefore takes precedence over a value
    already in the environment.

    Args:
        path: Directory holding panel YAMLs in the packaged layout, or None to
            leave the environment as it is.

    Returns:
        The absolute directory that was registered, or None.

    Raises:
        ValueError: ``path`` is not an existing directory.
    """
    if path is None or str(path).strip() == "":
        return None
    d = Path(os.path.expanduser(str(path))).resolve()
    if not d.is_dir():
        raise ValueError(
            f"panel_dir: {str(path)!r} is not a directory. It must hold panel "
            f"YAMLs laid out as <dir>/<name>.yaml (V01555.2 coordinates) and "
            f"<dir>/nc007605/<name>.yaml (NC_007605 coordinates)."
        )
    os.environ[PANEL_DIR_ENV] = str(d)
    logger.info("external primer-panel directory: %s", d)
    return d


def external_panel_dir() -> Optional[Path]:
    """The external panel directory in effect, or None."""
    raw = os.environ.get(PANEL_DIR_ENV, "").strip()
    return Path(os.path.expanduser(raw)) if raw else None


def _panel_roots() -> List[Path]:
    """Panel directories in search order: external first, then packaged."""
    roots = []
    ext = external_panel_dir()
    if ext is not None:
        roots.append(ext)
    roots.append(_PRIMER_DIR.parent)
    return roots


def _frame_dirs(reference: str) -> List[Path]:
    """Directories searched for a panel built on ``reference``, in order."""
    sub = _FRAME_SUBDIR.get(str(reference))
    if sub is None:
        return []
    dirs = [root / sub if sub else root for root in _panel_roots()]
    # `_PRIMER_DIR` stays the packaged NC_007605 directory (tests and external
    # scripts redirect it); honour that for the NC frame.
    if sub == "nc007605":
        dirs[-1] = _PRIMER_DIR
    return dirs


def installed_panels() -> Dict[str, List[str]]:
    """Panel names found on this install, mapped to the frames they exist in."""
    found: Dict[str, List[str]] = {}
    for frame in ("NC_007605.1", "V01555.2"):
        for d in _frame_dirs(frame):
            if not d.is_dir():
                continue
            for p in sorted(d.glob("*.yaml")):
                frames = found.setdefault(p.stem, [])
                if frame not in frames:
                    frames.append(frame)
    return found


def panel_is_installed(name: str) -> bool:
    """True if panel ``name`` (or its alias target) exists in any frame."""
    return _PANEL_ALIASES.get(name, name) in installed_panels()


def require_panel_installed(name: str) -> None:
    """Raise :class:`PanelNotInstalledError` if a named panel is absent.

    Meant for the start of a run: a missing panel should stop the run before
    any alignment, with instructions, instead of a traceback hours in.
    """
    if not panel_is_installed(name):
        raise PanelNotInstalledError(panel_not_installed_message(name))


#: Seed thresholds (Spec §7). Tune against Gate 3 (chimera negative control).
#: polyC tract entropy ~0.72; CLEAN latency genes >1.0 (see
#: rebveal_ebna2_polyproline_chimera notes). 1.2 sits above the chimera band.
MIN_SHANNON_ENTROPY: float = 1.2
MAX_HOMOPOLYMER_RUN: int = 12


@dataclass(frozen=True)
class Amplicon:
    """A single primer-amplicon interval on the forward strand.

    Attributes:
        name: Primer/amplicon label (e.g. "LMP1").
        gene: GTF gene_id the amplicon is expected to hit.
        primer_seq: Bare genome-binding sequence (handle already stripped).
        strand: "+" or "-" (informational; interval is forward-strand).
        start: 1-based inclusive start on the panel's reference forward
            strand (see ``PrimerPanel.reference``; NC_007605 by default,
            V01555.2 for legacy explicit-path panels).
        end: 1-based inclusive end on the panel's reference forward strand.
        provenance: How this coordinate was derived.
    """
    name: str
    gene: str
    primer_seq: str
    strand: str
    start: int
    end: int
    provenance: str


@dataclass(frozen=True)
class PrimerPanel:
    name: str
    reference: str
    amplicons: Tuple[Amplicon, ...]
    #: Known-but-tolerable problems with this panel (e.g. an oligo that binds
    #: the wrong locus). Emitted as a warning on load; does not block.
    caveats: Tuple[str, ...] = ()


#: Where each build's PACKAGED panels live. Kept for callers that enumerate the
#: known frames; resolution goes through `_frame_dirs`, which also searches the
#: external panel directory.
_PANEL_DIR_FOR_REFERENCE = {
    "NC_007605.1": _PACKAGE_DIR / "reference" / "primers" / "nc007605",
    "NC_007605": _PACKAGE_DIR / "reference" / "primers" / "nc007605",
    # The V01555.2 panels sit directly under primers/ rather than in a
    # subdirectory. Not every panel has a V01555.2 build.
    "V01555.2": _PACKAGE_DIR / "reference" / "primers",
}


def panel_path_for_reference(name: str, reference: str):
    """Path to panel ``name`` built on ``reference``, or None if absent.

    Returns None rather than falling back to another build's file. Silently
    substituting the NC panel for a missing V01555.2 one is precisely the
    defect this exists to prevent -- amplicon windows would land ~12 kb off
    and every count would look plausible.
    """
    resolved = _PANEL_ALIASES.get(name, name)
    for d in _frame_dirs(reference):
        p = d / f"{resolved}.yaml"
        if not p.exists():
            continue
        try:
            with open(p) as fh:
                declared = (yaml.safe_load(fh) or {}).get("reference")
        except (OSError, yaml.YAMLError):
            continue
        # The directory is a convention; the file's own `reference:` is the
        # truth.
        if declared is not None and str(declared) != str(reference):
            continue
        return p
    return None


def load_panel(name_or_path: str, allow_unverified: bool = False,
               reference: Optional[str] = None) -> PrimerPanel:
    """Load a builtin panel by name or a custom panel from a YAML path.

    Args:
        name_or_path: Panel name, an alias, or a path to a panel YAML. A name
            is looked up in the external panel directory first
            (:data:`PANEL_DIR_ENV` / study.yaml ``panel_dir:``), then in the
            packaged one.
        reference: Coordinate frame the reads are on (e.g. ``"V01555.2"`` or
            ``"NC_007605.1"``). When given, a BUILTIN NAME resolves to that
            frame's build of the panel instead of the packaged default, and
            raises if that frame has no build. Leave None to keep the
            historical name -> NC_007605 behaviour.
        allow_unverified: Load a panel marked ``status: unverified`` anyway.
            Off by default: an unverified panel is one whose coordinates are
            known NOT to describe the pool it is named after, so loading it
            silently yields confidently wrong amplicon assignments.

    Raises:
        PanelNotInstalledError: The name is a separately distributed panel
            and its file is in neither panel directory.
        FileNotFoundError: No such builtin name or path.
        ValueError: The panel is marked ``status: unverified`` and
            `allow_unverified` is False.
    """
    resolved = _PANEL_ALIASES.get(name_or_path, name_or_path)
    # Resolve a NAME in the caller's coordinate frame when one is known. The
    # default directory is the NC_007605 one, so without this a V01555.2 BAM
    # asking for "v1" got NC_007605 amplicon windows, most of which land on a
    # different locus with zero base overlap. `build_cohort_pickle` catches
    # the mismatch and raises, so this was never silent, but the run died late
    # for want of a lookup that could have succeeded. Named frames only; a
    # path is taken as-is because the caller has said exactly what they want.
    path = None
    if reference is not None and not Path(name_or_path).exists():
        in_frame = panel_path_for_reference(name_or_path, reference)
        if in_frame is not None:
            path = in_frame
        else:
            have = sorted(
                ref for ref in _FRAME_SUBDIR
                if panel_path_for_reference(name_or_path, ref) is not None
            )
            if not have and resolved in SEPARATELY_DISTRIBUTED:
                raise PanelNotInstalledError(
                    panel_not_installed_message(name_or_path))
            raise FileNotFoundError(
                f"Primer panel '{name_or_path}' has no build in {reference} "
                f"coordinates"
                + (f" (it exists for: {', '.join(have)})." if have else ".")
                + " Amplicon windows from another genome land on the wrong "
                  "loci, so rebveal will not substitute one. Either align to a "
                  "reference this panel exists for, or re-derive the panel "
                  "against your substrate."
            )
    if path is None:
        path = Path(name_or_path)
        for d in _frame_dirs("NC_007605.1"):
            candidate = d / f"{resolved}.yaml"
            if candidate.exists():
                path = candidate
                break
    if not path.is_file():
        if resolved in SEPARATELY_DISTRIBUTED:
            raise PanelNotInstalledError(
                panel_not_installed_message(name_or_path))
        raise FileNotFoundError(
            f"Unknown primer panel '{name_or_path}'. Installed: "
            f"{sorted(installed_panels())} "
            f"(+ aliases {dict(_PANEL_ALIASES)}), or pass a YAML path."
        )
    with open(path) as fh:
        data = yaml.safe_load(fh)

    if data.get("status") == "unverified" and not allow_unverified:
        raise ValueError(
            f"Primer panel '{name_or_path}' is marked UNVERIFIED: its "
            f"coordinates are known not to describe the pool it is named "
            f"after, so amplicon assignment would be confidently wrong. See "
            f"the header of {path.name} for what is mislocated and how to "
            f"rebuild it. Pass allow_unverified=True only to reproduce a "
            f"historical run."
        )

    for caveat in data.get("caveats", ()) or ():
        warnings.warn(
            f"primer panel '{data['panel']}': {caveat}",
            UserWarning,
            stacklevel=2,
        )
    amplicons = tuple(
        Amplicon(
            name=a["name"], gene=a["gene"], primer_seq=a["primer_seq"],
            strand=a.get("strand", "+"), start=int(a["amplicon_start"]),
            end=int(a["amplicon_end"]), provenance=a.get("provenance", ""),
        )
        for a in data["amplicons"]
    )
    return PrimerPanel(name=data["panel"], reference=data["reference"],
                       amplicons=amplicons,
                       caveats=tuple(data.get("caveats", ()) or ()))


def in_amplicon(blocks: Sequence[Tuple[int, int]], panel: PrimerPanel) -> bool:
    """True if any aligned block overlaps any amplicon interval.

    Args:
        blocks: 0-based half-open (block_start, block_end) from pysam
            ``AlignedSegment.get_blocks()``.
        panel: Loaded primer panel.

    Coordinate note: amplicon.start/end are 1-based inclusive on the forward
    strand. The 0-based half-open interval is [start-1, end).
    """
    for b_start, b_end in blocks:
        for amp in panel.amplicons:
            a_start = amp.start - 1   # 1-based inclusive -> 0-based
            a_end = amp.end           # 1-based inclusive -> 0-based half-open
            if a_start < b_end and b_start < a_end:
                return True
    return False


def amplicon_genes(
    blocks: Sequence[Tuple[int, int]], panel: PrimerPanel
) -> List[str]:
    """Gene(s) of every amplicon whose interval overlaps any aligned block.

    For enriched reads the primer defines gene identity: a read that lands in
    the LMP1 primer amplicon IS LMP1, regardless of where the GTF annotates the
    LMP1 exon. This bypasses GTF-exon coordinate mismatches (an amplicon can
    sit far from the GTF exon span of the gene it reports), which otherwise
    cause the exon-overlap assigner to drop or misassign the rescued read and
    zero out the dominant latency markers.

    Args:
        blocks: 0-based half-open (block_start, block_end) from pysam
            ``AlignedSegment.get_blocks()``.
        panel: Loaded primer panel.

    Returns:
        Deduplicated list of amplicon gene names (order-stable); empty if the
        read overlaps no amplicon.
    """
    hits: List[str] = []
    for b_start, b_end in blocks:
        for amp in panel.amplicons:
            a_start = amp.start - 1   # 1-based inclusive -> 0-based
            a_end = amp.end           # 1-based inclusive -> 0-based half-open
            if a_start < b_end and b_start < a_end and amp.gene not in hits:
                hits.append(amp.gene)
    return hits


def _shannon_entropy(seq: str) -> float:
    """Per-base Shannon entropy in bits (max 2.0 over {A,C,G,T})."""
    n = len(seq)
    if n == 0:
        return 0.0
    counts = Counter(seq)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def _max_homopolymer_run(seq: str) -> int:
    if not seq:
        return 0
    best = run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            run += 1
            if run > best:
                best = run
        else:
            run = 1
    return best


def passes_low_complexity(
    read_seq: Optional[str],
    min_entropy: float = MIN_SHANNON_ENTROPY,
    max_run: int = MAX_HOMOPOLYMER_RUN,
) -> bool:
    """Reject low-complexity reads (polyC/polyT/polyA chimera signatures).

    Returns False on empty/None input (fail-closed).
    """
    if not read_seq:
        return False
    if _shannon_entropy(read_seq) < min_entropy:
        return False
    if _max_homopolymer_run(read_seq) > max_run:
        return False
    return True
