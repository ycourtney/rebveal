"""Join per-arm run directories into one two-stream pickle per donor.

Arms are run separately -- `library_prep` is top-level, so one run is one
substrate -- and joined here by donor. This is the step that was a hand-written
script when the two-stream result was first produced; making it a command is
what makes that result reproducible by someone other than its author.

WHAT IT MUST GET RIGHT
----------------------
Both arms come from the same RT reaction (EBVseq primers are spiked at RT), so a
(barcode, UMI) is the SAME physical molecule in both libraries and is written
ONCE. Measured cross-arm overlap is only 0.7%, but those molecules are real and
double-counting them would inflate exactly the cells that matter most.

Every threshold bin the source pickles carry is reproduced. The caller bins
cumulatively by match fraction and selects the MOST PERMISSIVE bin; a pickle
written with only the top bin leaves that lookup empty, which reads downstream
as "0 EBV genes discovered" and returns zero calls for every sample. That
happened, and it looked like a biological result.
"""
from __future__ import annotations

import collections
import json
import logging
import pickle
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from rebveal._pickle_compat import carries_read_support, load_raw
from rebveal._read_support import (SIDECAR_UNIT_KEY, UNIT_ALIGNMENT,
                                   UNIT_FRAGMENT, UNIT_NOT_APPLICABLE,
                                   UNIT_UNKNOWN, has_molecules,
                                   read_support_unit)

logger = logging.getLogger(__name__)

PICKLE_NAME = "rebveal_cell_genes.pkl"


def _strip(bc: str) -> str:
    return str(bc).split("-")[0]


def load_arm(run_dir: Path, sample: str) -> Tuple[Dict, Set[float]]:
    """Read one arm's pickle. Returns `({(bc, umi): {gene: reads}}, thresholds)`."""
    p = Path(run_dir) / sample / PICKLE_NAME
    if not p.exists():
        return {}, set()
    raw = pickle.load(open(p, "rb"))
    thresholds: Set[float] = set()
    for _s, tm in raw.items():
        thresholds.update(tm or {})
    if not thresholds:
        return {}, set()
    # The MOST PERMISSIVE bin, not the strictest. Bins are cumulative by match
    # fraction, so the lowest threshold is the superset and is also what the
    # caller selects. Reading `max()` here returned an EMPTY table for two
    # libraries whose threshold calibration failed, leaving the strict bins bare,
    # and the merge silently reported "eber=0" for the two substantive positives.
    widest = min(thresholds)
    out: Dict[Tuple[str, str], Dict[str, int]] = {}
    for _s, tm in raw.items():
        for bc, gm in (tm.get(widest) or {}).items():
            for gene, umis in gm.items():
                for umi, reads in umis.items():
                    d = out.setdefault((_strip(bc), umi), {})
                    d[gene] = max(d.get(gene, 0), int(reads))
    return out, thresholds


def merge(arms: Mapping[str, Dict], thresholds: Iterable[float],
          sample: str) -> Tuple[Dict, Dict[str, object]]:
    """Deduplicate across arms and shape a caller-ready pickle.

    Args:
        arms: `{arm_name: {(barcode, umi): {gene: reads}}}`.
        thresholds: every bin to write. MUST include the most permissive bin
            the caller will select, or it finds nothing.
        sample: sample key for the pickle's outer dict.

    Returns:
        `(pickle_dict, stats)`. `stats` carries per-arm counts and the
        cross-arm overlap, which must travel with any pooled number.
    """
    seen_arms: Dict[Tuple[str, str], Set[str]] = collections.defaultdict(set)
    genes: Dict[Tuple[str, str], Dict[str, int]] = collections.defaultdict(dict)
    for arm, table in arms.items():
        for key, gm in table.items():
            seen_arms[key].add(arm)
            for g, r in gm.items():
                genes[key][g] = max(genes[key].get(g, 0), int(r))
    body: Dict[str, Dict[str, Dict[str, int]]] = collections.defaultdict(
        lambda: collections.defaultdict(dict))
    for (bc, umi), gm in genes.items():
        for g, r in gm.items():
            body[bc][g][umi] = r
    ths = sorted(set(thresholds))
    if not ths:
        raise ValueError(
            "no threshold bins to write. The caller selects the most permissive "
            "bin; an empty or single-bin pickle reads as '0 EBV genes discovered'.")
    plain = {bc: {g: dict(v) for g, v in gs.items()} for bc, gs in body.items()}
    per_arm = collections.Counter()
    for ks in seen_arms.values():
        for a in ks:
            per_arm[a] += 1
    corroborated = sum(1 for ks in seen_arms.values() if len(ks) > 1)
    total = len(seen_arms)
    stats = {
        "sample": sample,
        "molecules_pooled": total,
        "molecules_by_arm": dict(per_arm),
        "molecules_corroborated": corroborated,
        "overlap_fraction": (corroborated / total) if total else 0.0,
        "barcodes": len(plain),
        "thresholds": ths,
    }
    return {sample: {t: plain for t in ths}}, stats


def arm_read_support_unit(pickle_path: Path) -> str:
    """The read-support unit of one arm's pickle, for carrying into a merge.

    Args:
        pickle_path: The arm's count pickle.

    Returns:
        `not_applicable` for a matrix-built pickle or one with no molecules,
        which hold no read support. Else what the sidecar records:
        `fragment`, `alignment` (a sidecar from before 1.18.0), or `unknown`
        (no sidecar, or a value rebveal does not know).
    """
    raw = load_raw(Path(pickle_path))
    if not has_molecules(raw) or not carries_read_support(Path(pickle_path), raw=raw):
        return UNIT_NOT_APPLICABLE
    unit = read_support_unit(Path(pickle_path))
    return unit if unit in (UNIT_FRAGMENT, UNIT_ALIGNMENT) else UNIT_UNKNOWN


def merged_read_support_unit(by_arm: Mapping[str, str]) -> str:
    """The read-support unit of a merged pickle.

    Arms that hold no read support don't vote. The merged unit is the one
    unit the remaining arms agree on. When they disagree, or any of them is
    `unknown`, the merge is `unknown`: `rebveal call` then treats it like a
    count file with no sidecar.

    Args:
        by_arm: `{arm: arm_read_support_unit(...)}`.
    """
    units = {u for u in by_arm.values() if u != UNIT_NOT_APPLICABLE}
    if not units:
        return UNIT_NOT_APPLICABLE
    if len(units) == 1 and units <= {UNIT_FRAGMENT, UNIT_ALIGNMENT}:
        return next(iter(units))
    return UNIT_UNKNOWN


def _write_merge_sidecar(pickle_path: Path, unit: str, by_arm: Mapping[str, str],
                         sources: Mapping[str, str]) -> None:
    """Record the merged pickle's read-support unit beside it.

    The reference fields of a built pickle (GTF, build) are left out: the
    arms can differ there, and this file must not claim one for all of them.
    """
    record = {"source": "rebveal merge", SIDECAR_UNIT_KEY: unit,
              "read_support_unit_by_arm": dict(by_arm),
              "merged_from": dict(sources)}
    Path(str(pickle_path) + ".reference.json").write_text(
        json.dumps(record, indent=2) + "\n")


def resolve_arm_dir(dirs: Sequence[Path], sample: str, arm: str) -> Optional[Path]:
    """Pick the one run directory in `dirs` that holds `sample` for this arm.

    An arm's samples are routinely split across run directories -- the EBER arm
    here lives in two. Two directories offering the SAME sample is the
    "which run dir is authoritative" trap: they were produced by different
    versions or configs, and silently taking either one is how a stale number
    gets reported as current. Raise instead.
    """
    hits = [d for d in dirs if (Path(d) / sample / PICKLE_NAME).exists()]
    if len(hits) > 1:
        raise ValueError(
            f"{sample} appears in {len(hits)} run directories for arm {arm!r}: "
            + ", ".join(str(h) for h in hits)
            + ". These were produced by different runs; name the one you mean.")
    return Path(hits[0]) if hits else None


def merge_sample(run_dirs: Mapping[str, Sequence[Path]], sample: str,
                 out_dir: Path) -> Dict[str, object]:
    """Merge one sample across arms and write the pickle. Returns stats."""
    arms: Dict[str, Dict] = {}
    thresholds: Set[float] = set()
    sources: Dict[str, str] = {}
    units: Dict[str, str] = {}
    for arm, dirs in run_dirs.items():
        dirs = [dirs] if isinstance(dirs, (str, Path)) else list(dirs)
        d = resolve_arm_dir(dirs, sample, arm)
        if d is None:
            continue
        table, th = load_arm(d, sample)
        if table or th:
            arms[arm] = table
            thresholds |= th
            sources[arm] = str(d)
            units[arm] = arm_read_support_unit(Path(d) / sample / PICKLE_NAME)
    if not arms:
        raise FileNotFoundError(f"{sample}: no arm pickle found in {list(run_dirs.values())}")
    obj, stats = merge(arms, thresholds, sample)
    stats["sources"] = sources
    unit = merged_read_support_unit(units)
    stats["read_support_unit"] = unit
    stats["read_support_unit_by_arm"] = units
    if unit in (UNIT_UNKNOWN, UNIT_ALIGNMENT):
        logger.warning(
            "%s: the merged count file's read-support unit is %s (by arm: %s). "
            "At least 1 arm was counted by rebveal before 1.18.0, has no "
            "sidecar, or disagrees with another. `rebveal call` will stop on "
            "it when a read floor or the eber_candidate tier is in use. "
            "Rebuild those arms with `rebveal run` and merge again.",
            sample, unit, units)
    out = Path(out_dir) / sample
    out.mkdir(parents=True, exist_ok=True)
    with open(out / PICKLE_NAME, "wb") as fh:
        pickle.dump(obj, fh)
    _write_merge_sidecar(out / PICKLE_NAME, unit, units, sources)
    logger.info("%s: pooled %d molecules across %s (overlap %.1f%%) -> %s",
                sample, stats["molecules_pooled"],
                "+".join(sorted(arms)), 100 * stats["overlap_fraction"], out)
    return stats
