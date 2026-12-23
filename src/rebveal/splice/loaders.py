"""YAML loader for SplicePattern definitions and cascade rules."""

from __future__ import annotations

from pathlib import Path

import yaml

from .patterns import AnchorSet, CoordRange, Interval, SplicePattern


def _parse_interval(spec: dict | None) -> Interval | None:
    """Parse a YAML interval spec into a CoordRange or AnchorSet."""
    if spec is None:
        return None
    if "range" in spec:
        lo, hi = spec["range"]
        return CoordRange(int(lo), int(hi))
    if "anchors" in spec:
        positions = tuple(int(p) for p in spec["anchors"])
        tol = int(spec.get("tol", 5))
        return AnchorSet(positions, tol)
    raise ValueError(f"Interval spec must have 'range' or 'anchors' key: {spec}")


def load_patterns(yaml_path: str | Path) -> tuple[list[SplicePattern], list[dict]]:
    """Load splice patterns and cascade rules from a YAML config file.

    Returns:
        (patterns, cascade_rules): sorted list of SplicePattern by priority,
        and a list of cascade rule dicts in declared order.
    """
    yaml_path = Path(yaml_path)
    if not yaml_path.exists():
        raise FileNotFoundError(f"YAML not found: {yaml_path}")

    with open(yaml_path) as f:
        cfg = yaml.safe_load(f)

    if "patterns" not in cfg:
        raise ValueError(f"{yaml_path} missing 'patterns' key")

    patterns: list[SplicePattern] = []
    for spec in cfg["patterns"]:
        required = {"name", "gene"}
        missing = required - spec.keys()
        if missing:
            raise ValueError(f"Pattern missing required keys {missing}: {spec}")

        motif_expected = spec.get("motif_expected")
        if motif_expected is not None:
            motif_expected = tuple(int(m) for m in motif_expected)

        pattern = SplicePattern(
            name=spec["name"],
            gene=spec["gene"],
            strand=spec.get("strand", "."),
            donor=_parse_interval(spec.get("donor")),
            acceptor=_parse_interval(spec.get("acceptor")),
            max_gap=spec.get("max_gap"),
            flags_set=tuple(spec.get("flags_set", [])),
            counters=tuple(spec.get("counters", [])),
            latency_class=spec.get("latency_class", "latency"),
            priority=int(spec.get("priority", 100)),
            exclusive=bool(spec.get("exclusive", True)),
            motif_expected=motif_expected,
            provenance=spec.get("provenance", ""),
            notes=spec.get("notes", ""),
        )
        patterns.append(pattern)

    # Sort by priority (lower = higher priority)
    patterns.sort(key=lambda p: p.priority)

    cascade = cfg.get("cascade", [])
    if not isinstance(cascade, list):
        raise ValueError(f"'cascade' must be a list of rules: got {type(cascade)}")

    return patterns, cascade


def load_default_patterns(reference: str) -> tuple[list[SplicePattern], list[dict]]:
    """Load the bundled reference pattern set."""
    here = Path(__file__).parent
    fname_map = {
        "V01555.2": "v01555_2.yaml",
        "NC_007605.1": "nc_007605.yaml",
    }
    fname = fname_map.get(reference)
    if fname is None:
        raise ValueError(f"No bundled patterns for reference {reference!r}")
    yaml_path = here / "references" / fname
    return load_patterns(yaml_path)
