"""Splice pattern dataclasses for rEBVeal junction classification.

A SplicePattern declares a (donor_interval, acceptor_interval) pair that, when
matched by a STAR-reported junction, sets a set of result flags and increments
a set of counters. Patterns are loaded from YAML and registered with the
classifier.

Intervals use one of two shapes:

- `CoordRange(start, end)`: closed-interval bounding box. Use for diffuse zones
  like W-repeat acceptors or polycistronic-acceptor regions where many splice
  sites cluster across a wide span.
- `AnchorSet(positions, tol)`: union of point-wobble windows. Use for canonical
  splice sites with known coordinates from GTF or LCL SJ.out.tab. Anchor-style
  windows structurally exclude blind-spot regions (e.g. EBNA2 polyproline polyC
  zone, NC_007605 36401-36522 / V01555.2 48689-48810) because they sit between
  anchors rather than inside one bounding box.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal, Union


@dataclass(frozen=True)
class CoordRange:
    """Closed-interval bounding-box coordinate window."""
    start: int
    end: int

    def contains(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def __post_init__(self) -> None:
        if self.start > self.end:
            raise ValueError(f"CoordRange start {self.start} > end {self.end}")


@dataclass(frozen=True)
class AnchorSet:
    """Union of point-wobble windows around known canonical splice positions."""
    positions: tuple[int, ...]
    tol: int = 5

    def contains(self, pos: int) -> bool:
        return any(abs(pos - p) <= self.tol for p in self.positions)

    def __post_init__(self) -> None:
        if self.tol < 0:
            raise ValueError(f"AnchorSet tol must be >= 0, got {self.tol}")
        if not self.positions:
            raise ValueError("AnchorSet must have at least one position")


# Type alias: an interval is either a CoordRange or an AnchorSet
Interval = Union[CoordRange, AnchorSet]


@dataclass(frozen=True)
class SplicePattern:
    """A named splice-junction pattern with attached flags and counters.

    The classifier evaluates each junction (donor_pos, acceptor_pos) against
    every registered pattern in priority order. A match sets the named flags
    and increments the named counters on the result dict. If `exclusive=True`,
    no further patterns are evaluated for that junction after a match.

    Note on strand: variable names `donor`/`acceptor` are positional (smaller
    genomic coordinate / larger genomic coordinate) since STAR always reports
    junctions as (start, end) with start < end regardless of biology strand.
    For minus-strand genes (e.g. BZLF1, BMLF1, RPMS1), the biological donor is
    at the larger coordinate and biological acceptor at the smaller. The
    `strand` field records biological strand for documentation; the membership
    test is strand-agnostic.

    The `motif_expected` field lets the classifier optionally validate against
    STAR's motif column (0=non-canonical, 1=GT-AG, 2=CT-AC, 3=GC-AG, 4=CT-GC,
    5=AT-AC, 6=GT-AT). Forward-strand canonical splices have motif=1;
    reverse-strand canonical splices have motif=2. Patterns with `motif_expected`
    set to a tuple of allowed motifs will reject junctions with the wrong motif
    if motif info is available. None means "do not check".
    """

    name: str
    gene: str
    strand: Literal["+", "-", "."] = "."
    donor: Interval | None = None
    acceptor: Interval | None = None
    max_gap: int | None = None
    flags_set: tuple[str, ...] = ()
    counters: tuple[str, ...] = ()
    latency_class: Literal["latency", "lytic", "bart", "ncrna", "other"] = "latency"
    priority: int = 100
    exclusive: bool = True
    motif_expected: tuple[int, ...] | None = None
    provenance: str = ""
    notes: str = ""

    def matches(self, donor_pos: int, acceptor_pos: int, motif: int | None = None) -> bool:
        """Return True iff this pattern matches the given junction."""
        if self.donor is not None and not self.donor.contains(donor_pos):
            return False
        if self.acceptor is not None and not self.acceptor.contains(acceptor_pos):
            return False
        if self.max_gap is not None and abs(acceptor_pos - donor_pos) > self.max_gap:
            return False
        if self.motif_expected is not None and motif is not None:
            if motif not in self.motif_expected:
                return False
        return True


@dataclass
class JunctionResult:
    """Per-cell aggregated result returned by the classifier.

    Flags and counters are accumulated across all junctions for one cell.
    `junction_latency` is the final mapped label.
    """

    flags: dict[str, bool] = field(default_factory=dict)
    counters: dict[str, int] = field(default_factory=lambda: {
        "n_w_junctions": 0,
        "n_polycistronic": 0,
        "n_latency_junctions": 0,
        "n_lytic_junctions": 0,
        "n_bart_junctions": 0,
        "n_rpms1_junctions": 0,
        "n_unclassified": 0,
    })
    junction_latency: str = "no_junctions"

    def set_flag(self, name: str) -> None:
        self.flags[name] = True

    def get_flag(self, name: str) -> bool:
        return self.flags.get(name, False)

    def bump(self, counter_name: str, amount: int = 1) -> None:
        self.counters[counter_name] = self.counters.get(counter_name, 0) + amount

    def to_dict(self) -> dict:
        """Flatten to the legacy dict format consumed by _call_internal.py."""
        d: dict = {}
        d.update(self.flags)
        d.update(self.counters)
        d["junction_latency"] = self.junction_latency
        return d
