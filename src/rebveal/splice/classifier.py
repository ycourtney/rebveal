"""Splice junction classifier.

Loads SplicePattern definitions from YAML and applies them to STAR-reported
junctions to produce per-cell latency classification results.

The classifier replaces the legacy `classify_junction_latency` function in
`_call_internal.py`, with three key improvements:

1. Patterns are data-driven (YAML) rather than hardcoded magic numbers.
2. Anchor-wobble windows replace bounding boxes for canonical splice sites,
   structurally excluding chimera blind spots like the EBNA2 polyproline
   polyC zone (NC_007605 36401-36522; V01555.2 48689-48810).
3. Priority + exclusive semantics prevent double-counting when multiple
   overlapping patterns match the same junction.

Backward compatibility: the `classify_junction_latency` shim in
`_call_internal.py` continues to return a dict with the same keys as before,
plus new flags for newly-detected patterns (ebna1_active, bzlf1_active,
rpms1_active, qp_ebna1_active, bmlf1_active, brlf1_active).
"""

from __future__ import annotations

from .loaders import load_default_patterns, load_patterns
from .patterns import JunctionResult, SplicePattern


class JunctionClassifier:
    """Classify EBV splice junctions using a registered set of SplicePatterns."""

    def __init__(
        self,
        patterns: list[SplicePattern],
        cascade: list[dict],
        reference: str | None = None,
    ) -> None:
        self.patterns = patterns
        self.cascade = cascade
        self.reference = reference

    @classmethod
    def from_yaml(cls, yaml_path: str, reference: str | None = None) -> "JunctionClassifier":
        """Build a classifier from a YAML config path."""
        patterns, cascade = load_patterns(yaml_path)
        return cls(patterns, cascade, reference=reference)

    @classmethod
    def from_reference(cls, reference: str) -> "JunctionClassifier":
        """Build a classifier from a bundled reference name.

        `reference` is REQUIRED. It used to default to "NC_007605.1", which
        silently gave a V01555.2 alignment the wrong pattern set -- 22 of the
        23 patterns differ between the two, so essentially nothing matched and
        the latency flags came back blank rather than wrong-looking. Callers
        that do not know the build should use `get_classifier_for_contigs`.
        """
        patterns, cascade = load_default_patterns(reference)
        return cls(patterns, cascade, reference=reference)

    def classify_junction(
        self,
        donor_pos: int,
        acceptor_pos: int,
        motif: int | None = None,
        result: JunctionResult | None = None,
    ) -> tuple[JunctionResult, bool]:
        """Apply patterns to one junction. Mutates and returns (result, classified).

        Each junction fires AT MOST ONE pattern - the highest-priority match
        (lowest priority number). This is the semantic that prevents double-
        counting between specific anchor patterns and range catch-alls.

        Set `exclusive=False` on a pattern to allow lower-priority patterns to
        also fire on the same junction (rare; useful only for genuinely-
        layered annotations like RPMS1 inside BART, though those are usually
        expressed as multiple flags/counters within a single pattern instead).

        `classified` is True iff at least one pattern matched.
        """
        if result is None:
            result = JunctionResult()
        classified = False
        for pattern in self.patterns:
            if not pattern.matches(donor_pos, acceptor_pos, motif=motif):
                continue
            classified = True
            for flag in pattern.flags_set:
                result.set_flag(flag)
            for counter in pattern.counters:
                result.bump(counter)
            # Default: stop on first match (exclusive=True). Continue only if
            # pattern explicitly opts out via exclusive=False in YAML.
            if pattern.exclusive:
                break
        return result, classified

    def classify_cell(
        self,
        junction_coords_str: str,
        motif_lookup: dict[tuple[int, int], int] | None = None,
    ) -> JunctionResult:
        """Classify all junctions for one cell. Returns a JunctionResult.

        `junction_coords_str` is the pipe-separated 'donor-acceptor|donor-acceptor|...'
        string as stored in the splice scanner CSV.
        `motif_lookup`, if provided, maps (donor, acceptor) -> motif int from
        SJ.out.tab. If absent, motif checks are skipped.
        """
        result = JunctionResult()
        if not junction_coords_str or not junction_coords_str.strip():
            return result

        junctions = []
        for jc in junction_coords_str.split("|"):
            parts = jc.strip().split("-")
            if len(parts) != 2:
                continue
            try:
                d = int(parts[0])
                a = int(parts[1])
            except ValueError:
                continue
            junctions.append((d, a))

        if not junctions:
            return result

        for donor, acceptor in junctions:
            motif = motif_lookup.get((donor, acceptor)) if motif_lookup else None
            _, classified = self.classify_junction(donor, acceptor, motif=motif, result=result)
            if not classified:
                result.bump("n_unclassified")

        result.junction_latency = self._apply_cascade(result)
        return result

    def _apply_cascade(self, result: JunctionResult) -> str:
        """Apply cascade rules in declared order; return first matching label.

        Cascade rule shape (YAML):
            - label: Latency_III
              requires_all:  [ebna2_active]
              requires_any:  [[ebna3b_active, ebna3c_active]]   # at least one sub-list satisfied
              forbids:       [bzlf1_active]                      # none of these can be set
              min_counters:  {n_latency_junctions: 1}            # counter >= value
        """
        for rule in self.cascade:
            if self._rule_matches(rule, result):
                return rule["label"]
        # Fallback: positive lytic / unclassified / no_junctions
        total_junctions = sum(v for k, v in result.counters.items() if k.startswith("n_") and k != "n_unclassified")
        if result.counters.get("n_lytic_junctions", 0) > 0:
            return "lytic_junctions_only"
        if total_junctions > 0:
            return "no_latency_junctions"
        if result.counters.get("n_unclassified", 0) > 0:
            return "no_latency_junctions"
        return "no_junctions"

    def _rule_matches(self, rule: dict, result: JunctionResult) -> bool:
        requires_all = rule.get("requires_all", [])
        for flag in requires_all:
            if not result.get_flag(flag):
                return False

        requires_any = rule.get("requires_any", [])
        for sub in requires_any:
            if not any(result.get_flag(f) for f in sub):
                return False

        forbids = rule.get("forbids", [])
        for flag in forbids:
            if result.get_flag(flag):
                return False

        min_counters = rule.get("min_counters", {})
        for cname, cval in min_counters.items():
            if result.counters.get(cname, 0) < int(cval):
                return False

        return True


_default_classifier: JunctionClassifier | None = None


def get_default_classifier() -> JunctionClassifier:
    """Lazily load the default NC_007605.1 classifier as a module-level singleton.

    The legacy V01555.2 reference remains bundled and selectable via
    ``JunctionClassifier.from_reference("V01555.2")``.
    """
    global _default_classifier
    if _default_classifier is None:
        _default_classifier = JunctionClassifier.from_reference("NC_007605.1")
    return _default_classifier


#: Contig -> bundled pattern reference. V01555.2 is NOT legacy: it is the
#: current star_RESCUE substrate. NC_007605 is the hyb/capture reference.
_CONTIG_TO_REFERENCE = {
    "V01555.2": "V01555.2",
    "EBV_DEL": "V01555.2",
    "V01555_TRJUNC": "V01555.2",
    "NC_007605.1": "NC_007605.1",
    "NC_007605": "NC_007605.1",
}

_classifier_cache: dict = {}


def get_classifier_for_contigs(contigs) -> "JunctionClassifier":
    """Classifier whose patterns match the contigs the reads are aligned to.

    22 of the 23 patterns differ between the two bundled references, so
    choosing by default rather than by data means essentially nothing matches:
    the junction coordinates land in a different genome. This feeds
    `_call_internal.classify_junction_latency` and `_latency_composition`, so a
    wrong reference silently blanks the latency flags and the EBNA1
    corroboration rather than erroring.

    Falls back to the NC_007605 default (with a warning) when no contig is
    recognised, since junction classification is corroboration and should
    degrade rather than abort a run.
    """
    import logging

    for c in contigs or ():
        ref = _CONTIG_TO_REFERENCE.get(str(c))
        if ref is None:
            base = str(c).split(".")[0]
            for k, v in _CONTIG_TO_REFERENCE.items():
                if k.split(".")[0] == base:
                    ref = v
                    break
        if ref is not None:
            if ref not in _classifier_cache:
                _classifier_cache[ref] = JunctionClassifier.from_reference(ref)
            return _classifier_cache[ref]

    logging.getLogger(__name__).warning(
        "no bundled splice-pattern reference matches contigs %s; falling back "
        "to NC_007605.1, whose coordinates will not match a V01555.2 "
        "alignment", sorted({str(c) for c in (contigs or ())})[:6])
    return get_default_classifier()
