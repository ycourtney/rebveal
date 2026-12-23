"""rEBVeal splice junction classifier.

Public API:
    JunctionClassifier         -- main classifier class
    get_classifier_for_contigs() -- PREFERRED: picks the pattern set matching
                                  the contigs the reads are aligned to
    get_default_classifier()   -- module singleton for NC_007605.1. Prefer
                                  get_classifier_for_contigs(): 22 of 23
                                  patterns differ between the two bundled
                                  references, and V01555.2 is the current
                                  star_RESCUE substrate, not a legacy one.
    SplicePattern              -- pattern dataclass
    JunctionResult             -- per-cell result dataclass
    CoordRange, AnchorSet      -- interval primitives
"""

from .classifier import (JunctionClassifier, get_classifier_for_contigs,
                         get_default_classifier)
from .loaders import load_default_patterns, load_patterns
from .patterns import AnchorSet, CoordRange, Interval, JunctionResult, SplicePattern

__all__ = [
    "AnchorSet",
    "CoordRange",
    "Interval",
    "JunctionClassifier",
    "JunctionResult",
    "SplicePattern",
    "get_classifier_for_contigs",
    "get_default_classifier",
    "load_default_patterns",
    "load_patterns",
]
