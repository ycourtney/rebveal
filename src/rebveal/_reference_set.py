"""One reference set, resolved from the data, shared by every consumer.

THE RECURRING BUG THIS ENDS
---------------------------
The reference FASTA used to be chosen by FILENAME rather than by the BAM's
contigs. That was fixed once, with the measurement recorded in `_run.py`:
"NC_007605.fna gave 0 motif-strand reads, V01555.2.fna gave 46,195."

The identical defect then turned up in the GTF, one file away. A sweep found it
in three more places -- every packaged reference defaulted to NC_007605 with no
reference to what the reads were aligned to:

    _build_pickle.DEFAULT_GTF              -> ebv_nc007605.gtf
    _splice_scan._PACKAGED_GTF             -> ebv_nc007605.gtf
    _splice_scan._PACKAGED_FASTA           -> NC_007605.fna
    _lowcomplexity_mask.DEFAULT_LOWCOMP..  -> ebv_nc007605_lowcomplexity.bed
    _capture_splice.DEFAULT_CATALOG_PATH   -> ebv_nc007605_splice_catalog.yaml

On a star_RESCUE BAM (V01555.2 + EBV_DEL + V01555_TRJUNC) the only shared contig
with NC_007605 is EBV_DEL. So the annotation, splice coordinates, masked regions
and junction catalog all came from a different genome build, silently, and the
run reported "4 EBV genes discovered" as though that were the answer.

Patching each site in turn is how the bug kept coming back. Here the set is
resolved ONCE from the BAM's contigs and passed round intact, so the components
cannot disagree with each other or with the data. `ReferenceSet` validates its
own internal consistency, so a mixed-build set cannot be constructed at all.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import FrozenSet, Iterable, Optional

logger = logging.getLogger(__name__)

__all__ = ["ReferenceSet", "resolve_reference_set", "BUILDS"]

_REF = Path(__file__).parent / "reference"

#: Packaged builds. Each names the contigs it covers and the files that belong
#: to it. Adding a build here is the ONLY place a new reference is introduced.
BUILDS = {
    "rescue": {
        "contigs": frozenset({"V01555.2", "EBV_DEL", "V01555_TRJUNC"}),
        "gtf": _REF / "rescue" / "ebv_rescue.gtf",
        # ALL THREE contigs, not one. A single FASTA for a 3-contig substrate
        # is a known, measured defect: on one real library it left most reads
        # unresolved (803,884 strand-resolved vs 3,614,995). V01555.2 lives at reference/
        # V01555.2.fna; the two extra contigs under reference/rescue/.
        "fasta": (_REF / "V01555.2.fna",
                  _REF / "rescue" / "EBV_DEL.fa",
                  _REF / "rescue" / "V01555_TRJUNC.fa"),
        # 75 junctions / 15 genes, 75 unique names. REBUILT 2026-08-11 by
        # tools/twist/make_splice_catalog.py from ebv_rescue.gtf with all THREE
        # contig FASTAs, after correcting that GTF's EBNA-LP exon model. A rebuild
        # now reproduces every GTF-derivable entry; only the 7 `lifted_from`
        # long-range EBNA U-exon joins and 1 `snapped` BZLF1 entry are added by
        # hand. Every entry carries `contig` and, inside the 11-copy IR1 array,
        # a `degenerate_group` that consumers must collapse before counting.
        # 1 entry (BZLF1) is snapped onto its motif, bounded to +/-5,
        # strand-constrained, with the shift RECORDED on the entry.
        # The 11 EBNA-LP W2->Y1 entries share `degenerate_group`: all 11 W2
        # exons are sequence-identical, so they are equivalent PLACEMENTS of one
        # junction (6 unique fragments, MAPQ 0, NH 11 in the Raji fixture), not
        # 11 junctions. Collapse on that key before counting.
        # Until this existed `call_splice_certain` had to refuse rescue BAMs,
        # so the splice-certain tier could not run on the current substrate.
        # `V01555_TRJUNC` is not new sequence: it is a verbatim duplicate of
        # V01555.2's two ends, joined at the origin, so a read only tells you
        # something V01555.2 cannot if it CROSSES the join. Verified base-exact
        # against the packaged FASTAs. Declared here rather than hardcoded in the
        # counting code so a third party whose contig merely shares this NAME
        # cannot have their coordinates silently rewritten.
        #   arm entries are (start_0b, end_0b, offset_to_host_0b)
        "duplicate_arms": {
            "contig": "V01555_TRJUNC",
            "host": "V01555.2",
            "fusion_0b": 5881,
            # Checked against the BAM header before any projection happens. A
            # contig that merely SHARES THE NAME is not this contig: the safety
            # fixture uses a 200,000 bp V01555_TRJUNC, and name-matching alone
            # would have rewritten its coordinates into nonsense.
            "length": 7881,
            "arms": ((0, 5881, 166_400), (5881, 7881, -5881)),
        },
        "catalog": _REF / "rescue" / "ebv_rescue_splice_catalog.yaml",
        # md5-verified against the mask the substrate was validated with
        # (a932c86b44d8490200de2b2b6c4a4c24). Masks 8,249 bp of V01555.2 (4.79%)
        # and 2,456 bp of EBV_DEL (20.8%); omitting it leaves those unmasked.
        "lowcomplexity_bed": _REF / "rescue" / "ebv_lowcomplexity_all.bed",
        # Curated splice junctions for STAR's --sjdbFileChrStartEnd. Identical
        # (45 lines, md5 baa0875b) to the junction list the validated
        # realignment template passes. It shipped packaged but unused:
        # rebveal set --alignSJoverhangMin 20 while supplying NO junction list,
        # which is the documented anti-pattern -- raising the overhang without
        # annotated junctions makes you LESS sensitive, not more.
        "junctions": _REF / "rescue" / "ebv_junctions.tab",
    },
    "nc007605": {
        "contigs": frozenset({"NC_007605.1", "NC_007605", "EBV_DEL"}),
        "gtf": _REF / "ebv_nc007605.gtf",
        "fasta": (_REF / "NC_007605.fna",),
        "catalog": _REF / "ebv_nc007605_splice_catalog.yaml",
        "lowcomplexity_bed": _REF / "ebv_nc007605_lowcomplexity.bed",
        "junctions": None,
    },
    "v01555": {
        "contigs": frozenset({"V01555.2"}),
        "gtf": _REF / "ebv_v01555.2.gtf",
        "fasta": (_REF / "V01555.2.fna",),
        "catalog": None,
        "lowcomplexity_bed": None,
        "junctions": None,
    },
}


@dataclass(frozen=True)
class ReferenceSet:
    """Annotation, sequence, catalog and mask from ONE genome build.

    Raises:
        ValueError: If the GTF does not annotate the contigs the set claims.
            A set whose parts disagree is the bug this class exists to prevent,
            so it cannot be constructed.
    """

    build: str
    gtf: Path
    fasta: Optional[tuple]
    catalog: Optional[Path]
    lowcomplexity_bed: Optional[Path]
    contigs: FrozenSet[str]
    junctions: Optional[Path] = None
    #: Geometry of a contig that DUPLICATES part of another (see
    #: BUILDS["rescue"]). None for builds with no such contig, which is what
    #: keeps a third-party reference from having coordinates rewritten.
    duplicate_arms: Optional[dict] = None

    def __post_init__(self) -> None:
        from rebveal._build_pickle import gtf_contigs
        if not Path(self.gtf).exists():
            raise ValueError(f"reference set {self.build!r}: missing GTF {self.gtf}")
        annotated = gtf_contigs(self.gtf)
        if not (annotated & set(self.contigs)):
            raise ValueError(
                f"reference set {self.build!r} is internally inconsistent: its "
                f"GTF annotates {sorted(annotated)} but the set claims contigs "
                f"{sorted(self.contigs)}. A set whose annotation does not cover "
                "its own contigs silently produces partial results.")

    @property
    def provenance(self) -> str:
        """One line for `summary.json`, naming the build and why."""
        return (f"reference build {self.build!r} resolved from BAM contigs "
                f"{sorted(self.contigs)}; gtf={Path(self.gtf).name}")


#: Keys a build spec may declare. `gtf` and `contigs` are required; the rest
#: refine a run and are optional, because a custom strain will usually not have
#: a curated mask, catalog or junction list on day one.
_REQUIRED_BUILD_KEYS = frozenset({"gtf", "contigs"})
_OPTIONAL_BUILD_KEYS = frozenset({"fasta", "catalog", "lowcomplexity_bed",
                                  "junctions", "duplicate_arms", "panel"})


def register_build(name: str, spec: dict, *, overwrite: bool = False) -> None:
    """Register a reference build so the whole pipeline can resolve it.

    Lets a third party use their own strain without editing this package: once
    registered, contig resolution, mask, catalog and panel checks all flow
    through the same paths the packaged builds use.

    Validation is the point. An unvalidated registration reintroduces exactly
    the substrate/annotation mismatch this module exists to prevent, so the spec
    is checked BEFORE it is visible to anything: unknown keys are rejected
    (a typo'd `lowcomplexity_bed` would otherwise silently mean "no mask"),
    declared files must exist, and the GTF must actually annotate the contigs
    the spec claims -- reusing `ReferenceSet.__post_init__` rather than writing
    a second, divergent check.

    Args:
        name: Build name, unique among registered builds.
        spec: Must have ``gtf`` and ``contigs``; may have ``fasta``, ``catalog``,
            ``lowcomplexity_bed``, ``junctions``, ``duplicate_arms``, ``panel``.
        overwrite: Replace an existing build of the same name.

    Raises:
        ValueError: On a name clash, missing or unknown keys, a missing file, or
            a GTF that does not annotate the declared contigs.
    """
    if name in BUILDS and not overwrite:
        raise ValueError(
            f"build {name!r} already registered; pass overwrite=True to replace it")
    keys = set(spec)
    missing = _REQUIRED_BUILD_KEYS - keys
    if missing:
        raise ValueError(f"build {name!r} is missing required key(s): {sorted(missing)}")
    unknown = keys - _REQUIRED_BUILD_KEYS - _OPTIONAL_BUILD_KEYS
    if unknown:
        raise ValueError(
            f"build {name!r} has unknown key(s) {sorted(unknown)}; known keys are "
            f"{sorted(_REQUIRED_BUILD_KEYS | _OPTIONAL_BUILD_KEYS)}. A misspelt key "
            f"would be silently ignored and read as 'not provided'.")
    contigs = frozenset(str(c) for c in spec["contigs"])
    if not contigs:
        raise ValueError(f"build {name!r} declares no contigs")
    for key in ("gtf", "catalog", "lowcomplexity_bed", "junctions"):
        val = spec.get(key)
        if val and not Path(val).exists():
            raise ValueError(f"build {name!r}: {key} does not exist: {val}")

    # Constructing the set validates GTF-vs-contigs consistency and raises if
    # the annotation does not cover what the spec claims.
    ReferenceSet(
        build=name, gtf=Path(spec["gtf"]),
        fasta=tuple(spec["fasta"]) if spec.get("fasta") else None,
        catalog=Path(spec["catalog"]) if spec.get("catalog") else None,
        lowcomplexity_bed=(Path(spec["lowcomplexity_bed"])
                           if spec.get("lowcomplexity_bed") else None),
        contigs=contigs,
        junctions=Path(spec["junctions"]) if spec.get("junctions") else None,
        duplicate_arms=spec.get("duplicate_arms"),
    )
    BUILDS[name] = {
        "gtf": Path(spec["gtf"]),
        "fasta": tuple(Path(f) for f in spec["fasta"]) if spec.get("fasta") else None,
        "catalog": Path(spec["catalog"]) if spec.get("catalog") else None,
        "lowcomplexity_bed": (Path(spec["lowcomplexity_bed"])
                              if spec.get("lowcomplexity_bed") else None),
        "junctions": Path(spec["junctions"]) if spec.get("junctions") else None,
        "contigs": contigs,
        "duplicate_arms": spec.get("duplicate_arms"),
    }
    logger.info("registered reference build %r with contigs %s", name, sorted(contigs))


def resolve_reference_set(contigs: Iterable[str],
                          explicit_gtf: Optional[Path] = None
                          ) -> ReferenceSet:
    """Pick the packaged reference build matching a BAM's contigs.

    Args:
        contigs: Contig names from the BAM header.
        explicit_gtf: A user-supplied GTF, honoured over resolution.

    Returns:
        A :class:`ReferenceSet` whose components all come from one build.

    Raises:
        ValueError: If no packaged build covers any of the contigs. Defaulting
            here is what produced a one-third-annotated run reported as
            complete.
    """
    wanted = {str(c) for c in contigs}
    best, best_n, best_size = None, 0, None
    for name, spec in BUILDS.items():
        n = len(wanted & spec["contigs"])
        size = len(spec["contigs"])
        # Prefer the build covering MOST of the BAM: on a rescue BAM both
        # 'rescue' and 'nc007605' match EBV_DEL, but only rescue covers V01555.2.
        #
        # On a TIE, prefer the build declaring FEWER contigs -- the tighter fit.
        # A BAM carrying only V01555.2 matches the 1-contig 'v01555' build and
        # the 3-contig 'rescue' build equally well, and the tie used to be broken
        # by dict ORDER, silently handing it the rescue set. Resolution that
        # depends on declaration order is the defect this module exists to
        # prevent, and it is why the deletion-bridge build is not registered.
        if n > best_n or (n == best_n and n > 0 and size < best_size):
            best, best_n, best_size = name, n, size

    if (best is None or best_n == 0) and explicit_gtf is not None:
        # A user-supplied GTF defines its own coordinate frame, so derive the
        # contigs from it. This is what lets a reference we have never seen --
        # `chrEBV`, a patient-derived assembly, a strain of your own -- work
        # without editing this file. Previously the raise below fired FIRST and
        # its message advised passing the very argument it was ignoring.
        from rebveal._build_pickle import gtf_contigs
        annotated = gtf_contigs(Path(explicit_gtf))
        covered = frozenset(wanted & annotated) or frozenset(annotated)
        if covered:
            logger.info("custom reference: %d contig(s) from %s",
                        len(covered), Path(explicit_gtf).name)
            return ReferenceSet(
                build="custom", gtf=Path(explicit_gtf), fasta=None, catalog=None,
                lowcomplexity_bed=None, contigs=covered, junctions=None,
                duplicate_arms=None)

    if best is None or best_n == 0:
        raise ValueError(
            f"no packaged reference build covers {sorted(wanted)}. Known: "
            f"{ {k: sorted(v['contigs']) for k, v in BUILDS.items()} }. Pass an "
            "explicit gtf/reference in the config rather than letting a default "
            "annotate part of the genome and report it as the whole.")

    spec = BUILDS[best]
    covered = frozenset(wanted & spec["contigs"])
    logger.info("reference build %r resolved from contigs %s", best, sorted(covered))
    return ReferenceSet(
        build=best,
        gtf=Path(explicit_gtf) if explicit_gtf else spec["gtf"],
        fasta=tuple(f for f in (spec["fasta"] or ()) if f.exists()) or None,
        catalog=spec["catalog"] if spec["catalog"] and spec["catalog"].exists() else None,
        lowcomplexity_bed=(spec["lowcomplexity_bed"]
                           if spec["lowcomplexity_bed"]
                           and spec["lowcomplexity_bed"].exists() else None),
        contigs=covered,
        junctions=(spec.get("junctions")
                   if spec.get("junctions") and spec["junctions"].exists()
                   else None),
        duplicate_arms=spec.get("duplicate_arms"),
    )
