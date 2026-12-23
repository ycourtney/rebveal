#!/usr/bin/env python3
"""
Splice-certainty caller for hyb-capture (TWIST) EBV data.

Hyb-capture EBV libraries are ambient-artifact-confounded: host reads mismap
onto the EBV genome and non-canonical long-range "junctions" appear as
template-switching chimeras. The one signal host mismapping cannot fabricate
is a read whose splice junction lands, base-for-base, on a *documented* EBV
splice site. This module scans an NC_007605-aligned BAM for exactly those
reads and returns the cells that carry them.

A cell is "splice-certain EBV+" if it has >= 1 read whose N-gap junction
matches a catalog entry (donor within ``tol`` bp AND acceptor within ``tol``
bp). Non-catalog junctions (the long-range chimeras) are ignored by
construction: they never match a catalog coordinate pair.

Coordinate convention (matches ``rebveal._splice_scan``):
  For an ``N`` (skipped region) CIGAR op of length L whose 0-based reference
  start is ``ref_pos``, the intron is the 1-based closed interval
  ``[ref_pos + 1, ref_pos + L]``. So the read junction's donor (1-based first
  intron base) is ``ref_pos + 1`` and its acceptor (1-based last intron base)
  is ``ref_pos + L``. These map directly onto the catalog's ``donor`` /
  ``acceptor`` fields (both 1-based inclusive intron endpoints, with
  ``intron_len == acceptor - donor + 1`` for non-wrapping junctions).

Origin-wrapping junctions (the LMP2A intron 1, donor ~166,459 -> acceptor ~57)
are handled explicitly. A read spanning the replication origin has its two
exon blocks at the extreme ends of the linearized genome: one just after the
acceptor (low coord, ~58) and one just before the donor (high coord,
~166,458). In linear coordinates that read therefore carries a single huge
N-gap running from ~acceptor up to ~donor. We recognize it by matching the
read junction's donor to the catalog *acceptor* and the read junction's
acceptor to the catalog *donor* (both within ``tol``).
"""
from __future__ import annotations

import logging
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional

import pysam
import yaml

# Reuse the barcode-extraction convention from the base splice scanner (CB tag
# preferred, CR fallback) so both callers agree on cell identity.
from rebveal._splice_scan import get_barcode

logger = logging.getLogger(__name__)

_PACKAGE_DIR = Path(__file__).resolve().parent
DEFAULT_CATALOG_PATH = _PACKAGE_DIR / "reference" / "ebv_nc007605_splice_catalog.yaml"

# CIGAR op codes (pysam): 0=M, 2=D, 3=N (skipped region / intron), 7==, 8=X.
_REF_CONSUMING = (0, 2, 3, 7, 8)
_CIGAR_N = 3

# Minimum flanking aligned (M) block on each side of a junction. A canonical
# splice read must have real exon sequence anchoring both sides; this rejects
# junctions dangling off a single tiny anchor.
MIN_M_BP = 20


def load_catalog(catalog_path: Optional[str] = None) -> List[dict]:
    """Load the documented splice-junction catalog.

    Args:
        catalog_path: Path to the YAML catalog. Defaults to the packaged
            ``reference/ebv_nc007605_splice_catalog.yaml``.

    Returns:
        List of catalog entry dicts (each with name/gene/donor/acceptor/
        strand/program and optionally ``origin_wrapping``).

    Raises:
        FileNotFoundError: If the catalog file does not exist.
        ValueError: If the catalog is empty or malformed.
    """
    path = Path(catalog_path) if catalog_path is not None else DEFAULT_CATALOG_PATH
    if not path.exists():
        raise FileNotFoundError(f"splice catalog not found: {path}")
    entries = yaml.safe_load(path.read_text())
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"catalog is empty or malformed: {path}")
    return entries


def iter_read_junctions(read: pysam.AlignedSegment) -> List[Dict[str, int]]:
    """Extract every N-gap splice junction from a read.

    Unlike ``_splice_scan.extract_splice_junctions`` this applies no N-gap
    length filter: catalog junctions span from ~74 bp (LMP2B) to the ~166 kb
    origin-wrap, so length filtering would drop real signal. Specificity comes
    from the catalog match, not from a length threshold.

    Returns:
        List of dicts, one per qualifying N gap, each with 1-based inclusive
        ``donor`` / ``acceptor`` intron endpoints and the flanking M lengths.
    """
    ct = read.cigartuples
    if ct is None:
        return []

    junctions: List[Dict[str, int]] = []
    ref_pos = read.reference_start  # 0-based

    for i, (op, length) in enumerate(ct):
        if op == _CIGAR_N:
            # Flanking aligned (M) blocks.
            left_m = 0
            for j in range(i - 1, -1, -1):
                if ct[j][0] == 0:
                    left_m = ct[j][1]
                    break
            right_m = 0
            for j in range(i + 1, len(ct)):
                if ct[j][0] == 0:
                    right_m = ct[j][1]
                    break
            if left_m >= MIN_M_BP and right_m >= MIN_M_BP:
                junctions.append(
                    {
                        "donor": ref_pos + 1,          # 1-based first intron base
                        "acceptor": ref_pos + length,  # 1-based last intron base
                        "left_m": left_m,
                        "right_m": right_m,
                    }
                )
        if op in _REF_CONSUMING:
            ref_pos += length

    return junctions


def _matches(
    jdonor: int,
    jacceptor: int,
    entry: dict,
    tol: int,
) -> bool:
    """Return True if a read junction matches a catalog entry within ``tol``.

    Non-wrapping entries: donor and acceptor must each fall within ``tol`` bp.
    Origin-wrapping entries: the read's linear junction runs from ~acceptor up
    to ~donor, so we match the read donor to the catalog acceptor and the read
    acceptor to the catalog donor (see module docstring).
    """
    cat_donor = int(entry["donor"])
    cat_acceptor = int(entry["acceptor"])

    if abs(jdonor - cat_donor) <= tol and abs(jacceptor - cat_acceptor) <= tol:
        return True

    if entry.get("origin_wrapping"):
        if abs(jdonor - cat_acceptor) <= tol and abs(jacceptor - cat_donor) <= tol:
            return True

    return False


def _catalog_build(catalog_path: Path) -> Optional[str]:
    """Which packaged build owns this catalog, if any.

    The catalog YAML carries no build marker of its own -- it is a bare list of
    integer coordinates -- so ownership is read from the build registry.
    """
    from rebveal._reference_set import BUILDS
    for name, spec in BUILDS.items():
        cat = spec.get("catalog")
        if cat is not None and Path(cat) == Path(catalog_path):
            return name
    return None


def assert_catalog_matches_bam(bam_path: str, catalog_path: Path) -> None:
    """Refuse a catalog whose coordinates do not index the BAM's genome.

    The catalog is absolute coordinates with no contig field. NC_007605.1 is
    171,823 bp and V01555.2 is 172,281 bp, so the same integer is a different
    locus in each, and there is no rescue catalog to fall back to. A match
    across builds is a coincidence being reported by the SPLICE-CERTAIN tier,
    whose entire claim is that a catalog hit is proof.

    Raises:
        ValueError: If the BAM's contigs resolve to a different build than the
            catalog belongs to.
    """
    from rebveal._reference_set import BUILDS, resolve_reference_set

    cat_build = _catalog_build(catalog_path)
    if cat_build is None:
        return                      # user-supplied catalog; ownership unknown

    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            contigs = list(bam.references)
    except (OSError, ValueError):
        return                      # unreadable BAM fails later, more clearly
    if not contigs:
        return

    try:
        bam_build = resolve_reference_set(contigs).build
    except ValueError:
        return                      # unknown contigs: not our error to raise

    if bam_build != cat_build:
        have = BUILDS.get(cat_build, {}).get("catalog")
        raise ValueError(
            f"splice catalog build mismatch: the BAM's contigs "
            f"{sorted(set(contigs) & set(BUILDS[bam_build]['contigs']))} "
            f"resolve to build {bam_build!r}, but the catalog "
            f"{Path(have).name if have else catalog_path} belongs to build "
            f"{cat_build!r}. The catalog is absolute coordinates with no "
            f"contig field, so applying it across builds matches junctions at "
            f"the wrong loci and reports them as splice-certain. "
            f"BUILDS[{bam_build!r}]['catalog'] is "
            f"{BUILDS[bam_build].get('catalog')!r}. Pass an explicit "
            f"catalog_path for this build, or "
            f"require_matching_build=False to apply it anyway.")


def call_splice_certain(
    bam_path: str,
    catalog_path: Optional[str] = None,
    tol: int = 5,
    supplement_path: Optional[str] = None,
    require_matching_build: bool = True,
) -> Dict[str, List[dict]]:
    """Call splice-certain EBV+ cells from an NC_007605-aligned BAM.

    Scans every read carrying a ``CB`` tag and an ``N`` (skipped region) in its
    CIGAR, extracts each junction, and matches it against the documented splice
    catalog. Read support is aggregated per (cell barcode, catalog junction).

    Args:
        bam_path: Path to the EBV-aligned (NC_007605) BAM.
        catalog_path: Optional catalog YAML path (defaults to packaged catalog).
        tol: Per-endpoint coordinate tolerance in bp (default 5).
        supplement_path: Optional extra catalog YAML merged onto the base. Holds
            the cross-transcript latency junctions the builder cannot emit
            (leader->EBNA2/EBNA3, EBNA1); entries with duplicate ``name`` are
            ignored in favor of the base.
        require_matching_build: Refuse to apply a packaged catalog to a BAM
            from a different genome build (see
            :func:`assert_catalog_matches_bam`). Set ``False`` only to apply it
            deliberately across builds, accepting that matched coordinates
            index a different genome.

    Raises:
        ValueError: If the BAM and the catalog come from different builds and
            ``require_matching_build`` is set.

    Returns:
        Mapping ``cell_barcode -> list of matched-junction dicts``. Each dict
        carries the catalog ``name``, ``gene``, ``program``, ``strand`` and the
        ``reads`` support count (number of reads in that cell whose junction
        matched this catalog entry). Only cells with >= 1 match appear, so
        every key in the result is a splice-certain EBV+ cell.
    """
    if require_matching_build:
        assert_catalog_matches_bam(
            bam_path,
            Path(catalog_path) if catalog_path is not None
            else DEFAULT_CATALOG_PATH)
    catalog = load_catalog(catalog_path)
    if supplement_path is not None:
        base_names = {e["name"] for e in catalog}
        for extra in load_catalog(supplement_path):
            if extra["name"] not in base_names:
                catalog.append(extra)

    # cell -> catalog entry name -> read support count
    support: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    entry_by_name = {e["name"]: e for e in catalog}

    # str() the path: `bam_path + ".bai"` raises TypeError on a PosixPath, so
    # passing a Path -- the natural thing in modern code -- crashed here.
    _bp = str(bam_path)
    if not Path(_bp + ".bai").exists() and not Path(
        _bp.replace(".bam", ".bai")
    ).exists():
        try:
            pysam.index(str(bam_path))
        except (OSError, ValueError) as exc:  # unindexed / unsorted: fetch until()
            logger.warning("could not index %s (%s); scanning unindexed", bam_path, exc)

    n_reads = 0
    n_junction_reads = 0
    n_matched_reads = 0

    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        try:
            read_iter = bam.fetch()
        except ValueError:
            # No index available; walk the whole file instead.
            read_iter = bam.fetch(until_eof=True)

        for read in read_iter:
            n_reads += 1
            if read.cigartuples is None:
                continue
            bc = get_barcode(read)
            if bc is None or bc == "-":
                continue

            junctions = iter_read_junctions(read)
            if not junctions:
                continue
            n_junction_reads += 1

            # A read matching several catalog entries (e.g. shared LMP2A/LMP2B
            # W-repeat coordinates) counts once toward each matched entry, but
            # once toward the "matched read" tally.
            matched_names = set()
            # Entries sharing a `degenerate_group` are equivalent PLACEMENTS of one
            # junction inside the 11-copy IR1 array, not distinct junctions: the W
            # repeats are sequence-identical, so a read crossing W2->Y1 matches all
            # 11 and comes back MAPQ 0 / NH 11. Counting each would inflate that
            # cell's support and its "distinct latency junctions" 11-fold. Filtering
            # on NH would be the WRONG fix -- it would discard the junction entirely,
            # since none of its reads is uniquely placeable. So collapse instead:
            # one deterministic representative per group per read.
            group_rep: Dict[str, str] = {}
            for jn in junctions:
                for entry in catalog:
                    if _matches(jn["donor"], jn["acceptor"], entry, tol):
                        grp = entry.get("degenerate_group")
                        if grp is None:
                            matched_names.add(entry["name"])
                        elif grp not in group_rep:
                            group_rep[grp] = entry["name"]
            matched_names |= set(group_rep.values())
            if matched_names:
                n_matched_reads += 1
                for name in matched_names:
                    support[bc][name] += 1
    finally:
        bam.close()

    logger.info(
        "scanned %d reads: %d with junctions, %d catalog-matched, %d cells called",
        n_reads,
        n_junction_reads,
        n_matched_reads,
        len(support),
    )

    result: Dict[str, List[dict]] = {}
    for bc, name_counts in support.items():
        matches: List[dict] = []
        for name, count in sorted(name_counts.items(), key=lambda kv: (-kv[1], kv[0])):
            entry = entry_by_name[name]
            matches.append(
                {
                    "name": name,
                    "gene": entry.get("gene"),
                    "program": entry.get("program"),
                    "strand": entry.get("strand"),
                    "reads": count,
                }
            )
        result[bc] = matches

    return result
