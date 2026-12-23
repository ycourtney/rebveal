#!/usr/bin/env python3
"""Adapt star_RESCUE outputs into the rebveal v2 pickle contract.

Why this exists
---------------
Two independent lineages of EBV calling work exist in this project, and each has exactly
what the other lacks:

* ``rebveal``'s caller holds the statistics: a per-sample
  Poisson GLM on host depth, an ambient gene profile with Laplace smoothing measured from empty
  droplets, deviance decomposed into orthogonal enrichment and composition components, a
  Negative-Binomial simulated null, empirical dispersion calibration by binary search, and
  BH-FDR. Its early versions consumed counts built by re-aligning *unmapped* reads to an
  EBV-only NC_007605 reference, which is unsafe: host reads mismap onto the virus, and the
  GTF of the time placed gene names ~114 kb off.

* ``star_RESCUE`` holds the substrate: combined hg38+EBV with host decoy, corrected GTF,
  ``--soloStrand Reverse``, ``--soloMultiMappers Unique EM``, curated junctions, plus the
  ``EBV_DEL`` and ``V01555_TRJUNC`` contigs, which can carry a large share of a sample's EBV
  molecules. But the caller written against it is a flat >=2-read threshold with no null, no
  ambient model, and therefore no error rate.

This module is the join. It converts star_RESCUE molecule extracts into the pickle rebveal
already knows how to consume, so the good statistics run on the good data.

Contract
--------
rebveal expects ``{sample: {threshold: {barcode: {gene: {umi: read_count}}}}}`` (v2 format,
per-UMI read counts). ``_call_internal.THRESHOLD_OPTIONS`` is ``[0.1, 0.2, 0.3, 0.4]`` (a list
of **floats**), and both the adaptive and the ``--threshold`` paths look the key up with
``pkl[sample].get(t)``. String keys silently resolve to ``{}``, i.e. a cohort-wide zero that
looks exactly like a biological zero. Threshold keys here are therefore floats, always.

Three things this module does that the star_RESCUE shell extract cannot
----------------------------------------------------------------------
1. **Gene assignment.** ``ebv_percell.sh`` emits
   ``sample barcode umi contig pos strand n_reads n_uniq_reads n_distinct_pos``; there is no
   gene column. Falling back to ``contig`` collapses every V01555.2 molecule into one
   pseudo-gene, which makes the composition half of the deviance decomposition meaningless
   (a one-gene profile has no composition). Genes are resolved here from the corrected GTF.

2. **Strand.** RPMS1/A73/BARF0 (the BARTs, ``+``) are exact antisense overlaps of BALF3/4/5
   (``-``) across ~153-161 kb. A position-only lookup labels latency BARTs as lytic BALF and
   inverts the latency call. Assignment is strand-aware, and the alignment strand recorded by
   the extract is converted to a *transcript* strand using the library convention
   (``--soloStrand Reverse`` for star_RESCUE) before it is matched against the GTF.

3. **The >=2-read floor.** At ~99.4% saturation a single-read molecule is UMI error; one
   sample's entire apparent signal was single-read molecules. The floor is applied here because
   ``rebveal._pickle_compat.load_pickle`` collapses ``{umi: read_count}`` with ``len()`` and so
   discards read support entirely. Read support is still written into the pickle (the v2
   contract preserves it); it is simply not visible to that loader.

Coordinate caveat
-----------------
The extract records only the leftmost position of the first read seen for a molecule, so gene
assignment here is position+strand based, not CIGAR-aware. A spliced read whose leftmost block
falls in an intron will be assigned by that leftmost block. For a CIGAR-aware assignment the
BAM has to be read directly (``rebveal._build_pickle.assign_genes_cigar_aware``).
"""
from __future__ import annotations

import argparse
import bisect
import csv
import logging
import pickle
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

logger = logging.getLogger(__name__)

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #

#: Threshold keys the caller iterates. ``_call_internal.THRESHOLD_OPTIONS``.
THRESHOLD_OPTIONS: Tuple[float, ...] = (0.1, 0.2, 0.3, 0.4)

#: Default threshold key. star_RESCUE molecules carry no STAR ``match_frac`` bin, so every
#: bin holds the same molecules (see ``replicate_thresholds``).
DEFAULT_THRESHOLD: float = 0.1

#: Corrected GTF shipped with the package. Resolved relative to the repo so this script works
#: from a checkout without the package installed.
_REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_GTF: Path = _REPO_ROOT / "src" / "rebveal" / "reference" / "rescue" / "ebv_rescue.gtf"

# star_RESCUE GTF names -> the names rebveal's latency model is written against.
# Only one true rename: the W-repeat merge (added so EBNA-LP's NH=11 multimappers survive
# STARsolo's CB/UB assignment) called the merged feature EBNA-LP_locus.
GENE_ALIASES: Dict[str, str] = {
    "EBNA-LP_locus": "EBNA-LP_exon",
}

# Present in star_RESCUE and absent from every legacy caller. Both are load-bearing:
# LMP2A_TRfusion is the definitive circular-episome marker (invisible to SJ.out.tab because the
# acceptor precedes the donor), and EBV_DEL covers the 11,831 bp B95-8 deletion, where most of
# a wild-type strain's EBV mass in that region sits.
RESCUE_ONLY_GENES: frozenset = frozenset({"LMP2A_TRfusion", "EBV_DEL_region"})

# EBER is excluded by default. Not because it is a poor marker -- it is the canonical one -- but
# because in this dataset EBER reads are a bulk amplicon: every one carries EBER1's own first
# 16 bp where the cell barcode belongs, so they were never single-cell.
EBER_GENES: frozenset = frozenset({"EBER1", "EBER2"})

#: EBER window on V01555.2, masked by ``ebv_percell.sh`` as well. Belt and braces: a molecule
#: whose leftmost position lands here is dropped regardless of which gene it resolves to.
EBER_WINDOW: Tuple[str, int, int] = ("V01555.2", 6629, 7128)

#: How the library's read strand relates to the mRNA strand.
#: ``Reverse`` is what star_RESCUE runs (``--soloStrand Reverse``) and is the default here.
STRAND_CONVENTIONS: Tuple[str, ...] = ("Reverse", "Forward", "Unstranded")

#: Minimum reads per molecule. Singletons are UMI error at this saturation.
DEFAULT_MIN_READS: int = 2

_REQUIRED_COLUMNS: Tuple[str, ...] = ("sample", "barcode", "umi", "contig", "pos", "n_reads")


# --------------------------------------------------------------------------- #
# Strand
# --------------------------------------------------------------------------- #


def transcript_strand(align_strand: str, convention: str = "Reverse") -> Optional[str]:
    """Convert an alignment strand into the strand of the mRNA it came from.

    ``ebv_percell.sh`` derives its ``strand`` column from SAM FLAG 0x10, so it is the strand
    the *read* aligned to. STARsolo's ``--soloStrand Reverse`` means the read is antisense to
    the original RNA, so the transcript strand is the flip of the alignment strand.

    Args:
        align_strand: ``"+"`` or ``"-"`` as recorded by the extract.
        convention: One of :data:`STRAND_CONVENTIONS`.

    Returns:
        ``"+"``, ``"-"``, or ``None`` for ``Unstranded`` (meaning: match either strand).

    Raises:
        ValueError: On an unknown convention or an unparseable strand.
    """
    if convention not in STRAND_CONVENTIONS:
        raise ValueError(f"unknown strand convention {convention!r}; expected one of {STRAND_CONVENTIONS}")
    if convention == "Unstranded":
        return None
    if align_strand not in ("+", "-"):
        raise ValueError(f"unparseable alignment strand {align_strand!r}")
    if convention == "Forward":
        return align_strand
    return "-" if align_strand == "+" else "+"


# --------------------------------------------------------------------------- #
# GTF index
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class Exon:
    """One GTF exon, 1-based inclusive, as the GTF states it."""

    start: int
    end: int
    strand: str
    gene: str

    @property
    def span(self) -> int:
        return self.end - self.start + 1


class GeneIndex:
    """Position+strand -> gene lookup over a GTF, keyed by contig.

    Overlapping exons on the same strand are resolved to the **shortest** span, which is the
    most specific annotation (e.g. ``BdRF1`` inside ``BVRF2``). Overlaps on opposite strands
    are never merged; that separation is the whole point (BART vs BALF).
    """

    def __init__(self, per_contig: Dict[str, List[Exon]]) -> None:
        self._starts: Dict[str, List[int]] = {}
        self._exons: Dict[str, List[Exon]] = {}
        self._max_end: Dict[str, int] = {}
        for contig, exons in per_contig.items():
            ordered = sorted(exons, key=lambda e: (e.start, e.end))
            self._exons[contig] = ordered
            self._starts[contig] = [e.start for e in ordered]
            self._max_end[contig] = max((e.end for e in ordered), default=0)

    @property
    def contigs(self) -> Tuple[str, ...]:
        return tuple(sorted(self._exons))

    def genes_at(self, contig: str, pos: int, strand: Optional[str]) -> Tuple[str, ...]:
        """All genes whose exons cover ``pos`` on ``strand`` (``None`` = either strand).

        Returns:
            Gene names ordered shortest-exon-first, then alphabetically. Empty if none.
        """
        exons = self._exons.get(contig)
        if not exons:
            return ()
        # Every exon that could cover pos starts at or before pos.
        hi = bisect.bisect_right(self._starts[contig], pos)
        hits: List[Exon] = []
        for exon in exons[:hi]:
            if exon.end < pos:
                continue
            if strand is not None and exon.strand != strand:
                continue
            hits.append(exon)
        if not hits:
            return ()
        hits.sort(key=lambda e: (e.span, e.gene))
        seen: List[str] = []
        for exon in hits:
            if exon.gene not in seen:
                seen.append(exon.gene)
        return tuple(seen)

    def assign(self, contig: str, pos: int, strand: Optional[str]) -> Optional[str]:
        """The single best gene for ``pos``/``strand``, or ``None`` if intergenic."""
        genes = self.genes_at(contig, pos, strand)
        return genes[0] if genes else None


def load_gene_index(gtf_path: Path) -> GeneIndex:
    """Parse a GTF's ``exon`` features into a :class:`GeneIndex`.

    Args:
        gtf_path: Path to the corrected rescue GTF.

    Returns:
        A queryable index.

    Raises:
        FileNotFoundError: If the GTF is missing.
        ValueError: If the GTF yields no exon features.
    """
    per_contig: Dict[str, List[Exon]] = defaultdict(list)
    try:
        text = gtf_path.read_text()
    except OSError as exc:
        logger.error("cannot read GTF %s: %s", gtf_path, exc)
        raise
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9 or parts[2] != "exon":
            continue
        contig, _src, _feat, start, end, _score, strand, _frame, attrs = parts[:9]
        gene = _attr(attrs, "gene_name") or _attr(attrs, "gene_id")
        if gene is None:
            continue
        try:
            per_contig[contig].append(Exon(int(start), int(end), strand, gene))
        except ValueError:
            logger.warning("skipping GTF line with non-integer coordinates: %s", line[:80])
    if not per_contig:
        raise ValueError(f"no exon features parsed from {gtf_path}")
    return GeneIndex(per_contig)


def _attr(attrs: str, key: str) -> Optional[str]:
    """Pull ``key "value"`` out of a GTF attribute field."""
    token = f'{key} "'
    idx = attrs.find(token)
    if idx < 0:
        return None
    start = idx + len(token)
    end = attrs.find('"', start)
    return attrs[start:end] if end > start else None


# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class AdapterConfig:
    """Immutable configuration for one adaptation run."""

    molecule_dir: Path
    out_pickle: Path
    gtf: Path = DEFAULT_GTF
    threshold_key: float = DEFAULT_THRESHOLD
    replicate_thresholds: bool = True
    strand_convention: str = "Reverse"
    include_eber: bool = False
    include_rescue_contigs: bool = True
    min_reads: int = DEFAULT_MIN_READS
    gene_map: Dict[str, str] = field(default_factory=lambda: dict(GENE_ALIASES))

    def __post_init__(self) -> None:
        if not isinstance(self.threshold_key, float):
            raise TypeError(
                f"threshold_key must be float (the caller does pkl[sample].get({self.threshold_key!r}) "
                f"against THRESHOLD_OPTIONS={list(THRESHOLD_OPTIONS)}); got {type(self.threshold_key).__name__}"
            )
        if self.strand_convention not in STRAND_CONVENTIONS:
            raise ValueError(
                f"strand_convention must be one of {STRAND_CONVENTIONS}; got {self.strand_convention!r}"
            )
        if self.min_reads < 1:
            raise ValueError(f"min_reads must be >= 1; got {self.min_reads}")


# --------------------------------------------------------------------------- #
# Row -> gene
# --------------------------------------------------------------------------- #


def canonical_gene(raw: str, cfg: AdapterConfig) -> Optional[str]:
    """Map a feature name onto rebveal's vocabulary, or ``None`` to drop it."""
    if not raw or raw.startswith("intergenic:"):
        return None
    if raw in EBER_GENES and not cfg.include_eber:
        return None
    if raw in RESCUE_ONLY_GENES and not cfg.include_rescue_contigs:
        return None
    return cfg.gene_map.get(raw, raw)


def gene_for_row(row: Dict[str, str], index: GeneIndex, cfg: AdapterConfig) -> Optional[str]:
    """Resolve one molecule row to a gene name.

    An explicit ``gene`` column wins if the extract ever grows one. Otherwise the gene is
    looked up by (contig, pos, transcript strand). There is deliberately **no contig
    fallback**: labelling a molecule ``V01555.2`` would put every viral molecule in one
    pseudo-gene and silently void the composition test.

    Returns:
        Canonical gene name, or ``None`` if the molecule should be dropped.
    """
    contig = row.get("contig", "")
    if contig == EBER_WINDOW[0] and not cfg.include_eber:
        try:
            pos = int(row["pos"])
        except (KeyError, ValueError):
            pos = -1
        if EBER_WINDOW[1] <= pos <= EBER_WINDOW[2]:
            return None

    explicit = (row.get("gene") or "").strip()
    if explicit:
        return canonical_gene(explicit, cfg)

    try:
        pos = int(row["pos"])
    except (KeyError, ValueError):
        return None
    raw_strand = (row.get("strand") or "").strip()
    if not raw_strand:
        # No strand recorded: fall back to a strand-blind lookup rather than guessing. This is
        # the pre-fix behaviour of ebv_percell.sh and is logged loudly by the caller.
        strand: Optional[str] = None
    else:
        try:
            strand = transcript_strand(raw_strand, cfg.strand_convention)
        except ValueError:
            return None
    gene = index.assign(contig, pos, strand)
    if gene is None:
        return None
    return canonical_gene(gene, cfg)


# --------------------------------------------------------------------------- #
# Load
# --------------------------------------------------------------------------- #

PickleType = Dict[str, Dict[float, Dict[str, Dict[str, Dict[str, int]]]]]


def load_molecules(cfg: AdapterConfig, index: Optional[GeneIndex] = None) -> PickleType:
    """Read ``*_molecules.tsv`` extracts into the rebveal v2 pickle structure.

    Args:
        cfg: Adaptation configuration.
        index: Pre-loaded gene index; loaded from ``cfg.gtf`` when omitted.

    Returns:
        ``{sample: {threshold_float: {barcode: {gene: {umi: read_count}}}}}``.

    Raises:
        FileNotFoundError: If the molecule directory contains no extracts.
        KeyError: If an extract is missing a required column.
    """
    paths = sorted(cfg.molecule_dir.glob("*_molecules.tsv"))
    if not paths:
        raise FileNotFoundError(f"no *_molecules.tsv under {cfg.molecule_dir}")
    if index is None:
        index = load_gene_index(cfg.gtf)

    thresholds: Sequence[float] = THRESHOLD_OPTIONS if cfg.replicate_thresholds else (cfg.threshold_key,)
    pkl: PickleType = {}
    dropped: Dict[str, int] = defaultdict(int)
    all_plus = True
    saw_strand = False

    for path in paths:
        try:
            with path.open(newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                fieldnames = reader.fieldnames or []
                missing = [c for c in _REQUIRED_COLUMNS if c not in fieldnames]
                if missing:
                    raise KeyError(f"{path.name} is missing required column(s): {missing}")
                rows = list(reader)
        except OSError as exc:
            logger.error("cannot read %s: %s", path, exc)
            raise

        for row in rows:
            try:
                reads = int(row["n_reads"])
            except (KeyError, ValueError):
                dropped["unparseable_n_reads"] += 1
                continue
            if reads < cfg.min_reads:
                dropped["below_min_reads"] += 1
                continue
            strand_col = (row.get("strand") or "").strip()
            if strand_col:
                saw_strand = True
                if strand_col != "+":
                    all_plus = False
            gene = gene_for_row(row, index, cfg)
            if gene is None:
                dropped["no_gene"] += 1
                continue
            sample = row["sample"]
            barcode = row["barcode"]
            umi = row["umi"]
            for thresh in thresholds:
                bucket = (
                    pkl.setdefault(sample, {})
                    .setdefault(float(thresh), {})
                    .setdefault(barcode, {})
                    .setdefault(gene, {})
                )
                # Keyed per contig upstream, so the same UMI can legitimately recur at a second
                # locus. Summing is correct; overwriting would silently lose read support.
                bucket[umi] = bucket.get(umi, 0) + reads

    if saw_strand and all_plus:
        logger.warning(
            "every molecule is labelled '+'. This is the ebv_percell.sh `flg` bug "
            "(strand[k]=(and(flg,16)...) with flg unassigned). Re-run the extract with the fix, "
            "or BART molecules will be assigned to the antisense lytic ORFs."
        )
    for reason, n in sorted(dropped.items()):
        logger.info("dropped %d molecules (%s)", n, reason)
    return pkl


def summarise(pkl: PickleType) -> None:
    """Log a per-sample summary so the adaptation is inspectable before it is trusted."""
    logger.info("%-10s %10s %10s %10s %10s", "sample", "barcodes", "molecules", "reads", "genes")
    for sample in sorted(pkl):
        cells = pkl[sample][min(pkl[sample])]
        n_mol = sum(len(u) for g in cells.values() for u in g.values())
        n_reads = sum(sum(u.values()) for g in cells.values() for u in g.values())
        genes = {gene for g in cells.values() for gene in g}
        logger.info("%-10s %10d %10d %10d %10d", sample, len(cells), n_mol, n_reads, len(genes))


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--molecule-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, default=DEFAULT_GTF,
                    help=f"corrected GTF (default: {DEFAULT_GTF})")
    ap.add_argument("--threshold-key", type=float, default=DEFAULT_THRESHOLD,
                    help="float threshold key; the caller looks these up as floats")
    ap.add_argument("--single-threshold", action="store_true",
                    help="write only --threshold-key instead of all of "
                         f"{list(THRESHOLD_OPTIONS)} (star_RESCUE has no match_frac bins, so "
                         "every bin holds the same molecules)")
    ap.add_argument("--strand-convention", choices=list(STRAND_CONVENTIONS), default="Reverse",
                    help="how the read strand relates to the mRNA strand; star_RESCUE runs "
                         "--soloStrand Reverse")
    ap.add_argument("--min-reads", type=int, default=DEFAULT_MIN_READS,
                    help=f"reads per molecule floor (default {DEFAULT_MIN_READS}; singletons "
                         "are UMI error at ~99%% saturation)")
    ap.add_argument("--include-eber", action="store_true",
                    help="EBER is a bulk amplicon in this dataset; off by default")
    ap.add_argument("--no-rescue-contigs", action="store_true",
                    help="drop LMP2A_TRfusion and EBV_DEL_region (not recommended)")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(message)s",
    )

    try:
        cfg = AdapterConfig(
            molecule_dir=args.molecule_dir,
            out_pickle=args.out,
            gtf=args.gtf,
            threshold_key=args.threshold_key,
            replicate_thresholds=not args.single_threshold,
            strand_convention=args.strand_convention,
            include_eber=args.include_eber,
            include_rescue_contigs=not args.no_rescue_contigs,
            min_reads=args.min_reads,
        )
        pkl = load_molecules(cfg)
    except (FileNotFoundError, OSError, KeyError, ValueError, TypeError) as exc:
        logger.error("adaptation failed: %s", exc)
        return 1

    summarise(pkl)
    cfg.out_pickle.parent.mkdir(parents=True, exist_ok=True)
    with cfg.out_pickle.open("wb") as fh:
        pickle.dump(pkl, fh, protocol=4)
    logger.info("wrote %s", cfg.out_pickle)
    return 0


if __name__ == "__main__":
    sys.exit(main())
