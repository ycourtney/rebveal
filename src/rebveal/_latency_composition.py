"""Per-cell latency-program composition scoring -- rebveal's sensitivity tier.

This module implements the rescue tier for sparse rare-infection cohorts where
rebveal's T3 Poisson deviance decomposition is under-powered. T3 requires
composition evidence across multiple latency genes, which is unachievable when
a real infected cell has only 3-9 EBV UMIs spread across 9-11 latency genes.

The composition scoring rule is a coarser but more sensitive discriminator:

    HIGH_latency_coherent
        ≥2 distinct CLEAN latency genes present (EBNA2 / EBNA1 excluded from
        the count -- see polyproline chimera memo) AND ≥3 total EBV UMIs.

    MEDIUM_latency_single
        ≥1 distinct CLEAN latency gene present AND ≥3 total EBV UMIs.
        Intended to be baseline-corrected against non-B cells per sample
        before treating as real. A lone-EBNA1 cell (MARGINAL gene, no CLEAN
        gene present) additionally requires corroboration -- an out-of-GAr
        splice/anchor, a second CLEAN gene, or supra-ambient abundance -- see
        Task 3.1 / score_cell for the gate (EBNA1's Gly-Ala repeat is
        borderline low-complexity and a raw UMI hit there cannot be cleanly
        separated from chimeric noise on its own).

CLEAN / MARGINAL / CHIMERA-PRONE classifications come from the full-panel
low-complexity scan (entropy + homopolymer + trinucleotide repeats). The only
CHIMERA-PRONE gene on the panel is BYRF1_EBNA2 (polyproline tract → polyC DNA → magnet for polyA/T
chimeric alignments under permissive STAR filters). EBNA1 is MARGINAL (Gly-Ala
repeat domain). The other 12 canonical detection genes are structurally clean.

This tier DOES NOT replace T3. It complements T3 -- run T3 for high-confidence
composition calls on cohorts with per-cell UMI counts above ~20 (LCL, BL cell
lines, EBV+ tumors) and run this module for rare-infection PBMC cohorts where
the per-cell count is 3-9 and T3 has no power.

Usage as a library::

    from rebveal._latency_composition import score_cohort, load_metadata
    meta = load_metadata(metadata_csv, barcode_prefix="{sample}_{sample}_{bc}-1")
    result = score_cohort(pickle_path, meta, threshold=0.1)
    # result.high_confidence_cells: list of CellCall
    # result.medium_confidence_cells: list of CellCall
    # result.per_sample_stats: {sample: SampleStats}

Usage as a CLI::

    python -m rebveal._latency_composition \\
        --pickle /path/to/cohort.pkl \\
        --metadata /path/to/metadata.csv \\
        --metadata-format generic \\
        --sample-prefix-in-barcode \\
        --out-dir /path/to/out/

The CLI writes two CSVs:
    latency_composition_high.csv
    latency_composition_medium.csv
and a per-sample TSV summary. The baseline correction is computed per-sample,
with an optional --pooled-baseline flag for cohorts where per-sample non-B
denominators are too small for stable correction.
"""
from __future__ import annotations

import argparse
import csv
import logging
import json
import pickle
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Set, Tuple

from rebveal.splice import get_classifier_for_contigs, get_default_classifier

logger = logging.getLogger(__name__)

#: Contigs of the substrate under analysis, set by the caller before the
#: latency-composition tier runs. Empty means "unknown", which falls back to the
#: NC_007605 patterns -- correct for the hyb path, wrong for star_RESCUE, hence
#: the warning `get_classifier_for_contigs` emits.
SUBSTRATE_CONTIGS: List[str] = []


def _classifier():
    """Classifier matching the substrate, resolved lazily.

    Deliberately NOT a module-level singleton: binding it at import time is how
    the NC_007605 default became universal, and this module is imported long
    before anything knows which genome the reads are on.
    """
    return (get_classifier_for_contigs(SUBSTRATE_CONTIGS)
            if SUBSTRATE_CONTIGS else get_default_classifier())

# --------------------------------------------------------------------------- #
# Gene panels
# --------------------------------------------------------------------------- #

#: EBV latency genes where per-cell composition is a reliable discriminator.
#: These are the CLEAN genes from the full low-complexity scan -- high Shannon
#: entropy, no long homopolymers, no long trinucleotide repeats. Hits on these
#: genes are unlikely to be chimeric alignment artifacts from host reads with
#: low-complexity content.
CLEAN_LATENCY_GENES: FrozenSet[str] = frozenset([
    "EBER1", "EBER2",
    "BART",
    "EBNA-LP", "EBNA-LP_exon", "EBNA-LP_locus",
    "EBNA3A", "EBNA3B", "EBNA3C",
    "LMP1", "LMP2A", "LMP2B", "LMP2_TRfusion",
])

#: CHIMERA-PRONE latency gene -- polyproline tract in transactivation domain
#: encoded as polyC DNA (Shannon entropy 0.72 over 50 bp windows). The
#: `max_M >= 50` builder filter catches most of these but BYRF1_EBNA2-only
#: cells cannot be cleanly separated from residual chimeric reads. Counted
#: toward total UMI (for threshold) but NOT toward the discriminator score.
CHIMERA_PRONE_LATENCY: FrozenSet[str] = frozenset([
    "BYRF1_EBNA2", "EBNA2",
])

#: MARGINAL latency gene -- Gly-Ala repeat in EBNA1 (entropy 1.22, borderline).
#: Counted toward total UMI. For future versions, can be reweighted downward.
MARGINAL_LATENCY: FrozenSet[str] = frozenset(["EBNA1"])

#: Canonical lytic program (immediate early + early). Not required for a call
#: but useful for annotating the latency program label.
LYTIC_GENES: FrozenSet[str] = frozenset([
    "BZLF1", "BRLF1",                        # immediate-early switch
    "BMLF1", "BMRF1",                        # early
    "BALF2", "BALF5",                        # early: ssDNA-binding, DNA polymerase
    "BHLF1", "BSLF1", "BBLF2_BBLF3",         # early: replication / helicase-primase
    "BALF3", "BVRF1",                        # late: terminase, capsid
    "LF1", "LF2", "LF3",                     # lytic, in and around the B95-8 deletion
    "BHRF1", "BALF4", "BCRF1",
])

#: Genes the REACTIVATING CELL ITSELF transcribes: immediate-early switch and
#: early replication. One of these is enough to call a cell lytic, because a
#: cell does not transcribe the switch unless it is entering the cycle.
#:
#: Late/structural genes are different: they are what LEAKS OUT of a cell that
#: already burst, so a single late molecule in a neighbouring droplet is weak
#: evidence about that droplet. `has_lytic` used to fire on ANY member of the
#: combined ~50-gene lytic panel, which at LCL/Raji depth meant nearly every
#: infected cell carried at least one -- so latency III lines came back
#: `Mixed_latent_lytic` in their thousands (LCL1: 4,008 Mixed vs 908
#: Latency_III on a line that is latency III by construction). Late genes now
#: need MIN_LATE_LYTIC_GENES distinct members before they outweigh a coherent
#: latency programme.
LYTIC_SWITCH_GENES: FrozenSet[str] = frozenset([
    "BZLF1", "BRLF1",                                   # immediate-early
    "BMLF1", "BMRF1", "BHLF1", "BSLF1", "BBLF2_BBLF3",  # early
    "BALF2", "BALF5",                                   # early replication
    "BHRF1",
])

#: Distinct late/structural genes required before they alone call a cell lytic.
MIN_LATE_LYTIC_GENES: int = 2

#: Minimum lytic UMI, and fold-excess over ambient, before a cell is called
#: lytic when an ambient profile IS available. Both must hold, so neither a
#: single stray molecule nor a large cell's proportionate share can trigger it.
#:
#: Measured on an LCL GEX library, where ambient (60,575 true empty droplets, median
#: 211 total UMI vs 6,309 in cells) puts BMRF1 at 1.14% of ambient EBV:
#:   typical latent cell    1 BMRF1 of  38 EBV UMI, expected 0.43 -> not lytic
#:   reactivating cell     72 BMRF1 of 720 EBV UMI, expected 8.2  -> lytic
#: Ground truth in that library: the top 1% of cells hold 90.8% of all BMRF1,
#: the median cell holds ZERO, and only 48 cells (0.2%) exceed 10% BMRF1 -- a
#: spontaneous lytic fraction an LCL should show. Presence/absence called 5,894.
MIN_LYTIC_UMI_OVER_AMBIENT: int = 3
MIN_LYTIC_FOLD_OVER_AMBIENT: float = 3.0


def estimate_ambient_profile(solo_dir, called_barcodes, ebv_genes,
                             max_empty_umi: int = 1000) -> Dict[str, float]:
    """Per-gene EBV composition of the ambient soup, from EMPTY DROPLETS.

    Every library carries its own ambient measurement for free: the raw matrix
    holds millions of barcodes never called as cells, and the EBV in them is by
    definition free-floating RNA. Measured on an LCL GEX library: 128,474 EBV
    molecules across 60,575 EBV-bearing empties, median total UMI 211 against
    6,309 in called cells -- a 30x gap, so these are genuine empties rather than
    near-threshold cells that missed the cut.

    Args:
        solo_dir: STARsolo feature directory containing `raw/`.
        called_barcodes: Barcodes called as cells; everything else is ambient.
        ebv_genes: Gene names to keep, from the GTF actually in use.
        max_empty_umi: Skip barcodes above this total UMI -- they are more
            likely uncalled cells than soup, and would import real per-cell
            expression into the background.

    Returns:
        ``{gene: fraction_of_ambient_EBV}``, or {} when no raw matrix exists.
        Callers must fall back rather than assume a clean background.
    """
    import gzip

    raw = Path(solo_dir) / "raw"
    mtx = raw / "matrix.mtx"
    if not mtx.exists() and (raw / "matrix.mtx.gz").exists():
        mtx = raw / "matrix.mtx.gz"
    if not mtx.exists():
        logger.warning("no raw matrix under %s; cannot estimate ambient", raw)
        return {}

    def _rows(name):
        for suffix in ("", ".gz"):
            q = raw / (name + suffix)
            if q.exists():
                op = gzip.open if suffix else open
                with op(q, "rt") as fh:
                    return [l.rstrip("\n") for l in fh]
        return []

    feats = [l.split("\t")[0] for l in _rows("features.tsv")]
    bcs = [l.split("-")[0] for l in _rows("barcodes.tsv")]
    if not feats or not bcs:
        return {}
    keep = {i + 1: g for i, g in enumerate(feats) if g in set(ebv_genes)}
    called = {b.split("-")[0] for b in called_barcodes}
    totals = defaultdict(int)
    ebv = defaultdict(lambda: defaultdict(int))
    opener = gzip.open if str(mtx).endswith(".gz") else open
    with opener(mtx, "rt") as fh:
        for _ in range(3):
            fh.readline()
        for line in fh:
            r, c, v = (int(x) for x in line.split())
            totals[c] += v
            if r in keep:
                ebv[c][keep[r]] += v
    amb = defaultdict(int)
    for c, genes in ebv.items():
        if bcs[c - 1] in called or totals[c] > max_empty_umi:
            continue
        for g, v in genes.items():
            amb[g] += v
    total = sum(amb.values())
    if not total:
        logger.warning("no EBV molecules in empty droplets under %s", raw)
        return {}
    logger.info("ambient profile: %d EBV molecules from empty droplets", total)
    return {g: v / total for g, v in amb.items()}


def lytic_exceeds_ambient(gene_umi, ambient_profile) -> bool:
    """True when a cell makes MORE lytic RNA than its ambient share predicts.

    Every droplet inherits free RNA from cells that lysed in processing, so in
    an EBV-rich library presence of a lytic transcript says nothing -- the
    median LCL1 cell has zero BMRF1 while 25% were being called lytic off other
    single ambient molecules. What distinguishes a reactivating cell is EXCESS:
    it transcribes the lytic programme itself instead of inheriting debris.

    Scaling with the cell's own EBV load also handles depth for free: one
    molecule is nothing in a 700-UMI cell and a lot in a 5-UMI one.

    Args:
        gene_umi: ``{gene: umi}`` for one cell.
        ambient_profile: ``{gene: fraction_of_ambient_EBV}``, from empty
            droplets in the SAME library. Falsy disables the test.

    Returns:
        False when no profile is given -- the caller must then fall back to the
        presence-based rule rather than silently calling nothing lytic.
    """
    if not ambient_profile:
        return False
    # SWITCH genes only, not the whole lytic panel. Ambient in an EBV-rich
    # library is itself heavily lytic -- on LCL1 the late/structural genes alone
    # are tens of percent of ambient EBV (BLLF1 3.94%, BHRF1 3.43%, ...), so
    # requiring a 3x excess over the full panel is arithmetically unreachable: a
    # cell would need more lytic UMI than it has UMI. The switch genes are both
    # the biologically right question (is THIS cell reactivating?) and a small
    # ambient share (~2.2% on LCL1), which makes an excess measurable.
    total = sum(gene_umi.values())
    observed = sum(v for g, v in gene_umi.items() if g in LYTIC_SWITCH_GENES)
    expected = total * sum(ambient_profile.get(g, 0.0) for g in LYTIC_SWITCH_GENES)
    return (observed >= MIN_LYTIC_UMI_OVER_AMBIENT
            and observed >= MIN_LYTIC_FOLD_OVER_AMBIENT * max(expected, 1e-9))

#: Features that establish EBV IS PRESENT but cannot support a PROGRAMME call.
#: They still count toward a cell's total UMI -- the cell stays visible and
#: reportable -- but they may not make it look latent or lytic.
#:
#: `EBV_DEL_region` spans all 11,831 bp of the EBV_DEL contig as one pseudo-gene,
#: so a read anywhere on it acquires a "gene". On one primary-cell library it
#: contributed more molecules to the evidence of called cells than every real
#: latency gene except BART, and cells were being called Latency_0_I on three singleton UMIs
#: of which one was this. `BWRF1` is an intronless ORF lying INSIDE the EBNA-LP
#: intron, so its reads cannot be distinguished from unspliced EBNA-LP pre-mRNA.
REGION_ONLY_GENES: FrozenSet[str] = frozenset(["EBV_DEL_region", "BWRF1"])

#: Lytic genes transcribed ANTISENSE to the BART locus. This is real EBV
#: architecture, not an annotation artefact: the BARTs run opposite the BALF
#: region. Measured on the packaged rescue GTF, BART's 3,829 unique exonic bases
#: on V01555.2 are overlapped by BALF3 (1,688 bp), BALF5 (1,148), BALF4 (770)
#: and LF1 (133) -- essentially the entire locus.
#:
#: `assign_genes_cigar_aware` returns EVERY overlap when a library is not
#: strand-resolved, and `count_bam` credits every gene it returns
#: (`_build_pickle.py:1289`). On the Raji fixture (58.2% strand purity, so no
#: strand filter runs) 267 of 268 reads assigned BART are ALSO assigned one of
#: these genes; exactly 1 is BART alone. A BART count and a BALF count are then
#: literally the same reads, so BART accompanied by one of these carries no
#: latency information and must not be scored as latency evidence.
#: LF1 is NOT here. Its rescue-GTF record was a phantom: 1,257 of its 1,410
#: annotated bases were a flat +458 liftover onto V01555.2:150,743-151,999, which
#: is 100.0% identical (1257/1257) to NC_007605:138,454-139,710 -- the BART
#: 5'/promoter region -- and only 25.0% identical to real LF1. LF1 lies inside the
#: B95-8 deletion and is 94.6% absent from this strain; the ~145 bp that survives
#: is 152,008-152,152. Keeping LF1 here suppressed genuine BART evidence on the
#: strength of a gene that is not in the genome. The record is now corrected and
#: no longer overlaps BART. LF2 replaces it: on EBV_DEL it is genuinely antisense
#: to all three BART exons there.
BART_ANTISENSE_LYTIC: FrozenSet[str] = frozenset(["BALF3", "BALF4", "BALF5", "LF2"])

#: Names that denote ONE locus. Kept in step with `_run._PANEL_ALIAS_GROUPS`.
_LOCUS_ALIAS_GROUPS: tuple = (
    frozenset({"EBNA-LP", "EBNA-LP_exon", "EBNA-LP_locus"}),
    frozenset({"LMP2A", "LMP2B", "LMP2_TRfusion"}),
    frozenset({"BART", "RPMS1", "A73", "BARF0"}),
)


def bart_is_admissible(present, strand_resolved: bool = False) -> bool:
    """True when a BART hit is usable as latency evidence.

    Args:
        present: Gene names with non-zero UMI in this cell.
        strand_resolved: True when gene assignment for this library actually ran
            strand-aware, i.e. `count_bam` measured strand purity at or above
            `_build_pickle.MIN_STRAND_PURITY`. Defaults to False, the
            conservative reading, because a caller that does not know cannot
            assume separation it has not verified.

    Returns:
        On a strand-resolved library, True whenever BART is present: a read
        cannot then be assigned to both strands, so BART and an antisense BALF
        gene co-occurring is genuine co-expression, not one ambiguous pileup.
        Otherwise True only if no antisense partner is present.
    """
    if "BART" not in present:
        return False
    if strand_resolved:
        return True
    return not (set(present) & BART_ANTISENSE_LYTIC)


def antisense_lytic_is_admissible(present, strand_resolved: bool = False) -> bool:
    """The mirror of :func:`bart_is_admissible`, for the BALF/LF1 side.

    The ambiguity is symmetric: if BART reads may really be BALF3, then BALF3
    reads may equally really be BART. Suppressing only one direction would just
    decide the tie by fiat -- and suppressing BART alone would hand every
    BART-positive latency 0/I cell to the lytic label, destroying exactly the
    sensitivity BART was admitted to provide.
    """
    if not (set(present) & BART_ANTISENSE_LYTIC):
        return False
    if strand_resolved:
        return True
    return "BART" not in present


#: Minimum total EBV UMI to consider a cell for composition scoring.
#: Below this is indistinguishable from ambient singletons regardless of
#: gene composition.
DEFAULT_MIN_UMI: int = 3

#: Number of distinct CLEAN latency genes required for HIGH confidence.
DEFAULT_HIGH_N_GENES: int = 2

#: Match-fraction threshold to pull data from in the v2 pickle. 0.1 is the
#: most permissive bin and matches rebveal's default call threshold.
DEFAULT_MATCH_FRAC_BIN: float = 0.1


# --------------------------------------------------------------------------- #
# Data classes
# --------------------------------------------------------------------------- #


@dataclass
class CellCall:
    """A single per-cell composition call."""

    sample: str
    barcode: str
    celltype: str  # "B_cell" or "non_B"
    tier: str      # "HIGH_latency_coherent" or "MEDIUM_latency_single"
    total_umi: int
    n_clean_lat_genes: int
    clean_lat_genes: List[str]
    top_genes: List[Tuple[str, int]]  # [(gene, umi_count)] sorted desc
    lytic_umi: int
    latency_program: str  # heuristic label


@dataclass
class SampleStats:
    """Per-sample aggregate for the composition tier."""

    sample: str
    disease: str = ""
    n_b_cells: int = 0
    n_nonb_cells: int = 0
    b_touching: int = 0
    nonb_touching: int = 0
    b_high: int = 0
    b_medium_raw: int = 0
    nonb_high: int = 0
    nonb_medium: int = 0
    expected_b_ambient: float = 0.0  # baseline-correction estimate
    b_medium_real: float = 0.0
    total_real: float = 0.0
    per_10k_b_real: float = 0.0
    # Per-sample permutation-equivalent specificity test
    # (exact hypergeometric, i.e., one-sided Fisher):
    # H0: positive-call rate is the same in B and non-B cells within sample
    # H1: B cell positive rate > non-B positive rate
    # p_value = P(observed or more B positives | pool null)
    fisher_p_b_vs_nb: float = 1.0
    fisher_odds_ratio: float = 1.0


@dataclass
class CohortCalibration:
    """Cohort-level empirical calibration of the composition tier.

    The composition tier has no parametric FDR model; its specificity is
    controlled empirically by the non-B cell false-positive rate. This
    object reports the cohort-wide non-B positive rate (HIGH + MEDIUM)
    as the tier's observational specificity baseline. Under the
    biological assumption that EBV latency is B-lineage-restricted, the
    non-B rate is the Type I error rate achieved by the tier on this
    cohort.

    Reported as:
      - non_B_high_rate, non_B_medium_rate: empirical FP rates
      - rule_of_three_upper: one-sided 95% CI upper bound on the rate
        (3/n if 0 observed, Wilson otherwise)
    """

    n_b_total: int = 0
    n_nb_total: int = 0
    b_high: int = 0
    b_medium: int = 0
    nb_high: int = 0
    nb_medium: int = 0
    nb_high_rate: float = 0.0
    nb_medium_rate: float = 0.0
    nb_any_rate: float = 0.0
    nb_high_rate_ci95: float = 0.0
    nb_medium_rate_ci95: float = 0.0
    cohort_fisher_p: float = 1.0
    cohort_fisher_or: float = 1.0


@dataclass
class CohortResult:
    """Top-level output from scoring a cohort."""

    high_confidence_cells: List[CellCall] = field(default_factory=list)
    medium_confidence_cells: List[CellCall] = field(default_factory=list)
    #: Every remaining barcode carrying ANY EBV UMI. These do NOT clear the
    #: composition bar -- almost all are below `min_umi` -- and they are not
    #: claims that the cell is infected. They are reported rather than dropped
    #: because on the Raji ground truth (a ~100% infected line) this bucket held
    #: 94 of 242 barcodes with evidence, i.e. the single largest category of
    #: loss, and a caller that silently discards them makes a zero look like an
    #: answer. Filter them out downstream if you want only confident calls.
    low_confidence_cells: List[CellCall] = field(default_factory=list)
    per_sample_stats: Dict[str, SampleStats] = field(default_factory=dict)
    calibration: Optional["CohortCalibration"] = None


# --------------------------------------------------------------------------- #
# Pickle value normalization (v1 and v2 compat)
# --------------------------------------------------------------------------- #


def normalize_gene_umi(gene_map) -> Dict[str, int]:
    """Return a plain ``{gene: umi_count}`` dict from either v1 or v2 inner.

    v1 innermost value is an int UMI count. v2 innermost is a ``{umi: reads}``
    dict. Both collapse to the same representation here.
    """
    out: Dict[str, int] = {}
    for gene, value in gene_map.items():
        if isinstance(value, dict):
            out[gene] = len(value)
        else:
            out[gene] = int(value)
    return out


def dedup_cross_gene_umis(
    gene_map: Dict[str, Dict[str, int]],
) -> Dict[str, Dict[str, int]]:
    """Resolve UMIs that appear under multiple genes (chimera signature).

    A UMI sequence that appears under two or more genes in the same cell is
    almost always one chimeric read attributed to multiple gene intervals
    via STAR's sjdbScore-driven fake splice junctions. The correct molecule
    count is one, not N. This function collapses cross-gene UMI duplicates
    by attributing each duplicated UMI to a single gene:

    - If BYRF1_EBNA2 (or EBNA2) is among the candidate genes, attribute
      to BYRF1_EBNA2. The polyproline tract at NC_007605:36,401-36,522
      (V01555.2:48,689-48,810) is the dominant chimera anchor on the EBV
      genome, so a UMI shared between EBNA2 and another gene is almost
      certainly an EBNA2-anchored chimera.
    - Otherwise, attribute to the gene with the most supporting reads
      (alphabetical tie-break).

    Only applies to the v2 pickle format where gene values are
    ``{umi: reads}`` dicts. v1 pickles (gene values are int counts) cannot
    be deduplicated at this layer because UMI identity is not preserved;
    they pass through unchanged.

    The failure mode this function corrects: HIGH-tier cells, in both an
    in-house library and the public Younis data, whose multi-gene evidence collapses to a single UMI sequence shared
    across genes via the polyproline chimera.
    """
    if not gene_map:
        return gene_map
    sample_v = next(iter(gene_map.values()))
    if not isinstance(sample_v, dict):
        return gene_map  # v1 format; UMI identity not available

    # Build (umi -> [(gene, reads), ...]) inverted index
    umi_to_hits: Dict[str, List[Tuple[str, int]]] = {}
    for gene, umis in gene_map.items():
        for umi, reads in umis.items():
            umi_to_hits.setdefault(umi, []).append((gene, reads))

    new_map: Dict[str, Dict[str, int]] = {}
    for umi, hits in umi_to_hits.items():
        if len(hits) == 1:
            g, r = hits[0]
            new_map.setdefault(g, {})[umi] = r
            continue
        # Cross-gene UMI duplicate -- chimera signature
        genes_in_hits = {g for g, _ in hits}
        if "BYRF1_EBNA2" in genes_in_hits:
            target = "BYRF1_EBNA2"
        elif "EBNA2" in genes_in_hits:
            target = "EBNA2"
        else:
            # Gene with most supporting reads, alphabetical tie-break
            best = max(hits, key=lambda x: (x[1], -ord(x[0][0]) if x[0] else 0))
            target = best[0]
        reads_at_target = next(r for g, r in hits if g == target)
        new_map.setdefault(target, {})[umi] = reads_at_target

    return new_map


# --------------------------------------------------------------------------- #
# Per-cell scoring
# --------------------------------------------------------------------------- #


def score_cell(
    gene_umi: Dict[str, int],
    min_umi: int = DEFAULT_MIN_UMI,
    high_n_genes: int = DEFAULT_HIGH_N_GENES,
    junction_coords: Optional[str] = None,
    strand_resolved: bool = False,
    ambient_profile: Optional[Dict[str, float]] = None,
) -> Tuple[str, int, Set[str]]:
    """Classify a single cell's gene-UMI map into a composition tier.

    Args:
        gene_umi: ``{gene_name: int_umi_count}`` for one cell at the chosen
            match-fraction threshold.
        min_umi: Minimum total EBV UMI to consider the cell.
        high_n_genes: Number of distinct CLEAN latency genes required for
            the HIGH tier (EBNA1 does not count toward this).
        junction_coords: Optional pipe-separated ``"donor-acceptor|..."``
            splice junction string for this cell (same format as the
            rebveal splice scanner CSV / ``_call_internal.py``'s
            ``junction_coords`` field). Classified via the shared
            ``rebveal.splice`` classifier to test for an out-of-GAr EBNA1
            splice anchor (see the lone-EBNA1 gate below). ``None`` means
            no splice evidence is available for this cell.

    Returns:
        ``(tier, n_discriminator_genes, discriminator_genes_present)``
        where ``tier`` is one of::

            "HIGH_latency_coherent"  -- at least ``high_n_genes`` CLEAN
                                       latency genes AND ``total_umi`` ≥
                                       ``min_umi``. EBNA1 does NOT count
                                       toward HIGH because its Gly-Ala
                                       repeat region is MARGINAL for
                                       chimeric specificity.
            "MEDIUM_latency_single"  -- one CLEAN gene AND ``total_umi`` ≥
                                       ``min_umi``; OR EBNA1 alone
                                       (MARGINAL, no CLEAN gene) AND
                                       ``total_umi`` ≥ ``min_umi`` AND
                                       corroborated (see the lone-EBNA1
                                       gate below). EBNA1 is eligible for
                                       MEDIUM at all because it's the
                                       essential core latency gene
                                       (transcribed in every latency state
                                       from 0 to III); missing it would
                                       lose Latency 0/I sensitivity.
            "BELOW"                  -- fails threshold, has zero eligible
                                       latency genes, or is an
                                       uncorroborated lone-EBNA1 cell.

    Cells that hit only ``CHIMERA_PRONE_LATENCY`` (BYRF1_EBNA2) return
    ``BELOW`` regardless of UMI count, because polyproline polyC chimeras
    cannot be cleanly separated from ambient.

    Lone-EBNA1 gate (Task 3.1): a cell whose only eligible latency evidence
    is EBNA1 (MARGINAL -- Gly-Ala repeat, entropy 1.22, borderline per the
    full-panel low-complexity scan; the same reasoning that flags
    BYRF1_EBNA2's polyproline/polyC tract as CHIMERA_PRONE, see
    ``_lowcomplexity_mask.py``) is only promoted to MEDIUM if corroborated
    by one of:

      1. An out-of-GAr splice/anchor: a spliced EBNA1 read landing at the
         mRNA's 5' junction (Cp/Wp W-repeat acceptor, or the Qp promoter's
         Q-U-K exon structure) rather than raw, unspliced coverage inside
         the GAr repeat itself. Detected via the shared
         ``rebveal.splice`` classifier's ``ebna1_active`` flag (set by
         both the ``W_to_EBNA1_acceptor`` and ``Qp_to_EBNA1`` patterns -
         see ``rebveal/splice/references/nc_007605.yaml``), not a
         hand-rolled test.
      2. A second CLEAN EBV gene (already handled above: if this branch is
         reached, ``clean_genes`` is empty by construction).
      3. Supra-ambient abundance: ``total_umi`` strictly greater than
         ``min_umi``. ``min_umi`` is this module's own ambient/singleton
         floor (see ``DEFAULT_MIN_UMI``'s docstring: below it, a cell is
         "indistinguishable from ambient singletons regardless of gene
         composition"); sitting exactly at that floor is the case least
         distinguishable from a single stray/chimeric EBNA1 read, so it
         does not by itself corroborate a lone-EBNA1 call.

    Biologically, EBNA1 is the one latency antigen expressed in every
    latency program including Latency I (Kempkes & Ling 2015, PMID
    26428371; Price & Luftig 2015, PMID 25790223) via the Qp promoter, and
    Latency-I EBNA1 transcripts are otherwise EBER/GAr-"invisible" to short
    reads: the glycine-alanine repeat (GAr) dominating the EBNA1 coding
    sequence is a low-complexity region in the same sense as the EBNA2
    polyC island handled by ``_lowcomplexity_mask.py`` (see
    CHIMERA_PRONE_LATENCY above), so conventional short-read mapping
    routinely under-calls or filters reads landing inside it -- so a lone
    EBNA1 hit is not blanket-rejected, only required to clear one of the
    three bars above.

    A full-panel low-complexity scan justifies the CLEAN/MARGINAL/
    CHIMERA-PRONE classifications.
    """
    total_umi = sum(gene_umi.values())
    if total_umi < min_umi:
        return "BELOW", 0, set()

    present_genes = {g for g in gene_umi if gene_umi[g] > 0}
    clean_genes = {g for g in gene_umi if g in CLEAN_LATENCY_GENES}
    # Region-only features never count as latency evidence (they still counted
    # toward total_umi above, so the cell remains visible).
    clean_genes -= REGION_ONLY_GENES
    # Collapse alias siblings before counting: they name ONE locus, so counting
    # them separately would inflate `n_clean` and hand the HIGH tier a second
    # "distinct" gene it did not earn. LMP2A + LMP2_TRfusion is one locus.
    for group in _LOCUS_ALIAS_GROUPS:
        hit = clean_genes & group
        if len(hit) > 1:
            clean_genes -= (hit - {sorted(hit)[0]})
    # BART is inseparable from its antisense lytic partners on an unstranded
    # library, so it only counts as a CLEAN latency gene when they are absent.
    if "BART" in clean_genes and not bart_is_admissible(present_genes, strand_resolved):
        clean_genes.discard("BART")
    marginal_genes = {g for g in gene_umi if g in MARGINAL_LATENCY}
    n_clean = len(clean_genes)

    # HIGH tier requires CLEAN genes only -- EBNA1 does not count
    if n_clean >= high_n_genes:
        return "HIGH_latency_coherent", n_clean, clean_genes

    # MEDIUM tier accepts CLEAN OR MARGINAL (EBNA1) genes
    eligible = clean_genes | marginal_genes
    if len(eligible) >= 1:
        if not clean_genes and marginal_genes:
            # Lone-EBNA1: no CLEAN gene, only MARGINAL (EBNA1) present.
            # Require corroboration -- see gate description above.
            has_ebna1_splice = False
            if junction_coords:
                flags = _classifier().classify_cell(junction_coords).flags
                has_ebna1_splice = bool(flags.get("ebna1_active", False))
            supra_ambient = total_umi > min_umi
            if not (has_ebna1_splice or supra_ambient):
                return "BELOW", 0, set()
        return "MEDIUM_latency_single", len(eligible), eligible

    return "BELOW", 0, set()


def classify_latency_program(gene_umi: Dict[str, int],
                             strand_resolved: bool = False,
                             ambient_profile: Optional[Dict[str, float]] = None) -> str:
    """Heuristic latency program label from the cell's per-gene UMI profile.

    Coarse-grained labels intended for rapid inspection; not a formal
    latency program assignment. Priorities roughly follow Thorley-Lawson's
    canonical latency model.
    """
    present = {g for g in gene_umi if gene_umi[g] > 0}
    # An antisense BALF/LF1 hit is not lytic evidence when it is unresolvable
    # from BART (see antisense_lytic_is_admissible).
    ambiguous = (set(present) & BART_ANTISENSE_LYTIC) if not strand_resolved else set()
    if "BART" not in present:
        ambiguous = set()
    # Check BOTH lytic sets. `has_lytic` used to consult LYTIC_GENES alone, so a
    # gene classified lytic only in the precision filter's LATE_LYTIC_GENES never
    # tripped the guard, and a lytic cell could be reported as latent.
    from rebveal._precision_filter import LATE_LYTIC_GENES as _LATE
    _usable = present - ambiguous
    if ambient_profile:
        # Excess over THIS library's own ambient. Strictly better than presence
        # when the profile exists, because presence cannot distinguish a
        # reactivating cell from a bystander in an EBV-rich soup.
        has_lytic = lytic_exceeds_ambient(
            {g: v for g, v in gene_umi.items() if g in _usable}, ambient_profile)
    else:
        _switch = _usable & LYTIC_SWITCH_GENES
        _late = (_usable & (set(LYTIC_GENES) | set(_LATE))) - LYTIC_SWITCH_GENES
        has_lytic = bool(_switch) or len(_late) >= MIN_LATE_LYTIC_GENES
    # LMP2_TRfusion IS LMP2 -- omitting it left a cell whose only evidence was
    # the definitive circular-episome marker labelled "Unresolved".
    lmps = present & {"LMP1", "LMP2A", "LMP2B", "LMP2_TRfusion"}
    ebna3s = present & {"EBNA3A", "EBNA3B", "EBNA3C"}
    ebna_lp = present & {"EBNA-LP", "EBNA-LP_exon", "EBNA-LP_locus"}
    # EBNA2 is CHIMERA_PRONE (polyC tract) and ~6.1% of ambient molecules, so a
    # SINGLETON EBNA2 UMI must not upgrade a cell to Latency_III -- at 1-30 per
    # 10,000 prevalence that is a coin flip against ambient. EBNA3 and EBNA-LP
    # carry no such flag and are admitted on presence.
    ebna2 = {g for g in ("BYRF1_EBNA2", "EBNA2") if gene_umi.get(g, 0) >= 2}
    ebers = present & {"EBER1", "EBER2"}
    #: BART alone means latency 0/I and nothing higher. Every branch below
    #: that returns II or III is gated on LMP/EBNA3/EBNA-LP, so a BART hit
    #: can never lift a cell past 0/I -- it can only make it visible at all.
    bart = {"BART"} if bart_is_admissible(present, strand_resolved) else set()

    if has_lytic and (lmps or ebna3s):
        return "Mixed_latent_lytic"
    if has_lytic:
        return "Abortive_lytic"
    # Latency II is the Qp-driven default programme: EBNA1 + LMPs, and by
    # definition NO EBNA2, EBNA3 or EBNA-LP. Latency III is Cp/Wp-driven and adds
    # exactly those three. So any of them alongside an LMP means III, not II.
    #
    # Previously only EBNA3A/B/C counted, so `{LMP1, EBNA2}` -- the single most
    # definitional latency III profile there is -- returned Latency_II, and the
    # `ebna_lp and (ebna3s or lmps)` branch further down was shadowed by the
    # `lmps and not ebna3s` branch above it and could never fire with LMPs
    # present. On the Raji fixture (a latency III line) that put 87 cells in
    # Latency_II while 0 carried any EBNA3, 7 carried EBNA2 and 6 EBNA-LP.
    #
    # EBNA2 is CHIMERA_PRONE (polyC tract), so it upgrades a call only WITH an
    # LMP present -- never on its own.
    if (ebna3s or ebna2 or ebna_lp) and lmps:
        return "Latency_III"
    if lmps and not ebna3s:
        return "Latency_II"
    if ebers and not lmps and not ebna3s:
        return "Latency_I"
    if ebna_lp and (ebna3s or lmps):
        return "Latency_III"
    if ebers or bart:
        return "Latency_0_I"
    # EBNA2/EBNA3 active WITHOUT an LMP is a named state, not an unknown:
    # Latency IIb (Messinger et al. 2019, PMID 31266868), the pre-latency-III
    # growth programme, which this project's own README documents while the
    # composition classifier had no branch for it. On an LCL GEX library 98.5% of the
    # Unresolved bucket (3,378 of 3,430) carries a CLEAN latency gene -- EBNA-LP
    # in 2,475 cells, BART in 1,637, EBNA2 in 1,139 -- so those were latency
    # cells with nowhere to land rather than genuinely ambiguous ones.
    if (ebna2 or ebna3s) and not lmps:
        return "Latency_IIb"
    # EBNA-LP is Cp/Wp-driven and so cannot be Qp-driven latency I/II. Without
    # EBNA2 that is the Wp-restricted state the splice cascade already names.
    if ebna_lp and not lmps:
        return "Wp_restricted"
    return "Unresolved"


# --------------------------------------------------------------------------- #
# Cohort-level scoring
# --------------------------------------------------------------------------- #


def score_cohort(
    pickle_path: Path,
    celltype_by_sample_bc: Dict[Tuple[str, str], str],
    threshold: float = DEFAULT_MATCH_FRAC_BIN,
    min_umi: int = DEFAULT_MIN_UMI,
    high_n_genes: int = DEFAULT_HIGH_N_GENES,
    sample_disease: Optional[Dict[str, str]] = None,
    dedup_cross_gene: bool = True,
    junction_coords_by_sample_bc: Optional[Dict[Tuple[str, str], str]] = None,
    ambient_profile: Optional[Dict[str, float]] = None,
) -> CohortResult:
    """Score every annotated cell in the pickle at the chosen threshold.

    Args:
        pickle_path: Path to a rebveal v1 or v2 pickle.
        celltype_by_sample_bc: ``{(sample, barcode): "B_cell"|"non_B"}`` map.
            Only cells in this mapping are scored.
        threshold: Match-fraction bin to pull data from (default 0.1).
        min_umi: Minimum total EBV UMI for a cell to be considered.
        high_n_genes: Distinct CLEAN latency gene count for the HIGH tier.
        sample_disease: Optional ``{sample: disease_label}`` for annotation.
        dedup_cross_gene: If True (default), resolve UMIs that appear under
            multiple genes in the same cell by attributing to a single gene
            (BYRF1_EBNA2 if present, else max-read gene). Addresses the
            polyproline chimera artifact where one chimeric read is painted
            onto multiple gene intervals via fake splice junctions and
            inflates the distinct-gene count. v2 pickle format only.
        junction_coords_by_sample_bc: Optional ``{(sample, barcode):
            junction_coords_str}`` map (same pipe-separated donor-acceptor
            format as the rebveal splice scanner CSV). Passed through to
            :func:`score_cell` so a lone-EBNA1 cell can be corroborated by
            an out-of-GAr splice anchor (see the lone-EBNA1 gate in
            :func:`score_cell`). Cells absent from this map are treated as
            having no splice evidence.

    Returns:
        :class:`CohortResult` with HIGH cells, MEDIUM cells, and per-sample
        baseline-corrected counts.
    """
    sample_disease = sample_disease or {}
    junction_coords_by_sample_bc = junction_coords_by_sample_bc or {}

    with pickle_path.open("rb") as f:
        pkl = pickle.load(f)

    # Whether gene assignment for each library actually ran strand-aware. This
    # decides whether BART and its antisense BALF partners are separable at all
    # (see `bart_is_admissible`). It was measured at counting time, logged, and
    # then discarded; the sidecar carries it forward. Absent sidecar -> False,
    # the conservative reading, because a caller that does not know must not
    # assume a separation it has not verified.
    strand_resolved_by_sample: Dict[str, bool] = {}
    try:
        from rebveal._build_pickle import sidecar_path
        _sc = sidecar_path(pickle_path)
        if _sc.exists():
            _sd = json.loads(_sc.read_text())
            strand_resolved_by_sample = {
                s: bool(v.get("strand_resolved"))
                for s, v in (_sd.get("libraries") or {}).items()
            }
    except (OSError, ValueError, ImportError) as exc:
        logger.warning("could not read reference sidecar for %s: %s", pickle_path, exc)

    # Build per-sample B/non-B totals from the metadata map.
    totals: Dict[str, Dict[str, int]] = defaultdict(
        lambda: {"B_cell": 0, "non_B": 0}
    )
    for (sample, _bc), ct in celltype_by_sample_bc.items():
        if ct in ("B_cell", "non_B"):
            totals[sample][ct] += 1

    result = CohortResult()
    per_sample_touch = defaultdict(lambda: {"B_cell": 0, "non_B": 0})
    per_sample_tier = defaultdict(lambda: {
        "B_high": 0, "B_medium": 0, "nB_high": 0, "nB_medium": 0
    })

    for sample, thresh_map in pkl.items():
        strand_resolved = strand_resolved_by_sample.get(sample, False)
        bc_map = thresh_map.get(threshold, {})
        for bc, gene_map in bc_map.items():
            ct = celltype_by_sample_bc.get((sample, bc))
            if ct is None:
                continue
            if dedup_cross_gene:
                gene_map = dedup_cross_gene_umis(gene_map)
            gene_umi = normalize_gene_umi(gene_map)
            total_umi = sum(gene_umi.values())
            if total_umi >= 1:
                per_sample_touch[sample][ct] += 1
            tier, n_clean, clean_genes = score_cell(
                gene_umi, min_umi=min_umi, high_n_genes=high_n_genes,
                junction_coords=junction_coords_by_sample_bc.get((sample, bc)),
                strand_resolved=strand_resolved,
            )
            if tier == "BELOW":
                # Reported, not discarded. See CohortResult.low_confidence_cells.
                result.low_confidence_cells.append(CellCall(
                    sample=sample, barcode=bc, celltype=ct, tier=tier,
                    total_umi=total_umi, n_clean_lat_genes=n_clean,
                    clean_lat_genes=sorted(clean_genes),
                    top_genes=sorted(gene_umi.items(), key=lambda kv: -kv[1])[:5],
                    lytic_umi=sum(v for g, v in gene_umi.items() if g in LYTIC_GENES),
                    latency_program=classify_latency_program(
                        gene_umi, strand_resolved, ambient_profile),
                ))
                continue

            top = sorted(gene_umi.items(), key=lambda kv: -kv[1])[:5]
            lytic_umi = sum(v for g, v in gene_umi.items() if g in LYTIC_GENES)
            label = classify_latency_program(gene_umi, strand_resolved,
                                             ambient_profile)
            call = CellCall(
                sample=sample,
                barcode=bc,
                celltype=ct,
                tier=tier,
                total_umi=total_umi,
                n_clean_lat_genes=n_clean,
                clean_lat_genes=sorted(clean_genes),
                top_genes=top,
                lytic_umi=lytic_umi,
                latency_program=label,
            )

            if ct == "B_cell":
                if tier == "HIGH_latency_coherent":
                    per_sample_tier[sample]["B_high"] += 1
                    result.high_confidence_cells.append(call)
                else:
                    per_sample_tier[sample]["B_medium"] += 1
                    result.medium_confidence_cells.append(call)
            else:  # non_B
                if tier == "HIGH_latency_coherent":
                    per_sample_tier[sample]["nB_high"] += 1
                    result.high_confidence_cells.append(call)
                else:
                    per_sample_tier[sample]["nB_medium"] += 1
                    result.medium_confidence_cells.append(call)

    # Per-sample aggregation with non-B baseline correction
    for sample in pkl.keys():
        b_total = totals[sample]["B_cell"]
        nb_total = totals[sample]["non_B"]
        tier = per_sample_tier[sample]
        touch = per_sample_touch[sample]

        if nb_total > 0:
            expected_b_ambient = tier["nB_medium"] / nb_total * b_total
        else:
            expected_b_ambient = 0.0
        b_medium_real = max(0.0, tier["B_medium"] - expected_b_ambient)
        total_real = tier["B_high"] + b_medium_real
        per_10k = (total_real / b_total * 1e4) if b_total else 0.0

        # Per-sample specificity test: is the B_cell positive rate
        # significantly higher than the non_B rate within this sample?
        # Hypergeometric (one-sided Fisher exact) is the exact
        # permutation test for a 2×2 count table.
        b_pos = tier["B_high"] + tier["B_medium"]
        nb_pos = tier["nB_high"] + tier["nB_medium"]
        if b_total > 0 and nb_total > 0:
            try:
                from scipy.stats import fisher_exact as _fisher
                _or, _p = _fisher(
                    [[b_pos, b_total - b_pos],
                     [nb_pos, nb_total - nb_pos]],
                    alternative="greater",
                )
            except Exception:
                _or, _p = 1.0, 1.0
        else:
            _or, _p = 1.0, 1.0

        result.per_sample_stats[sample] = SampleStats(
            sample=sample,
            disease=sample_disease.get(sample, ""),
            n_b_cells=b_total,
            n_nonb_cells=nb_total,
            b_touching=touch["B_cell"],
            nonb_touching=touch["non_B"],
            b_high=tier["B_high"],
            b_medium_raw=tier["B_medium"],
            nonb_high=tier["nB_high"],
            nonb_medium=tier["nB_medium"],
            expected_b_ambient=round(expected_b_ambient, 2),
            b_medium_real=round(b_medium_real, 2),
            total_real=round(total_real, 2),
            per_10k_b_real=round(per_10k, 2),
            fisher_p_b_vs_nb=round(_p, 6),
            fisher_odds_ratio=round(_or, 4),
        )

    # Cohort-level calibration: empirical non-B false-positive rate
    result.calibration = _compute_cohort_calibration(result.per_sample_stats)

    return result


def _compute_cohort_calibration(per_sample: Dict[str, SampleStats]) -> "CohortCalibration":
    """Compute cohort-level empirical false-positive rate + CI + Fisher test.

    The composition tier's empirical Type I error is the non-B cell
    positive rate across the entire cohort, under the assumption that
    non-B cells are a biologically valid negative control (they cannot
    harbor latent EBV infection). Computed as total non-B positives /
    total non-B cells.

    Reports:
      - Raw non-B rates at HIGH, MEDIUM, and HIGH+MEDIUM
      - One-sided 95% CI upper bound via rule-of-three (when 0 FPs) or
        Wilson score interval (when ≥1 FP). This is the empirical
        specificity guarantee.
      - Cohort-wide Fisher exact test of B vs non-B positive rates (the
        strictest possible permutation check on the cohort's Type I
        error control).
    """
    n_b = sum(s.n_b_cells for s in per_sample.values())
    n_nb = sum(s.n_nonb_cells for s in per_sample.values())
    b_high = sum(s.b_high for s in per_sample.values())
    b_med = sum(s.b_medium_raw for s in per_sample.values())
    nb_high = sum(s.nonb_high for s in per_sample.values())
    nb_med = sum(s.nonb_medium for s in per_sample.values())

    def _ci_upper(k: int, n: int) -> float:
        """One-sided 95% upper CI on a binomial rate."""
        if n == 0:
            return 0.0
        if k == 0:
            return 3.0 / n  # rule of three
        # Wilson score upper bound
        from math import sqrt
        z = 1.96
        phat = k / n
        denom = 1 + z * z / n
        centre = phat + z * z / (2 * n)
        radius = z * sqrt(phat * (1 - phat) / n + z * z / (4 * n * n))
        return (centre + radius) / denom

    nb_high_rate = nb_high / n_nb if n_nb else 0.0
    nb_medium_rate = nb_med / n_nb if n_nb else 0.0
    nb_any_rate = (nb_high + nb_med) / n_nb if n_nb else 0.0

    # Cohort-wide Fisher exact (B vs non-B, HIGH+MEDIUM pooled)
    b_pos = b_high + b_med
    nb_pos = nb_high + nb_med
    try:
        from scipy.stats import fisher_exact as _fisher
        _or, _p = _fisher(
            [[b_pos, n_b - b_pos], [nb_pos, n_nb - nb_pos]],
            alternative="greater",
        )
    except Exception:
        _or, _p = 1.0, 1.0

    return CohortCalibration(
        n_b_total=n_b,
        n_nb_total=n_nb,
        b_high=b_high,
        b_medium=b_med,
        nb_high=nb_high,
        nb_medium=nb_med,
        nb_high_rate=round(nb_high_rate, 6),
        nb_medium_rate=round(nb_medium_rate, 6),
        nb_any_rate=round(nb_any_rate, 6),
        nb_high_rate_ci95=round(_ci_upper(nb_high, n_nb), 6),
        nb_medium_rate_ci95=round(_ci_upper(nb_med, n_nb), 6),
        cohort_fisher_p=round(_p, 10) if _p > 0 else 0.0,
        cohort_fisher_or=round(_or, 4),
    )


# --------------------------------------------------------------------------- #
# Metadata loading helpers
# --------------------------------------------------------------------------- #


def _strip_tenx_suffix(bc: str) -> str:
    """Strip the 10x ``-1`` suffix if present."""
    return bc[:-2] if bc.endswith("-1") else bc


def load_metadata_generic(path: Path) -> Tuple[Dict[Tuple[str, str], str], Dict[str, str]]:
    """Load generic four-column metadata.

    Expects columns ``sample_id``, ``barcode``, ``celltype``,
    ``disease_status``. The ``barcode`` column is expected in the format
    ``{sample}_{sample}_{bc}-1`` (the prefix is stripped on load).
    """
    celltype: Dict[Tuple[str, str], str] = {}
    disease: Dict[str, str] = {}
    with path.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sample = (row.get("sample_id") or "").strip('"')
            bc_full = (row.get("barcode") or "").strip('"')
            ct = (row.get("celltype") or "").strip('"')
            if not sample or not bc_full or not ct:
                continue
            # Strip sample prefix and -1 suffix
            parts = bc_full.split("_")
            bc = _strip_tenx_suffix(parts[-1])
            celltype[(sample, bc)] = ct
            d = (row.get("disease_status") or "").strip('"')
            if d and sample not in disease:
                disease[sample] = d
    return celltype, disease


def load_metadata_minimal(path: Path) -> Tuple[Dict[Tuple[str, str], str], Dict[str, str]]:
    """Load minimal two-column metadata.

    This layout has columns ``cell``, ``is_b_cell``. The ``cell`` column
    is formatted ``{sample}_{barcode}`` (no -1 suffix in this cohort).
    """
    celltype: Dict[Tuple[str, str], str] = {}
    disease: Dict[str, str] = {}
    with path.open() as f:
        r = csv.DictReader(f)
        for row in r:
            cell = (row.get("cell") or "").strip('"')
            is_b = (row.get("is_b_cell") or "").strip('"').lower() == "true"
            parts = cell.split("_")
            if len(parts) == 2:
                sample, bc = parts[0], parts[1]
            elif len(parts) == 3:
                sample, bc = parts[0] + "_" + parts[1], parts[2]
            else:
                continue
            bc = _strip_tenx_suffix(bc)
            celltype[(sample, bc)] = "B_cell" if is_b else "non_B"
    return celltype, disease


_METADATA_LOADERS = {
    "generic": load_metadata_generic,
    "minimal": load_metadata_minimal,
}



def load_metadata(
    path: Path,
    fmt: str,
) -> Tuple[Dict[Tuple[str, str], str], Dict[str, str]]:
    """Dispatch to the appropriate metadata loader by cohort format."""
    try:
        loader = _METADATA_LOADERS[fmt]
    except KeyError:
        raise ValueError(
            f"Unknown metadata format {fmt!r}. Supported: {sorted(_METADATA_LOADERS)}"
        )
    return loader(path)


# --------------------------------------------------------------------------- #
# Output writers
# --------------------------------------------------------------------------- #


_CELL_CSV_FIELDS = [
    "sample", "barcode", "celltype", "tier", "latency_program",
    "total_umi", "n_clean_lat_genes", "clean_lat_genes",
    "lytic_umi", "top_genes",
]


def write_cell_csv(cells: List[CellCall], out_path: Path) -> None:
    """Write a CellCall list to a CSV file."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=_CELL_CSV_FIELDS)
        w.writeheader()
        for call in cells:
            w.writerow({
                "sample": call.sample,
                "barcode": call.barcode,
                "celltype": call.celltype,
                "tier": call.tier,
                "latency_program": call.latency_program,
                "total_umi": call.total_umi,
                "n_clean_lat_genes": call.n_clean_lat_genes,
                "clean_lat_genes": "|".join(call.clean_lat_genes),
                "lytic_umi": call.lytic_umi,
                "top_genes": ";".join(f"{g}:{n}" for g, n in call.top_genes),
            })


_SAMPLE_TSV_FIELDS = [
    "sample", "disease", "n_b_cells", "n_nonb_cells",
    "b_touching", "nonb_touching",
    "b_high", "b_medium_raw", "nonb_high", "nonb_medium",
    "expected_b_ambient", "b_medium_real", "total_real", "per_10k_b_real",
]


def write_sample_tsv(stats: Dict[str, SampleStats], out_path: Path) -> None:
    """Write per-sample summary TSV."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        f.write("\t".join(_SAMPLE_TSV_FIELDS) + "\n")
        for sample in sorted(stats.keys()):
            s = stats[sample]
            f.write("\t".join(str(getattr(s, field)) for field in _SAMPLE_TSV_FIELDS) + "\n")


# --------------------------------------------------------------------------- #
# Splice scanner CSV loading (Task 4A)
# --------------------------------------------------------------------------- #


def load_junction_coords_by_sample_bc(csv_path: Path) -> Dict[Tuple[str, str], str]:
    """Load ``{(sample, barcode): junction_coords}`` from a rebveal splice
    scanner CSV.

    Reads the ``sample``/``barcode``/``junction_coords`` columns directly
    (the same schema ``rebveal._splice_scan.SCANNER_CSV_FIELDS`` writes, and
    the same file ``_call_internal.py``'s ``--config`` path reads as
    ``splice_scanner_csv``) rather than re-parsing the combined
    ``cell_key`` column, so the ``(sample, barcode)`` tuple matches the
    pickle's own barcode format (no ``-1`` suffix) unambiguously -- no need
    to guess where a sample name ends and a barcode begins.

    Rows with an empty ``junction_coords`` field are skipped (no splice
    evidence to pass through). The returned map is meant to be passed as
    :func:`score_cohort`'s ``junction_coords_by_sample_bc`` argument.

    Raises:
        ValueError: If the CSV lacks the required columns.
    """
    coords: Dict[Tuple[str, str], str] = {}
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        required = {"sample", "barcode", "junction_coords"}
        if reader.fieldnames is None or not required <= set(reader.fieldnames):
            raise ValueError(
                f"{csv_path}: expected columns {sorted(required)}, "
                f"got {reader.fieldnames}"
            )
        for row in reader:
            jc = row.get("junction_coords", "")
            if jc:
                coords[(row["sample"], row["barcode"])] = jc
    return coords


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #


def _parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Per-cell latency-program composition scoring (rebveal sensitivity tier)"
    )
    parser.add_argument("--pickle", type=Path, required=True,
                        help="rebveal v1/v2 pickle")
    parser.add_argument("--metadata", type=Path, required=True,
                        help="Metadata CSV with celltype annotations")
    parser.add_argument("--metadata-format", choices=sorted(_METADATA_LOADERS),
                        required=True,
                        help="Metadata format: generic (four columns) or minimal (cell, is_b_cell)")
    parser.add_argument("--out-dir", type=Path, required=True,
                        help="Output directory")
    parser.add_argument("--threshold", type=float, default=DEFAULT_MATCH_FRAC_BIN,
                        help=f"Match-fraction bin (default {DEFAULT_MATCH_FRAC_BIN})")
    parser.add_argument("--min-umi", type=int, default=DEFAULT_MIN_UMI,
                        help=f"Minimum total EBV UMI (default {DEFAULT_MIN_UMI})")
    parser.add_argument("--high-n-genes", type=int, default=DEFAULT_HIGH_N_GENES,
                        help="Distinct CLEAN latency genes for HIGH tier "
                             f"(default {DEFAULT_HIGH_N_GENES})")
    parser.add_argument("--no-dedup-cross-gene", action="store_true",
                        help="Disable cross-gene UMI dedup (legacy behavior). "
                             "Default is to dedup: a UMI appearing under "
                             "multiple genes is attributed to one gene "
                             "(BYRF1_EBNA2 if present, else max-read gene) "
                             "to correct polyproline chimera double-counting.")
    parser.add_argument("--splice-scanner-csv", type=Path, default=None,
                        help="Optional rebveal splice scanner CSV "
                             "(sample/barcode/junction_coords columns -- "
                             "see rebveal._splice_scan.SCANNER_CSV_FIELDS). "
                             "Threaded through to score_cohort so a lone-"
                             "EBNA1 cell can be corroborated by an "
                             "out-of-GAr splice anchor (score_cell's "
                             "lone-EBNA1 gate). Omit to run without splice "
                             "corroboration (pre-Task-4A behavior).")
    parser.add_argument("--log-level", default="INFO",
                        choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = _parse_args(argv)
    logging.basicConfig(
        level=args.log_level,
        format="%(asctime)s %(levelname)s %(message)s",
    )

    logger.info("Loading metadata (%s format) from %s", args.metadata_format, args.metadata)
    celltype, disease = load_metadata(args.metadata, args.metadata_format)
    logger.info(
        "  %d annotated cells (%d B_cell, %d non_B)",
        len(celltype),
        sum(1 for v in celltype.values() if v == "B_cell"),
        sum(1 for v in celltype.values() if v == "non_B"),
    )

    junction_coords_by_sample_bc: Dict[Tuple[str, str], str] = {}
    if args.splice_scanner_csv is not None:
        logger.info("Loading splice scanner junction coords from %s", args.splice_scanner_csv)
        junction_coords_by_sample_bc = load_junction_coords_by_sample_bc(args.splice_scanner_csv)
        logger.info("  %d cells with junction coords", len(junction_coords_by_sample_bc))

    logger.info("Scoring %s", args.pickle)
    result = score_cohort(
        pickle_path=args.pickle,
        celltype_by_sample_bc=celltype,
        threshold=args.threshold,
        min_umi=args.min_umi,
        high_n_genes=args.high_n_genes,
        sample_disease=disease,
        dedup_cross_gene=not args.no_dedup_cross_gene,
        junction_coords_by_sample_bc=junction_coords_by_sample_bc,
    )

    n_high = len(result.high_confidence_cells)
    n_med = len(result.medium_confidence_cells)
    logger.info("  HIGH: %d (B+nB), MEDIUM: %d (B+nB)", n_high, n_med)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_cell_csv(result.high_confidence_cells, args.out_dir / "latency_composition_high.csv")
    write_cell_csv(result.medium_confidence_cells, args.out_dir / "latency_composition_medium.csv")
    write_sample_tsv(result.per_sample_stats, args.out_dir / "latency_composition_per_sample.tsv")
    logger.info("Wrote %s/latency_composition_*.{csv,tsv}", args.out_dir)

    # Quick disease rollup
    disease_totals: Dict[str, Dict[str, float]] = defaultdict(
        lambda: {"n_b": 0, "n_nb": 0, "real": 0.0}
    )
    for s in result.per_sample_stats.values():
        d = s.disease or "unknown"
        disease_totals[d]["n_b"] += s.n_b_cells
        disease_totals[d]["n_nb"] += s.n_nonb_cells
        disease_totals[d]["real"] += s.total_real
    logger.info("Per-disease rollup:")
    for d, t in sorted(disease_totals.items()):
        per_10k = t["real"] / t["n_b"] * 1e4 if t["n_b"] else 0
        logger.info("  %s: %d B cells, %.1f real, %.2f per 10k", d, int(t["n_b"]), t["real"], per_10k)

    return 0


if __name__ == "__main__":
    sys.exit(main())
