"""Composition precision filter for T3 calls: latency programme vs lytic debris.

WHY THIS EXISTS
===============
The v10 caller had never had a measured false-positive rate until the in-silico
spike-in ladder (``tools/make_spikein_ladder.py``). On that ladder -- 4 samples
x 20,000 barcodes, positives built from the EBV profile of a real infected LCL2
cell, negatives built from the profile of a real EMPTY DROPLET placed on a
barcode given a real cell's host depth -- the caller scores:

    sample        truth+   TP   FP   recall     FPR   precision
    SPIKE0             0    0   28      n/a  0.140%       0.0%
    SPIKE0p001        20   10   25    50.0%  0.125%      28.6%
    SPIKE0p01        200  116   26    58.0%  0.131%      81.7%
    SPIKE0p05      1,000  549   31    54.9%  0.163%      94.7%

13-16 false positives per 10,000 B cells. Expected biological prevalence is
1-30 EBV+ per 10,000. **At real prevalence the false positives match or exceed
the true ones**, which is why the 0.1% rung -- the only rung anywhere near a
patient sample -- reads 28.6% precision.

THE FALSE POSITIVES ARE NOT BULK AMBIENT
----------------------------------------
That is the finding this module is built on, and it is why moving a threshold
could never have fixed the problem. The heavy empty droplets that get called
are a SECOND, compositionally distinct ambient mode: late/early lytic
replication and structural transcripts (BLLF1 10.4%, BKRF3 7.1%, BLRF2 4.1%,
BMRF1, BALF2) with near-zero EBNA-LP (0.6% vs 16.7% in bulk ambient), EBNA2
(0.4% vs 6.1%), EBNA1 (0.3% vs 3.4%) and BART (0.6% vs 3.4%). Cosine between
the heavy-empty composition and the bulk-ambient composition is 0.386; heavy
empty vs cells 0.52; light empty vs cells 0.80. The caller fits its ambient
null on the bulk soup, so lytic-burst debris reads as "different from the null"
and gets called. The null is wrong, not the threshold.

So the discriminating quantity is a RATIO, not any amount. Measured over the
785 baseline calls (675 TP / 110 FP):

    axis                          TP median   FP median
    latency UMI                        10          7
    late/structural-lytic UMI           3         21     <-- 7x
    total UMI (EBER excluded)          17         48
    frac_latency                     0.625      0.321
    log2((lat+.5)/(late+.5))        +1.585     -0.391

Every monotone AMOUNT axis is INVERTED on this data (AUC below 0.5): total
molecules 0.421, total reads 0.395, fold-over-expected 0.400. The false
positives are LARGER than the true positives. Host depth is dead by
construction and measures dead (matched AUC 0.496), which is the ladder's
built-in trap control passing.

THE RULE
--------
Two clauses, both on quantities the caller already holds at STEP 5c:

  1. ``log2((latency_umi + 0.5) / (late_lytic_umi + 0.5)) >= 0``
     -- latency must at least match late/structural lytic.
  2. ``>= 2 distinct latency loci``, BART ORFs collapsed to one
     -- one gene alone is what ambient concentration looks like; a
     transcriptional programme lights up more than one locus.

Measured on the ladder, as a post-filter on the 785 calls:

    rule                                    TP    FP   recall   FPR/10k
    baseline, no filter                    675   110    55.3%     13.96
    clause 1 only                          627    43    51.4%      5.46
    clause 2 only (with clause 1 relaxed)    -     -        -         -
    BOTH (shipped default)                 593    22    48.6%      2.79

Per rung, before -> after:

    sample        truth+   recall            FPR                precision
    SPIKE0             0   n/a               0.140% -> 0.035%   n/a
    SPIKE0p001        20   50.0% -> 40.0%    0.125% -> 0.010%   28.6% -> 80.0%
    SPIKE0p01        200   58.0% -> 53.0%    0.131% -> 0.025%   81.7% -> 95.5%
    SPIKE0p05      1,000  54.9% -> 47.9%    0.163% -> 0.042%   94.7% -> 98.4%

FPR falls 5.0x; recall falls 1.14x.

IT IS NOT A MOVED THRESHOLD
---------------------------
The control that matters: cap the false-positive rate at this rule's own FPR
and ask how much recall a SINGLE axis can buy by thresholding, on the same
785 calls.

    cap FPR <= 2.793/10k     recall
    ---------------------    ------
    obs_latency                 7.6%
    obs_total                   2.1%
    latency UMI                 2.9%
    fold_over_expected          1.9%
    host depth (ncount)        16.3%   (chance-cut, see below)
    n latency loci              1.2%
    frac_latency               21.0%
    log2(lat/late) alone       34.7%
    THIS RULE                  48.6%

Note the false-positive set is only 44 distinct donor droplets, so any single
cut at low FPR is noisy -- ``ncount``'s 16.3% is a lucky cut on a handful of
donors, not a real axis (its molecule-count-matched AUC is 0.496). Even taking
it at face value, the composition rule recovers 3x more.

WHY ``late`` AND NOT ALL LYTIC
------------------------------
Measured; the wider denominators are strictly worse:

    denominator                        TP    FP   recall
    late/structural only (44 genes)   593    22    48.6%
    late + early                      532    22    43.6%
    all lytic (incl. IE)              526    20    43.1%
    everything non-latency non-EBER   526    20    43.1%

Biologically consistent: a genuinely reactivating INFECTED cell transcribes
immediate-early and early genes (BZLF1/BRLF1/BHLF1/BMRF1/BALF2); what leaks
out of a cell that has already burst is dominated by the late/structural
capsid, tegument and glycoprotein ORFs. Charging a cell for its own IE/early
transcription would punish real lytic infections.

Leave-one-gene-out over the 44-gene late list: TP stays in 593-601 and FP in
22-31. Only BLLF1 moves it materially (FP 22 -> 31). The rule does not hinge
on getting one name right.

WHAT THIS FILTER CANNOT DO
--------------------------
The 22 surviving false positives are the measured hard floor. Eight of them are
3-4 UMI droplets whose evidence is 100% latency across 2 loci; NOTHING in a UMI
pickle distinguishes those from a real latency-I cell. Only splice-junction or
terminal-repeat episome evidence can touch them.

An honest caveat that this ladder CANNOT resolve: a fully lytic cell shuts down
host transcription and would look like a low-depth droplet carrying a
lytic-heavy EBV profile. Some of the 24 class-A "false positives" could be real
lytic infections that Seurat QC discarded. If so, this filter buys its FPR
partly by discarding real lytic cells. A host-transcriptome check on those
donor barcodes would settle it; until then, ``precision_filter: false`` is the
setting for anyone whose question is about lytic reactivation rather than the
latent reservoir.

DEGRADING SAFELY
----------------
The composition question needs both sides annotated. A targeted-capture panel
(TWIST) annotates a handful of latency genes and no structural ORFs; asking a
latency-vs-late ratio there would silently zero the sample, and that failure
mode has cost this project a cohort before. ``reference_supports_filter``
therefore FAILS OPEN: unless the reference carries at least
``MIN_LATE_LYTIC_GENES_IN_REFERENCE`` late/structural genes AND at least 2
distinct latency loci, the filter does not run at all and says so in
``summary.json``.
"""
from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

logger = logging.getLogger(__name__)

__all__ = [
    "BART_ORFS",
    "EBER_GENES",
    "IMMEDIATE_EARLY_GENES",
    "LATE_LYTIC_GENES",
    "LATENCY_LOCUS_GENES",
    "MIN_LATE_LYTIC_GENES_IN_REFERENCE",
    "MIN_LATENCY_LOCI_IN_REFERENCE",
    "BarcodeComposition",
    "PrecisionFilterConfig",
    "PrecisionFilterReport",
    "apply_precision_filter",
    "barcode_composition",
    "latency_locus",
    "reference_supports_filter",
]

#: RPMS1/A73/BARF0 are three ORFs on ONE spliced BART primary transcript --
#: A73's fourth exon sits entirely inside the BARF0 block. Annotating them
#: separately credited one molecule to two genes (7.7% of one primary-cell library's
#: BART-region molecules, 1.2% of LCL2's). They collapse to a single locus here so that
#: "N distinct latency transcripts" cannot be satisfied by one transcript.
BART_ORFS: Tuple[str, ...] = ("BART", "RPMS1", "A73", "BARF0")

#: EBER1/EBER2 are Pol III, invisible to poly-dT, a bulk amplicon in most
#: samples of this estate, and the single strongest ambient magnet in the
#: genome. Excluded from per-cell evidence by policy, so they move neither
#: side of the ratio and are not counted as a latency locus.
EBER_GENES: Tuple[str, ...] = ("EBER1", "EBER2")

#: Latency genes -> locus label. Every GTF spelling this estate has produced is
#: listed, because the caller's own default panel asks for `EBNA-LP_exon` while
#: the corrected GTF names the gene `EBNA-LP_locus` -- so the panel has been
#: SILENTLY missing EBNA-LP, which is the single largest latency contributor
#: (16.7% of ambient molecules, 9.8% of infected-cell molecules) and one of the
#: most depleted genes in the false-positive source (0.6%). `EBNA3A` is in the
#: GTF and not in the panel at all, and is 6.7% of false-positive molecules.
#: This module deliberately does NOT inherit the caller's panel, so it does not
#: inherit that blind spot. Only one naming scheme exists in any single GTF, so
#: the union never double-counts.
LATENCY_LOCUS_GENES: Dict[str, str] = {
    "BYRF1_EBNA2": "EBNA2",
    "EBNA2": "EBNA2",
    "EBNA1": "EBNA1",
    "EBNA-LP_locus": "EBNA-LP",
    "EBNA-LP_exon": "EBNA-LP",
    "EBNA-LP": "EBNA-LP",
    "EBNA3A": "EBNA3A",
    "EBNA3B": "EBNA3B",
    "EBNA3C": "EBNA3C",
    "LMP1": "LMP1",
    "LMP2A": "LMP2A",
    "LMP2B": "LMP2B",
    **{orf: "BART" for orf in BART_ORFS},
}

#: Late / structural kinetic class: capsid, tegument, glycoproteins, packaging.
#: Assigned A PRIORI from EBV kinetics, never fitted to the false-positive set,
#: so the separation this list produces is not circular. Immediate-early
#: (BZLF1/BRLF1) and early replication genes (BHLF1, BMRF1, BALF2, BALF5,
#: BSLF1, BBLF4, ...) are deliberately NOT here: a real infected cell entering
#: lytic transcribes those itself, and charging it for them costs 61 true
#: positives for no false-positive gain (see module docstring).
LATE_LYTIC_GENES: frozenset = frozenset({
    "BcLF1", "BLLF1", "BALF4", "BXLF2", "BFRF3", "BDLF1", "BNRF1",
    "BLRF2", "BDLF3", "BDLF3.5", "BILF2", "BKRF2", "BVRF2", "BdRF1",
    "BBRF1", "BBRF2", "BBRF3", "BDLF2", "BFLF1", "BcRF1", "BOLF1",
    "BPLF1", "BGRF1_BDRF1", "BXRF1", "BVLF1", "BDLF4", "BGLF1",
    "BTRF1", "BFRF2", "BFRF1A", "BLRF1", "BORF1", "BLLF2", "BGLF3.5",
    "BKRF4", "BMRF2", "BZLF2", "BNLF2a", "BNLF2b", "BILF1", "BCRF1",
    "BARF1", "LF1", "BGLF2",
})

#: Immediate-early lytic switch genes. BZLF1 and BRLF1 are transcribed by the
#: cell that is reactivating; they are not what leaks out of one that already
#: burst. Measured on the ladder, among the 170 calls this filter removes:
#: the 82 removed TRUE positives carry up to 258 IE UMIs (median 6 among those
#: with any), while the 88 removed FALSE positives top out at 3. Used only by
#: the opt-in `lytic_programme_umi` exemption; see that field's docstring for
#: why it does not ship on by default.
IMMEDIATE_EARLY_GENES: frozenset = frozenset({"BZLF1", "BRLF1"})

#: A reference annotating fewer late/structural ORFs than this cannot answer
#: "is this a latency programme or burst debris?", so the filter stands down
#: rather than zeroing the sample. Five is deliberately low: the point is to
#: distinguish "whole-genome reference" from "13-gene capture panel", not to
#: demand completeness.
MIN_LATE_LYTIC_GENES_IN_REFERENCE: int = 5

#: The loci clause is unsatisfiable if the reference cannot express 2 distinct
#: latency loci in the first place.
MIN_LATENCY_LOCI_IN_REFERENCE: int = 2


def latency_locus(gene: str) -> Optional[str]:
    """Return the latency locus a gene belongs to, or None if it is not latency.

    Args:
        gene: Gene name as it appears in the reference GTF.

    Returns:
        Locus label (BART ORFs collapse to ``"BART"``), or None.
    """
    return LATENCY_LOCUS_GENES.get(gene)


@dataclass(frozen=True)
class PrecisionFilterConfig:
    """Thresholds for the composition filter.

    Attributes:
        enabled: Master switch. False makes `apply_precision_filter` an identity.
        min_log2_latency_over_late: Clause 1. 0.0 means "latency must at least
            match late/structural lytic". Measured sweep on the ladder:
            -0.5 -> 637 TP / 62 FP, 0.0 -> 627/43, +0.5 -> 574/39, +1.0 -> 490/29.
        min_latency_loci: Clause 2, BART counted once. 2 is the shipped value:
            it removes 34 of 675 true positives and 21 of 43 remaining false
            positives, which is the most non-proportional cut available.
        min_latency_umi: OPTIONAL amount floor, default OFF. On the ladder it is
            nearly free (recall 48.6 -> 47.9%, FPR 2.79 -> 1.02/10k at a value of
            5) because every ladder positive is a real latency-III LCL2 cell
            carrying a high load. It would NOT be free on patient data: it
            deletes exactly the 3-5 UMI latency-0/I reservoir cells this caller
            exists to find. Turn it on only when the question is "how many
            high-load infections", never "is the reservoir there".
        lytic_programme_umi: OPTIONAL exemption, default OFF. A barcode carrying
            at least this many immediate-early (BZLF1/BRLF1) UMIs skips the two
            composition clauses, on the argument that a cell driving its own
            lytic switch is a real infection even though its transcriptome looks
            like debris.

            MEASURED, and read the caveat. On the ladder at a value of 5 it
            recovers 23 true positives (recall 48.6 -> 50.5%) at an unchanged
            FPR of 2.79/10,000, because no removed false positive carries more
            than 3 IE UMIs. On the real LCL2 run it rescues 18 of the 62 calls
            the filter removes, 29 of which the caller had labelled
            `Lat_III_Lytic` -- i.e. genuine lytic LCL cells.

            CAVEAT, and it is why this is off: the threshold was chosen on the
            same 44 false-positive donor droplets it is scored against, so 5 is
            fitted, not validated. It needs an independent ladder before it
            becomes a default. Until then it is the honest middle setting for
            anyone whose sample really does contain reactivating cells.
    """

    enabled: bool = True
    min_log2_latency_over_late: float = 0.0
    min_latency_loci: int = 2
    min_latency_umi: int = 0
    lytic_programme_umi: int = 0


@dataclass(frozen=True)
class BarcodeComposition:
    """The composition summary of one barcode's EBV UMI counts.

    Attributes:
        latency_umi: UMIs on latency genes (EBER excluded).
        late_lytic_umi: UMIs on late/structural lytic ORFs.
        n_latency_loci: Distinct latency loci with >=1 UMI, BART counted once.
        log2_latency_over_late: ``log2((latency + 0.5) / (late + 0.5))``. The
            0.5 pseudocount keeps the statistic finite when either side is zero
            and is the same one the axis was measured with.
        immediate_early_umi: UMIs on BZLF1/BRLF1. Only consulted by the opt-in
            `lytic_programme_umi` exemption.
    """

    latency_umi: float
    late_lytic_umi: float
    n_latency_loci: int
    log2_latency_over_late: float
    immediate_early_umi: float = 0.0

    def passes(self, cfg: PrecisionFilterConfig) -> bool:
        """True if this barcode looks like a latency programme, not debris."""
        if self.latency_umi < cfg.min_latency_umi:
            return False
        if (cfg.lytic_programme_umi > 0
                and self.immediate_early_umi >= cfg.lytic_programme_umi):
            # A cell driving its own lytic switch. Exempt from the composition
            # clauses; see PrecisionFilterConfig.lytic_programme_umi, including
            # why this is off by default.
            return True
        if self.log2_latency_over_late < cfg.min_log2_latency_over_late:
            return False
        if self.n_latency_loci < cfg.min_latency_loci:
            return False
        return True


def barcode_composition(counts: Mapping[str, float]) -> BarcodeComposition:
    """Summarise one barcode's ``{gene: umi_count}`` map.

    Genes are consumed as the caller already has them: exon-level, strand-aware,
    smallest-containing-feature assignments made by the pickle builder. Nothing
    here re-derives a gene from a coordinate span -- LMP2A's min/max span is
    166,556 bp because its exons wrap the terminal repeat, so span-based
    assignment is never correct.

    Args:
        counts: ``{gene_name: umi_count}`` for one barcode.

    Returns:
        A `BarcodeComposition`.
    """
    latency = 0.0
    late = 0.0
    immediate_early = 0.0
    loci: Set[str] = set()
    for gene, n in counts.items():
        if n <= 0:
            continue
        locus = LATENCY_LOCUS_GENES.get(gene)
        if locus is not None:
            latency += float(n)
            loci.add(locus)
        elif gene in LATE_LYTIC_GENES:
            late += float(n)
        elif gene in IMMEDIATE_EARLY_GENES:
            immediate_early += float(n)
    return BarcodeComposition(
        latency_umi=latency,
        late_lytic_umi=late,
        n_latency_loci=len(loci),
        log2_latency_over_late=math.log2((latency + 0.5) / (late + 0.5)),
        immediate_early_umi=immediate_early,
    )


def reference_supports_filter(genes: Iterable[str]) -> Tuple[bool, str]:
    """Can this reference answer the latency-vs-late-lytic question at all?

    FAILS OPEN by design. A targeted-capture panel has no structural ORFs; a
    latency-only reference has no denominator. Running the filter there would
    silently drop such a sample to zero calls, which is the specific failure
    mode this project has already paid for once.

    Args:
        genes: Gene names discovered in the reference / pickle.

    Returns:
        ``(supported, reason)``. ``reason`` is always populated; when supported
        it names what was found, when not it names what was missing.
    """
    gene_set = set(genes)
    n_late = len(gene_set & LATE_LYTIC_GENES)
    n_loci = len({LATENCY_LOCUS_GENES[g] for g in gene_set if g in LATENCY_LOCUS_GENES})

    if n_late < MIN_LATE_LYTIC_GENES_IN_REFERENCE:
        return False, (
            f"reference annotates only {n_late} late/structural lytic genes "
            f"(need {MIN_LATE_LYTIC_GENES_IN_REFERENCE}); with no lytic "
            f"denominator the latency-vs-late-lytic ratio is undefined, so the "
            f"precision filter stands down rather than zeroing the sample"
        )
    if n_loci < MIN_LATENCY_LOCI_IN_REFERENCE:
        return False, (
            f"reference annotates only {n_loci} distinct latency loci "
            f"(need {MIN_LATENCY_LOCI_IN_REFERENCE}); the >=2-loci clause is "
            f"unsatisfiable, so the precision filter stands down rather than "
            f"zeroing the sample"
        )
    return True, f"{n_late} late/structural lytic genes, {n_loci} latency loci"


@dataclass(frozen=True)
class PrecisionFilterReport:
    """What the filter did, for `summary.json` and for a human reading stdout.

    Attributes:
        applied: False when disabled or when the reference cannot support it.
        reason: Why, in words. Always populated.
        n_examined: Calls the filter looked at.
        n_removed: Calls it removed.
        n_skipped_no_counts: Calls with no entry in the UMI pickle (splice-only
            or externally rescued). Never removed -- the filter has nothing to
            say about them.
        per_sample_before / per_sample_after: Call counts per sample.
        samples_zeroed: Samples that had calls before and none after. Reported
            loudly; NOT auto-restored, because silently reinstating the calls a
            filter just rejected would be worse than the zero.
        config: The thresholds that were in force.
    """

    applied: bool
    reason: str
    n_examined: int = 0
    n_removed: int = 0
    n_skipped_no_counts: int = 0
    per_sample_before: Dict[str, int] = field(default_factory=dict)
    per_sample_after: Dict[str, int] = field(default_factory=dict)
    samples_zeroed: List[str] = field(default_factory=list)
    #: [((sample, barcode), reason)] for every removed call. A COUNT alone
    #: makes the filter unauditable: on one hybrid-capture library it removed most of the
    #: FDR-passing calls, and without this list those could only be
    #: recovered by re-running the whole library with the filter disabled.
    #: They are not uniformly false positives -- ambient lytic debris and
    #: genuinely lytic cells both land here, and the filter cannot tell them
    #: apart. The user has to be able to.
    removed: List[Tuple[Tuple[str, str], str]] = field(default_factory=list)
    config: Optional[PrecisionFilterConfig] = None

    def to_dict(self) -> Dict[str, object]:
        """JSON-serialisable view for `summary.json`."""
        cfg = self.config or PrecisionFilterConfig()
        return {
            "applied": self.applied,
            "reason": self.reason,
            "n_examined": self.n_examined,
            "n_removed": self.n_removed,
            "n_skipped_no_counts": self.n_skipped_no_counts,
            "per_sample_before": dict(self.per_sample_before),
            "per_sample_after": dict(self.per_sample_after),
            "samples_zeroed": list(self.samples_zeroed),
            "removed": [{"cell": f"{s}_{bc}", "sample": s, "barcode": bc,
                         "reason": why} for (s, bc), why in self.removed],
            "config": {
                "enabled": cfg.enabled,
                "min_log2_latency_over_late": cfg.min_log2_latency_over_late,
                "min_latency_loci": cfg.min_latency_loci,
                "min_latency_umi": cfg.min_latency_umi,
                "lytic_programme_umi": cfg.lytic_programme_umi,
            },
        }


def _removal_reason(comp, cfg, counts) -> str:
    """Why this call failed, in words a reader can act on.

    Names the dominant late-lytic genes when that is the cause, because
    "late-lytic dominant" alone does not let anyone judge whether the cell is
    ambient burst debris or a real lytic reactivation.
    """
    reasons = []
    if comp.log2_latency_over_late < cfg.min_log2_latency_over_late:
        top = sorted(((v, g) for g, v in counts.items() if g in LATE_LYTIC_GENES),
                     reverse=True)[:3]
        genes = ",".join(g for _, g in top)
        reasons.append(
            f"late-lytic dominant (log2 latency/late "
            f"{comp.log2_latency_over_late:.2f} < "
            f"{cfg.min_log2_latency_over_late}; top late: {genes or 'n/a'})")
    if comp.n_latency_loci < cfg.min_latency_loci:
        reasons.append(
            f"only {comp.n_latency_loci} latency locus/loci "
            f"(need {cfg.min_latency_loci})")
    return "; ".join(reasons) or "failed composition test"


def apply_precision_filter(
    called: Iterable[Tuple[str, str]],
    counts_of: Callable[[Tuple[str, str]], Optional[Mapping[str, float]]],
    cfg: PrecisionFilterConfig,
    reference_genes: Sequence[str],
) -> Tuple[Set[Tuple[str, str]], PrecisionFilterReport]:
    """Drop calls whose EBV composition is lytic debris rather than latency.

    Args:
        called: ``(sample, barcode)`` keys currently called.
        counts_of: Callable returning ``{gene: umi_count}`` for a key, or None
            when the barcode has no entry in the UMI pickle.
        cfg: Thresholds.
        reference_genes: Gene names discovered in the reference.

    Returns:
        ``(kept_keys, report)``. ``kept_keys`` is a NEW set; the input is not
        mutated.
    """
    called_set: Set[Tuple[str, str]] = set(called)
    before: Dict[str, int] = {}
    for sample, _ in called_set:
        before[sample] = before.get(sample, 0) + 1

    if not cfg.enabled:
        return called_set, PrecisionFilterReport(
            applied=False,
            reason="disabled by configuration (precision_filter: false)",
            n_examined=0,
            per_sample_before=before,
            per_sample_after=dict(before),
            config=cfg,
        )

    supported, reason = reference_supports_filter(reference_genes)
    if not supported:
        logger.warning("precision filter NOT applied: %s", reason)
        return called_set, PrecisionFilterReport(
            applied=False,
            reason=reason,
            n_examined=0,
            per_sample_before=before,
            per_sample_after=dict(before),
            config=cfg,
        )

    kept: Set[Tuple[str, str]] = set()
    removed: List[Tuple[Tuple[str, str], str]] = []
    n_skipped = 0
    for key in called_set:
        counts = counts_of(key)
        if not counts:
            # No UMI evidence in the pickle at all: a splice-only or otherwise
            # externally rescued call. The composition test does not apply.
            n_skipped += 1
            kept.add(key)
            continue
        comp = barcode_composition(counts)
        if comp.passes(cfg):
            kept.add(key)
        else:
            removed.append((key, _removal_reason(comp, cfg, counts)))

    after: Dict[str, int] = {s: 0 for s in before}
    for sample, _ in kept:
        after[sample] = after.get(sample, 0) + 1
    zeroed = sorted(s for s in before if before[s] > 0 and after.get(s, 0) == 0)
    for s in zeroed:
        logger.warning(
            "precision filter removed EVERY call in sample %s (%d -> 0). "
            "Re-run with precision_filter: false to see them; a sample whose "
            "entire EBV signal is late/structural lytic is either burst debris "
            "or a lytic reactivation this filter cannot tell apart.",
            s, before[s],
        )

    return kept, PrecisionFilterReport(
        applied=True,
        reason=reason,
        n_examined=len(called_set),
        n_removed=len(called_set) - len(kept),
        n_skipped_no_counts=n_skipped,
        per_sample_before=before,
        per_sample_after=after,
        samples_zeroed=zeroed,
        removed=removed,
        config=cfg,
    )
