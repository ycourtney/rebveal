"""THE answer file: `ebv_positive_cells.csv`.

WHY THIS EXISTS
---------------
A run currently emits `positive_cells.csv`, `summary.json`, two
`latency_composition_*.csv`, `rebveal_diagnostics.json` and
`rebveal_metadata.csv`, and a user who did not build the tool cannot tell which
one answers "which cells are EBV+".

Worse, the same library yields three defensible numbers -- on one hybrid-capture library:

    the B cells carrying any EBV signal
    the roughly one third of those that passed T3 (FDR-controlled significance)
    the roughly one fifth of THOSE that survived the composition precision
    filter  <- what got written

The written number was the most aggressive of the three, and the cells it
dropped were recorded only as a count. Someone asking "is this cohort EBV+?"
had to know the tiering scheme to get an answer, and could not recover the
lytic cells without re-running the library.

THE SHAPE
---------
One row per candidate. `call` says how much to trust it; `why` says on what
grounds. The default answer is `call == "high"`; nothing is hidden, so a lytic
question is answerable from the same file.

A header block carries the headline count AND the caveats that make it
quotable or not -- because a rate whose caveat lives in another document gets
quoted without it.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

__all__ = ["write_primary_output", "PrimaryRow",
           "caveats_from_threshold_reports",
           "zero_ebv_caveats",
           "decoy_from_threshold_reports",
           "nonb_tested_from_threshold_reports",
           "untested_zero_upper_bound"]


class PrimaryRow(dict):
    """One candidate cell. A dict so callers can add columns freely."""


#: Column order. `cell_id`, `call` and `why` come first because they are what a
#: reader needs; the numeric evidence follows for anyone checking the work.
COLUMNS = [
    "cell_id", "sample", "barcode", "call", "latency_program", "why",
    "n_ebv_umi", "n_latency_umi", "n_latency_loci", "fdr", "tier",
]


#: Reported alongside the call, because a single number cannot carry this.
#: Measured on one hybrid-capture library, the per-10,000 rate falls more than
#: tenfold down the ladder from "any EBV molecule" to high confidence. The
#: >=2 UMI rung reproduces the rate an independent caller gave for the same
#: library, which is why it stays: the two were never in conflict, they
#: answered different questions.
#:
#: The EBV UMI distribution is BIMODAL -- on that library, a mode at 1-3 UMI, a
#: sparse valley at 4-9, then a second mode at >=10. The >=10 rung is the first that sits
#: comfortably above the expected false-positive count AND is where the data
#: separates on its own, with no threshold chosen by anyone.
_UMI_LADDER: tuple = (1, 2, 3, 5, 10)


def _evidence_ladder(rows: Sequence[Dict], n_bcells: Optional[int]) -> List[str]:
    """Cells and rate at each evidence bar, plus total EBV UMI.

    Requires that `rows` contains EVERY barcode carrying EBV evidence, not only
    the called ones -- otherwise the top rungs are silently truncated and the
    ladder reads as though the weak evidence did not exist.
    """
    umis = sorted((int(r.get("n_ebv_umi") or 0) for r in rows), reverse=True)
    umis = [u for u in umis if u > 0]
    if not umis:
        return ["#   no cell carries any EBV molecule"]
    out = [f"#   total EBV UMI across all reported cells: {sum(umis):,}",
           "#   evidence ladder (every rung is reported; pick one and say which):"]
    for k in _UMI_LADDER:
        n = sum(1 for u in umis if u >= k)
        rate = f"{10000.0 * n / n_bcells:>8.2f} per 10K" if n_bcells else "  (no denominator)"
        out.append(f"#     >={k:<3} EBV UMI : {n:>6,} cells  {rate}")
    return out


def decoy_from_threshold_reports(threshold_reports) -> Dict:
    """This run's OWN false-positive measurement, pooled over its samples.

    `calibrate_threshold` scores the non-B cells as known negatives -- they are
    the run's built-in decoy. When it succeeds it records how many of them the
    chosen threshold flagged (`n_fp`) out of how many it could test (`n_nonb`).
    That is a measurement of THIS substrate at THIS operating point, and it is
    the only false-positive number a run is entitled to quote about itself.

    When too few non-B cells carry EBV signal the calibration falls back and
    records no counts. That is reported as `calibrated: False` rather than
    silently omitted, because "we could not measure it" and "we measured zero"
    are opposite claims.

    `n_nonb` is every non-B cell in the denominator; `n_nonb_tested` is how
    many of them carried enough viral signal for the per-cell test to run at
    all. Since 1.17.2 counted zero-signal non-B cells as the true negatives
    they are, a patient library calibrates with `n_nonb` in the thousands and
    `n_nonb_tested == 0` -- nothing was tested, so its zero bounds the rate
    without measuring it. Both numbers are needed to tell those apart, and
    `tested_known` is False for a report predating the field, where neither
    claim can be made.

    Args:
        threshold_reports: `{sample: report}` as built by the caller; each
            report is keyed by threshold with a `_selection` entry naming the
            chosen one.

    Returns:
        `{"calibrated": bool, "n_fp": int, "n_nonb": int, "n_nonb_tested": int,
        "tested_known": bool, "samples": [str]}`. The counts are summed over
        the samples that calibrated.
    """
    out = {"calibrated": False, "n_fp": 0, "n_nonb": 0, "n_nonb_tested": 0,
           "tested_known": True, "samples": []}
    if not isinstance(threshold_reports, dict):
        return out
    for sample, rep in sorted(threshold_reports.items()):
        rep = rep or {}
        sel = (rep.get("_selection") or {}).get("selected")
        chosen = (rep.get(sel) or {}) if sel is not None else {}
        if chosen.get("status") != "calibrated":
            continue
        if chosen.get("n_fp") is None or chosen.get("n_nonb") is None:
            continue
        out["calibrated"] = True
        out["n_fp"] += int(chosen["n_fp"])
        out["n_nonb"] += int(chosen["n_nonb"])
        tested = chosen.get("n_nonb_tested")
        if tested is None:
            out["tested_known"] = False
        else:
            out["n_nonb_tested"] += int(tested)
        out["samples"].append(str(sample))
    return out


def nonb_tested_from_threshold_reports(threshold_reports) -> Dict:
    """`{sample: n_nonb_tested}` at each sample's chosen threshold.

    This is what lets a reader of `summary.json` alone separate "we flagged
    none of 1,252 known negatives" from "none of those 1,252 carried a
    molecule, so none of them was ever tested".

    The key is the CHOSEN THRESHOLD's own `status`, not the selection's
    `calibrated` flag, and the two differ: under
    `how == "fallback_strictest_calibrated"` the selection reports
    `calibrated: False` (no threshold met the FP target) while the threshold it
    clamped to has `status: "calibrated"` and a real tested count. Reporting
    that count is right -- negatives WERE tested there -- so this field can be
    a number on a sample whose `threshold_calibrated` is False. `None` means
    the chosen threshold produced no calibrated report at all (`no_data`,
    `too_few_nonb`, `too_few_nonb_for_glm`), or the report predates the field.
    """
    out: Dict = {}
    if not isinstance(threshold_reports, dict):
        return out
    for sample, rep in threshold_reports.items():
        rep = rep or {}
        sel = (rep.get("_selection") or {}).get("selected")
        chosen = (rep.get(sel) or {}) if sel is not None else {}
        tested = chosen.get("n_nonb_tested") if chosen.get("status") == "calibrated" else None
        out[str(sample)] = None if tested is None else int(tested)
    return out


def untested_zero_upper_bound(n: int) -> float:
    """Upper limit of the exact 95% Clopper-Pearson interval for 0 of `n`.

    With zero events the interval's upper limit collapses to the closed form
    `1 - 0.025**(1/n)`, so no scipy is needed here and the number in the answer
    file is exact rather than an approximation. 0 of 1,252 bounds the rate at
    0.294%.

    This is the TWO-SIDED 95% interval's upper limit, equivalently a one-sided
    97.5% bound, and not the laxer one-sided 95% bound `1 - 0.05**(1/n)`
    (0.239% for the same n). The looser number is the deliberate choice: the
    whole point of the line is to stop an untested zero reading as a measured
    specificity, so it should not understate what the run failed to exclude.
    """
    n = int(n)
    if n <= 0:
        return 1.0
    return 1.0 - 0.025 ** (1.0 / n)


def _false_positive_lines(n_bcells: Optional[int],
                          decoy: Optional[Dict]) -> List[str]:
    """The false-positive block, with the provenance of every number stated.

    This used to print one line -- the cohort constant from
    `_detection_floor` -- with no indication that it came from somewhere else.
    On an EBER library it read `expected false positives ... 30-37 cells`
    eleven lines under `HIGH-CONFIDENCE EBV+ CELLS: 11`, which invites the
    conclusion that the 11 are noise. Those two numbers are not comparable:
    the constant was measured on a different substrate at a different
    operating point, and that run's own decoy found no false positives at all.

    The run's own measurement now leads when it exists, the imported constant
    is labelled as imported, and a run that could not measure its own rate
    says so instead of borrowing one silently.
    """
    if not n_bcells:
        return []
    out: List[str] = []
    decoy = decoy or {}
    # `n_fp` is in the guard because the untested wording hard-codes a zero
    # numerator. A report claiming a flagged negative it never tested is
    # self-contradictory and `calibrate_threshold` cannot emit one (`n_fp`
    # counts BH hits among the testable cells, so an empty testable set gives
    # 0). If one ever arrives, fall through and print the counts it states
    # rather than narrate a zero it does not have.
    _untested = (decoy.get("tested_known") is True
                 and not decoy.get("n_nonb_tested")
                 and not decoy.get("n_fp"))
    if decoy.get("calibrated") and decoy.get("n_nonb") and _untested:
        # 1.17.2: the denominator is every non-B cell, including the ones with
        # no viral molecule. When NONE of them has one, the per-cell test had
        # no opportunity to produce a false positive, so "0 of N = 0.00%"
        # would read as a measurement of specificity that was never made. The
        # bound is real; the measurement is not.
        n_nonb = int(decoy["n_nonb"])
        bound = untested_zero_upper_bound(n_nonb)
        out.append(
            f"#   false positives NOT TESTED in this run: 0 of {n_nonb:,} non-B "
            f"cells (known negatives) were flagged, but none of them carried a "
            f"single viral molecule, so the per-cell test never fired on a "
            f"negative.")
        at_most = bound * n_bcells
        cells = ("fewer than 1" if at_most < 1 else f"at most about {at_most:.0f}")
        out.append(
            f"#     That BOUNDS the rate at <={bound:.2%} (exact "
            f"Clopper-Pearson 95% upper limit for 0 of {n_nonb:,}), which is "
            f"{cells} of {n_bcells:,} B cells. It is NOT a measured 0.00%: an "
            f"untested zero and a measured zero are different claims.")
    elif decoy.get("calibrated") and decoy.get("n_nonb"):
        n_fp, n_nonb = int(decoy["n_fp"]), int(decoy["n_nonb"])
        rate = n_fp / n_nonb
        out.append(
            f"#   false positives measured IN THIS RUN (non-B cells, known "
            f"negatives): {n_fp:,} of {n_nonb:,} = {rate:.2%} "
            f"-> ~{rate * n_bcells:.0f} expected among {n_bcells:,} B cells")
        # Deliberately NOT annotated with `n_nonb_tested`. A run that tested
        # negatives made a real measurement, and this block's wording is
        # quoted in METHODS and pinned byte-for-byte by the tests. The tested
        # count still reaches `summary.json` for every sample, so nothing is
        # hidden; it is only the untested case that needs the header to argue.
    else:
        out.append(
            "#   false positives could NOT be measured in this run: too few "
            "non-B cells carry EBV signal to estimate a rate from. That is "
            "'not measured', NOT 'measured zero'.")
    try:
        from rebveal._detection_floor import FPR_LOW, FPR_HIGH
    except ImportError:
        return out
    out.append(
        f"#   for reference only: a per-cell false-positive rate of "
        f"{FPR_LOW:.2%}-{FPR_HIGH:.2%}, measured on other libraries and not "
        f"on this run, would predict "
        f"{FPR_LOW * n_bcells:.0f}-{FPR_HIGH * n_bcells:.0f} false-positive "
        f"cells here. Those libraries were prepared and thresholded "
        f"differently, so this is NOT this run's false-positive rate. If you "
        f"compare it with the ladder above, say that it was not measured here.")
    return out


def eber_caveats(policy, check, libraries: Sequence[str] = ()) -> List[str]:
    """Caveat for an EBER policy the data could not back, or contradicts.

    `_run._assert_eber_policy_matches_data` RAISES when the per-library
    detector says EBER is genuine and the policy excludes it. But the detector
    cannot run at all on enriched / Solo.out builds, which carry no per-UMI
    read support -- and there the guard only logs a warning and proceeds.

    A warning is invisible in a long run. That is the same argument the guard
    itself uses to justify raising in its other branch, so the fact travels
    here instead: onto the file the answer is read from.

    The cost of getting this wrong is not small. On Younis 2025, realigned on
    correct substrate, excluding EBER moved the result from 23.19 to 0.43 EBV+
    B cells per 10K -- from inside the biological expectation to an apparent
    detection failure.

    Args:
        policy: The resolved `eber_policy`.
        check: `_run`'s verdict -- "verified", "acked", "unverifiable",
            "not_applicable", "amplicon_suspected", or None from a config
            that predates the key. "amplicon_suspected" is the include-side
            verdict: the policy counts EBER and a library's EBER reads look
            like a bulk amplicon.
        libraries: For "amplicon_suspected", the libraries concerned.

    Returns:
        Zero or one caveat string.
    """
    if check == "amplicon_suspected" and policy != "exclude":
        named = ", ".join(sorted(str(x) for x in libraries)) or "at least 1 library"
        return [f"eber_policy is '{policy}', but EBER looks like a BULK "
                f"AMPLICON in {named} (the per-library EBER check, run when "
                "the counts were built). EBER-based calls and every "
                "eber_candidate from those libraries are SUSPECT. One very "
                "EBER-rich cell can trip this check, so look before you drop "
                "them. Set `eber_policy: exclude` if EBER was amplified in "
                "those libraries, or `eber_policy_ack: true` to keep this "
                "policy and silence this line"]
    if policy != "exclude":
        return []
    if check == "unverifiable":
        return ["eber_policy is 'exclude' but could NOT be checked against "
                "these libraries (enriched / Solo.out builds carry no per-UMI "
                "read support, so the EBER amplicon test cannot run). If EBER "
                "is genuine signal here, this run dropped real calls, and the "
                "reported rate can be more than tenfold too low. Check whether "
                "EBER was amplified in these libraries; if it was not, rerun "
                "with `eber_policy: include`"]
    if check == "acked":
        return ["eber_policy 'exclude' was kept deliberately via "
                "eber_policy_ack despite the data suggesting otherwise"]
    return []


def zero_ebv_caveats(libraries, samples: Sequence[str]) -> List[str]:
    """Caveats for samples whose BAM carried no EBV read at all.

    The build flags these in the pickle's reference sidecar
    (`zero_ebv_reads`) and `rebveal run` logs them, but a log line is gone
    once the run is over. This file is what gets read and quoted, and for such
    a sample it said only "0 of N B cells ... no cell carries any EBV
    molecule", which reads as a negative result. No EBV read at this depth is
    undetermined: it says the virus was not sampled, never that it is absent.

    Args:
        libraries: The sidecar's `libraries` block, `{sample: {...}}`. May be
            None or empty (pre-sidecar pickles, Solo-matrix builds).
        samples: The samples THIS call covers. Sidecar entries for any other
            sample are ignored.

    Returns:
        Zero, one or two caveat strings: one for zeros on a matched reference,
        one for zeros forced through with `allow_empty` on an unmatched one.
    """
    libs = libraries or {}
    zero = [s for s in samples if (libs.get(s) or {}).get("zero_ebv_reads") is True]
    forced = [s for s in zero
              if (libs.get(s) or {}).get("zero_ebv_reference_matched") is False]
    matched = [s for s in zero if s not in forced]
    out: List[str] = []
    if matched:
        out.append(
            f"{len(matched)} of {len(samples)} sample(s) had ZERO reads on the "
            f"EBV contig ({', '.join(matched)}): the reference matched and no "
            "EBV read was sampled at this depth. For those samples the result "
            "is UNDETERMINED, NOT EBV-negative. Their 0 calls measure the "
            "sequencing depth, not the absence of virus")
    if forced:
        out.append(
            f"{len(forced)} sample(s) with zero EBV reads were forced through "
            f"with allow_empty on a reference that does NOT match the EBV "
            f"contig allowlist ({', '.join(forced)}). Their zero says nothing "
            "about EBV; fix the allowlist or the index and rebuild")
    return out


def dispersion_caveats(dispersion_source, phi=None) -> List[str]:
    """Caveat for a run whose overdispersion was ASSUMED rather than measured.

    When too few negatives carry EBV signal, `estimate_dispersion` falls back
    to `phi = MIN_PHI = 1.0` -- a Poisson null -- and records
    `dispersion_source: 'insufficient_data'`. The caller already prints a long
    warning about this, but the p-values it then produces reach
    `positive_cells.csv` looking exactly like measured ones. Combined with
    `pred_lat` sitting at its 1e-6 floor, the arithmetic yields figures like
    p = 1e-108, which is not a quotable number: it states the consequence of an
    assumption to 108 significant figures of confidence.

    It also matters that this differs BETWEEN runs. On the 20260829 EBER cohort
    every sample fell back to phi = 1.0; on a hybrid-capture cohort the same caller
    estimated a phi multiplier around 299. Those two sets of p-values are not
    on the same footing and must not be pooled or compared without saying so.

    The number is not rewritten -- it is the arithmetic the model implies, and
    silently shrinking it would be its own kind of lie. What travels with it is
    the fact that the null was assumed.

    Args:
        dispersion_source: `summary.json`'s `dispersion_source`.
        phi: The phi actually used, when known.

    Returns:
        Zero or one caveat string.
    """
    if dispersion_source != "insufficient_data":
        return []
    tail = f" (dispersion phi set to {phi:g})" if phi is not None else ""
    return ["overdispersion could NOT be measured in this run, because too "
            "few known-negative cells carry EBV signal. The significance test "
            "behind tier=T3 therefore ASSUMED a Poisson background"
            f"{tail}: background EBV counts no more variable than random "
            "sampling. If the real background (ambient EBV RNA) is more "
            "variable than that, every p-value and FDR below is too small. "
            "Very small ones (1e-100 and beyond) reflect that assumption, not "
            "the strength of the evidence. Do not compare them with a run "
            "that measured its own dispersion"]


#: Why the `eber_candidate` tier did not run, as the header says it. The
#: count on that line is then 0 because nothing was looked for, and the words
#: have to say so: "not looked for" and "none found" are different claims.
_EBER_TIER_OFF: Dict[str, str] = {
    "disabled": "tier switched off (pipeline.eber_candidates: false), so "
                "none were looked for",
    "policy": "tier off: eber_policy is exclude, so EBER is not per-cell "
              "evidence in this run",
    "policy_downweight": "tier off: eber_policy is downweight. EBER is on "
                         "the panel at a reduced weight, and only "
                         "eber_policy include switches this tier on",
    "not_on_panel": "tier off: neither EBER1 nor EBER2 is on the latency "
                    "panel of this run",
    "no_read_support": "tier could NOT run: eber_policy is include, but "
                       "these counts carry no per-UMI read support "
                       "(matrix-built), so no EBER molecule can be screened. "
                       "None were looked for, which is not the same as none "
                       "found",
    "no_samples": "tier did not run: no sample had counts to screen",
    "error": "tier could NOT run (see the run log), so none were looked for",
}


def _eber_candidate_lines(n_candidates: int,
                          eber_tier: Optional[Dict]) -> List[str]:
    """The `EBER CANDIDATES` block, directly under the rate.

    Args:
        n_candidates: Rows with `call == eber_candidate`.
        eber_tier: The caller's record of the tier: `status` ("on" or a key
            of `_EBER_TIER_OFF`), `min_latency_umi`, `unscreened_samples`, and
            `ambient` (None when it was not measured). None, from a caller
            that predates the tier, writes no block at all.

    Returns:
        Header lines. The count is the number of rows; every other number is
        one the caller measured, and a number that was not measured is
        reported as "not measured" instead of being estimated.
    """
    if eber_tier is None:
        return []
    head = f"# EBER CANDIDATES (call == eber_candidate): {n_candidates:,}"
    status = str(eber_tier.get("status"))
    if status == "policy" and eber_tier.get("eber_policy") == "downweight":
        status = "policy_downweight"
    if status != "on":
        return [f"{head} ({_EBER_TIER_OFF.get(status, _EBER_TIER_OFF['error'])})"]
    floor = eber_tier.get("min_latency_umi", 2)
    out = [head,
           f"#   B cells holding EBER below the {floor}-molecule calling "
           "floor. They were never tested against ambient, are UNCONFIRMED, "
           "and are NOT in the EBV+ count above."]
    unscreened = list(eber_tier.get("unscreened_samples") or [])
    if unscreened:
        out.append("#   tier could NOT run for " + ", ".join(unscreened)
                   + ": no per-UMI read support in those counts.")
    amb = eber_tier.get("ambient")
    if not amb or not amb.get("n_empty_droplets"):
        out.append(
            "#   ambient context: not measured. No sample has 100 or more "
            "empty droplets to count EBER in (depth-table barcodes that are "
            "not cells, with 10 or more UMIs and at most a tenth of the "
            "depth of that sample's shallowest 1% of cells).")
        return out
    n, k = int(amb["n_empty_droplets"]), int(amb["n_empty_droplets_with_eber"])
    used, total = list(amb.get("samples") or []), int(amb.get("n_samples_total") or 0)
    scope = (f" Covers {len(used)} of {total} samples ({', '.join(used)}); "
             "the others have too few empty droplets."
             if used and total > len(used) else "")
    rule = amb.get("rule") or "depth-table barcodes that are not cells"
    out.append(
        f"#   ambient context: {k:,} of {n:,} empty droplets ({rule}) hold an "
        f"EBER molecule that passes the same screen. Expected from that "
        f"rate alone among {int(amb['n_b_cells']):,} B cells: "
        f"{float(amb['expected_b_cells_with_eber']):.1f}.{scope} Context "
        f"only, this is not a test: a cell and an empty droplet don't take "
        f"up ambient RNA at the same rate.")
    return out


def _eber_policy_line(eber_policy: Optional[Dict]) -> List[str]:
    """One line: the EBER policy of this run and where it came from.

    A defaulted policy and a chosen one give different rates on the same
    library, so the file says which it was.
    """
    if not eber_policy or not eber_policy.get("policy"):
        return []
    policy, source = eber_policy["policy"], eber_policy.get("source")
    prep = eber_policy.get("library_prep")
    if source == "default" and prep:
        how = f"default for library_prep: {prep}"
    elif source == "default":
        how = "default of `rebveal call`; no policy was set"
    elif source == "cli":
        how = "set with --eber-policy"
    else:
        how = "set in the config"
    return [f"# eber_policy: {policy} ({how})"]


def _headline(n_high: int, n_other: int, n_bcells: Optional[int],
              caveats: Sequence[str], capture_enriched: bool = True,
              rows: Sequence[Dict] = (),
              decoy: Optional[Dict] = None,
              eber_tier: Optional[Dict] = None,
              eber_policy: Optional[Dict] = None,
              read_floor: Optional[Dict] = None,
              ambient_null: Optional[Dict] = None) -> List[str]:
    """Comment block: the number, then everything that qualifies it."""
    from rebveal._run_provenance import ambient_null_warning, read_floor_lines
    lines = [
        "# rebveal: EBV+ cell calls",
        f"# EBV+ CELLS (call == high): {n_high:,}"
        + (f" of {n_bcells:,} B cells" if n_bcells else ""),
    ]
    if n_bcells:
        lines.append(f"#   rate: {10000.0 * n_high / n_bcells:.2f} per 10,000 B cells")
    else:
        lines.append("#   no B-cell denominator supplied, so no rate is reported. "
                     "A PBMC total would overstate it ~8x.")
    lines.extend(_eber_candidate_lines(
        sum(1 for r in rows if r.get("call") == "eber_candidate"), eber_tier))
    # Straight after the two counts (their lines are pinned to the top) and
    # before the ladder: whether the background was assumed, and which read
    # floor the counts rest on.
    lines.extend(ambient_null_warning(ambient_null))
    lines.extend(read_floor_lines(read_floor))
    lines.extend(_evidence_ladder(rows, n_bcells))
    lines.extend(_false_positive_lines(n_bcells, decoy))
    if n_other:
        lines.append(
            f"# {n_other:,} further row(s) are NOT EBV+ calls (call is not "
            "high); see the `call` and `why` columns.")
    lines.extend(_eber_policy_line(eber_policy))
    for c in caveats:
        lines.append(f"# CAVEAT: {c}")
    lines.append("#")
    lines.append("# call=high     an EBV+ call, and a row of positive_cells.csv. Either")
    lines.append("#               tier=T3: statistically significant AND a coherent latency")
    lines.append("#               programme; or tier=splice: carries a latency-diagnostic")
    lines.append("#               splice junction, whatever the T3 test said.")
    lines.append("# call=filtered significant, but composition is late-lytic-dominant or")
    lines.append("#               single-locus. NOT necessarily false: ambient lytic debris")
    lines.append("#               and genuinely lytic cells are indistinguishable here.")
    lines.append("# call=eber_candidate  a B cell holding at least 1 EBER molecule that")
    lines.append("#               has 2 or more read pairs (more if min_reads_per_umi is")
    lines.append("#               higher; the 2 reads of one pair count once)")
    lines.append("#               and passed the UMI screen, below the calling floor. It was")
    lines.append("#               never tested, has no fdr, and is NOT counted as EBV+.")
    lines.append("#               UNCONFIRMED: 1 ambient EBER molecule in a real B cell")
    lines.append("#               looks exactly like this.")
    lines.append("# call=evidence_only  carries EBV molecules but reached no call. NOT a")
    lines.append("#               positive. Reported so the ladder above is complete and so")
    lines.append("#               you can set your own bar instead of inheriting ours.")
    lines.append("#")
    lines.append("# n_ebv_umi      distinct EBV molecules (UMIs) in the cell, any gene.")
    lines.append("# n_latency_umi  distinct molecules on the latency gene panel; a")
    lines.append("#                molecule lying in exons shared by two genes (LMP2A")
    lines.append("#                and LMP2B) counts once. Never above n_ebv_umi.")
    lines.append("#                Filled for call=high and call=eber_candidate.")
    lines.append("# n_latency_loci latency loci with at least 1 molecule, counted as")
    lines.append("#                the composition filter counts them: the BART-region")
    lines.append("#                ORFs (BART, RPMS1, A73, BARF0) are one locus and the")
    lines.append("#                EBNA-LP spellings are one locus; LMP2A and LMP2B are")
    lines.append("#                two, and EBER1/EBER2 are not counted.")
    lines.append("# fdr            false-discovery rate of the calling test (blank when")
    lines.append("#                the cell was not called on that test).")
    return lines


def write_primary_output(path, rows: Iterable[Dict], *,
                         n_bcells: Optional[int] = None,
                         caveats: Sequence[str] = (),
                         capture_enriched: bool = True,
                         decoy: Optional[Dict] = None,
                         eber_tier: Optional[Dict] = None,
                         eber_policy: Optional[Dict] = None,
                         read_floor: Optional[Dict] = None,
                         ambient_null: Optional[Dict] = None) -> int:
    """Write `ebv_positive_cells.csv`. Returns the high-confidence count.

    Args:
        rows: Candidate dicts. Missing columns are written empty rather than
            dropped, so a partial pipeline still produces a readable file.
        n_bcells: Denominator for the rate. Omitted rather than guessed when
            unknown -- a rate against an unknown denominator is worse than no
            rate.
        caveats: Statements that must travel WITH the number. An uncalibrated
            threshold belongs here, not in a separate report nobody opens.
        decoy: This run's own false-positive measurement, from
            `decoy_from_threshold_reports`. Omitted means the header says the
            rate was not measured rather than quoting the imported constant
            as though it were this run's.
        eber_tier: The caller's record of the `eber_candidate` tier (see
            `_eber_candidate_lines`). Omitted means no `EBER CANDIDATES`
            block is written.
        eber_policy: `{"policy", "source", "library_prep"}`, so the header
            can say which policy ran and whether anyone chose it. Omitted
            means no such line.
        read_floor: `_run_provenance.read_floor_record`: the read floor, its
            unit and the count substrate. Omitted means no such line.
        ambient_null: `_run_provenance.ambient_null_record`. A sample whose
            null was assumed puts a WARNING under the headline number.

    Written even when there are zero calls: an absent file reads as "the tool
    did not run", which is not the same as "no EBV+ cells were found".
    """
    rows = list(rows)
    ranking = {"high": 0, "marginal": 1, "filtered": 2, "eber_candidate": 3,
               "evidence_only": 4}
    rows.sort(key=lambda r: (ranking.get(str(r.get("call")), 4),
                             -float(r.get("n_latency_umi") or 0)))

    n_high = sum(1 for r in rows if r.get("call") == "high")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        for line in _headline(n_high, len(rows) - n_high, n_bcells, caveats,
                              capture_enriched, rows, decoy, eber_tier,
                              eber_policy, read_floor, ambient_null):
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLUMNS})
    return n_high


def _fmt_threshold(t) -> str:
    """A threshold as it should read in prose: `0.4`, not `0.4000000001`.

    Tolerates a string, because a report round-tripped through JSON has string
    keys, and `None`, because a malformed `_selection` must not crash a caveat.
    """
    if t is None:
        return "not recorded"
    try:
        return f"{float(t):g}"
    except (TypeError, ValueError):
        return str(t)


def _clamp_caveat(sample: str, sel: Dict, chosen: Dict,
                  fdr_target: Optional[float]) -> str:
    """The caveat for `how == "fallback_strictest_calibrated"`.

    One line per sample, unlike the other two caveats, which pool their samples
    into a single line. This one carries that sample's own measured rate and its
    own clamped threshold, and pooling would either drop those numbers or
    mis-attribute them.
    """
    considered = sel.get("thresholds_considered") or []
    tried = (" (tried " + ", ".join(_fmt_threshold(t) for t in considered) + ")"
             if considered else "")
    if fdr_target is None:
        # The target is a caller constant, not part of the report. Without it
        # the clamp is still the fact worth stating; a number we were never
        # told is not.
        target = "the configured false-positive target"
    else:
        target = f"the false-positive target of {float(fdr_target):.2%}"
    n_fp, n_nonb = chosen.get("n_fp"), chosen.get("n_nonb")
    if n_fp is None or not n_nonb:
        rate = "Its measured rate is not in this report"
    else:
        rate = (f"Its {int(n_fp) / int(n_nonb):.2%} ({int(n_fp):,} of "
                f"{int(n_nonb):,} known negatives) IS a measurement")
    return (f"threshold CLAMPED for {sample}: every threshold it could measure "
            f"exceeded {target}{tried}, so the selection fell back to the "
            f"strictest measured threshold ({_fmt_threshold(sel.get('selected'))}) "
            f"instead of a passing one. {rate} and is the LOWEST rate this run "
            f"could reach: read it as a measured false-positive problem, not as "
            f"a calibration that succeeded")


def caveats_from_threshold_reports(threshold_reports,
                                   fdr_target: Optional[float] = None
                                   ) -> List[str]:
    """Caveats implied by the caller's threshold calibration.

    Lives here, not inline in `_call_internal`, because inline it could only be
    checked by grepping the source -- and a structural test is exactly what let
    `threshold_report` (singular, undefined) ship and silently suppress the
    answer file on a real run. The variable is `threshold_reports`, and the
    status is at ``report['_selection']['how']``.

    An uncalibrated threshold means the caller fell back to its most permissive
    setting because too few non-B cells carry EBV signal to estimate a
    false-positive rate. The per-cell calls stand; the RATE does not.

    Since 1.17.2 a sample can also calibrate on a denominator in which NOTHING
    was testable (`n_nonb_tested == 0`), because zero-signal non-B cells now
    count as the negatives they are. That state used to be reported as
    "uncalibrated" and so inherited the caveat above; it no longer does, and it
    still needs one -- its zero bounds the false-positive rate without having
    measured it.

    The third state, `fallback_strictest_calibrated`, means every threshold WAS
    measured and every one BLEW the target, so the selection clamped to the
    strictest it had measured. That is the only outcome of the three that is
    positive evidence of a false-positive problem, and it was the only one with
    no caveat. One LCL GEX library therefore reported `threshold_calibrated: false`
    in `summary.json` and a measured 6.27% (21 of 335) in the answer file,
    beside 4,269 calls, with nothing to say the 1% target had been missed at
    every threshold. It is not a regression from the fix above: both LCLs are in
    this state at 1.17.1 too. What that fix changed is which libraries can reach
    it, by making `status: calibrated` reachable for patient libraries.

    `fdr_target` is the caller's `CALIBRATION_FDR_TARGET`. It is optional and
    defaults to None so that every existing one-argument caller keeps working;
    without it the clamp caveat states the clamp but quotes no target.

    Clamp lines come last, so a run that had caveats before this gained its new
    line at the end and kept its old ones in place.
    """
    out: List[str] = []
    if not isinstance(threshold_reports, dict):
        return out
    uncal, untested, clamped = [], [], []
    for sample, rep in threshold_reports.items():
        rep = rep or {}
        sel = rep.get("_selection", {}) or {}
        how = str(sel.get("how", ""))
        if how.startswith("fallback_uncalibrated"):
            uncal.append(str(sample))
            continue
        chosen = (rep.get(sel.get("selected")) or {})
        if how == "fallback_strictest_calibrated":
            clamped.append(_clamp_caveat(str(sample), sel, chosen, fdr_target))
            continue
        # `n_fp` for the same reason the header's guard carries it: this
        # caveat's text asserts that no non-B cell carried a molecule, which
        # would be a false statement about a report that flagged one.
        if (chosen.get("status") == "calibrated"
                and chosen.get("n_nonb_tested") == 0
                and not chosen.get("n_fp")):
            untested.append(str(sample))
    if uncal:
        out.append(
            "threshold NOT calibrated for " + ", ".join(sorted(uncal))
            + " (too few non-B cells carry EBV signal): per-cell calls stand, "
              "the RATE is not quotable")
    if untested:
        out.append(
            "no non-B cell carries a viral molecule in " + ", ".join(sorted(untested))
            + ", so the false-positive test never fired on a negative: the "
              "reported 0 BOUNDS that rate, it is not a measured zero")
    out.extend(sorted(clamped))
    return out
