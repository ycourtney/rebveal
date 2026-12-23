"""EBER policy must be decided from the data, not fixed per install.

WHY
---
`DEFAULT_EBER_POLICY = "exclude"` is a global. It is correct for TWIST and
EBVseq panel libraries, where EBER reads are a BULK AMPLICON: they carry EBER1's
own first 16 bp where the cell barcode belongs, so 0.000-0.001% are genuinely
barcoded and they were never single-cell evidence.

It is wrong for plain 5' GEX. Verified on Younis 2025 (5' v2 GEX), realigned on
correct substrate:

    sample         EBER barcodes   reads/molecule   top-barcode share
    SRR35978539              127              1.0                9.6%
    SRR35978549              236              8.0                5.9%

Hundreds of distinct barcodes, about one read per molecule, no barcode
dominating. That is per-cell signal, not an amplicon.

Applying the TWIST rule to that library took the EBV+ B-cell rate from
23.19 per 10K to 0.43 per 10K -- from inside the expected 1-30/10K biological
range to an apparent detection failure. The same mistake is waiting for every
GEX cohort in the queue (LCL, Geuvadis, the long-COVID arms).

THE DETECTOR
------------
Three signals separate the two cases cleanly, and all three come free from data
already in the pickle:
  - how many distinct barcodes carry EBER at all
  - median reads per molecule (an amplicon is amplified, by definition)
  - what share of EBER molecules sit on the single busiest barcode

None is sufficient alone: a shallow genuine sample also has few barcodes. The
detector must say UNKNOWN there rather than guess, because guessing wrong in the
"exclude" direction silently destroys the signal.
"""

from __future__ import annotations

import pytest

from rebveal._eber_policy import EberVerdict, detect_eber_amplicon


def _profile(n_barcodes, reads_per_mol, top_share=None, mols_per_bc=2):
    """Build {barcode: {umi: read_count}} with the requested shape."""
    out = {}
    for i in range(n_barcodes):
        out[f"BC{i:06d}"] = {f"U{i}_{j}": reads_per_mol for j in range(mols_per_bc)}
    if top_share is not None and n_barcodes:
        # Load the first barcode until it holds `top_share` of all molecules.
        others = (n_barcodes - 1) * mols_per_bc
        want = int(others * top_share / max(1e-9, 1 - top_share))
        out["BC000000"] = {f"UTOP_{j}": reads_per_mol for j in range(max(want, 1))}
    return out


def test_twist_style_amplicon_is_detected():
    """One barcode holding nearly everything, hugely amplified."""
    prof = {"-": {f"U{j}": 5000 for j in range(400)}}
    v = detect_eber_amplicon(prof)
    assert v.is_amplicon is True
    assert v.policy == "exclude"


def test_younis_style_genuine_signal_is_detected():
    """The real SRR35978549 shape: 236 barcodes, ~8 reads/mol, 5.9% top share."""
    prof = _profile(n_barcodes=236, reads_per_mol=8, top_share=0.059)
    v = detect_eber_amplicon(prof)
    assert v.is_amplicon is False, f"genuine EBER called an amplicon: {v.reason}"
    assert v.policy == "include"


def test_shallow_sample_is_unknown_not_a_guess():
    """Few barcodes is ambiguous: could be shallow-but-genuine.

    Guessing 'amplicon' here is the dangerous direction -- it silently deletes
    the signal, which is exactly what produced the 23.19 -> 0.43 collapse.
    """
    prof = _profile(n_barcodes=3, reads_per_mol=1)
    v = detect_eber_amplicon(prof)
    assert v.is_amplicon is None
    assert v.policy == "exclude"          # safe default, but flagged
    assert "unknown" in v.reason.lower() or "too few" in v.reason.lower()


def test_no_eber_at_all_is_unknown():
    v = detect_eber_amplicon({})
    assert v.is_amplicon is None


def test_verdict_carries_the_numbers_that_decided_it():
    """A verdict nobody can audit is a verdict nobody should trust."""
    prof = _profile(n_barcodes=236, reads_per_mol=8, top_share=0.059)
    v = detect_eber_amplicon(prof)
    assert v.n_barcodes == pytest.approx(236, abs=1)
    assert v.median_reads_per_molecule > 0
    assert 0.0 <= v.top_barcode_share <= 1.0
    assert v.reason


def test_high_read_depth_alone_does_not_condemn():
    """Deep sequencing raises reads/molecule everywhere.

    If depth alone triggered 'amplicon', every deeply-sequenced GEX library
    would lose its EBER signal.
    """
    prof = _profile(n_barcodes=300, reads_per_mol=40, top_share=0.02)
    v = detect_eber_amplicon(prof)
    assert v.is_amplicon is False, (
        f"depth alone should not condemn a widely-distributed signal: {v.reason}"
    )


def test_verdict_is_a_frozen_record():
    v = detect_eber_amplicon({})
    assert isinstance(v, EberVerdict)
    with pytest.raises(Exception):
        v.policy = "include"          # type: ignore[misc]
