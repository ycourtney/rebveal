# Task 3: Splice-certainty caller (`_capture_splice`)

## What shipped
- `src/rebveal/_capture_splice.py` exposing
  `call_splice_certain(bam_path, catalog_path=<packaged catalog>, tol=5) -> dict[str, list[dict]]`.
- `tests/test_capture_splice.py` (synthetic BAM, 5 tests).

## Method
Walk the NC_007605-aligned BAM with pysam. For each read with a `CB` tag and an
`N` (skipped region) CIGAR op, extract every junction (flanking M >= 20 bp each
side, no N-length filter). Match each junction against the packaged catalog
(`reference/ebv_nc007605_splice_catalog.yaml`, 43 entries): donor within `tol`
bp AND acceptor within `tol` bp. Aggregate read support per (cell, catalog
junction). A cell with >= 1 matched catalog junction is splice-certain EBV+.
Non-catalog long-range junctions never match a catalog coordinate pair, so the
template-switch chimeras are ignored by construction.

Reuses `_splice_scan.get_barcode` (CB preferred, CR fallback) and its exact
CIGAR/coordinate convention.

## Coordinate convention (the load-bearing decision)
For an `N` op of length `L` at 0-based `ref_pos`, the intron is the 1-based
**inclusive** interval `[ref_pos+1, ref_pos+L]`: donor = `ref_pos+1`,
acceptor = `ref_pos+L`. These map directly onto the catalog's `donor`/`acceptor`
fields (both 1-based inclusive intron endpoints; `intron_len == acceptor -
donor + 1`, verified against LMP1_intron1: 168583 - 168508 + 1 = 76). This is
identical to `_splice_scan.is_targeted_short_intron(ref_pos+1, ref_pos+length)`,
so there is no off-by-one relative to the existing scanner or the catalog.

## Origin-wrap handling
The one `origin_wrapping: true` entry is LMP2A intron 1 (donor 166,459 ->
acceptor 57, intron_len 5,422 = 5,365 bp to genome end + 57 bp after origin).
A read spanning the replication origin has its two exon blocks at the extreme
ends of the linearized genome (just after the acceptor, ~58, and just before
the donor, ~166,458), so in linear coordinates it carries one huge N-gap
running from ~acceptor up to ~donor. The matcher recognizes this by comparing
the read donor to the catalog **acceptor** and the read acceptor to the catalog
**donor** (both within `tol`), in addition to the ordinary direct comparison.
No FASTA/genome-length input is needed; the swap-role check is purely
coordinate-based.

## Strand
Matching is coordinate-only. Catalog donor/acceptor pairs are separated by far
more than `tol` across strands, so coordinate agreement already implies the
correct junction; the reported `strand` is carried from the catalog entry. No
BAM strand/XS gating (synthetic and real reads don't reliably carry the splice
strand tag, and gating would only add false negatives).

## Test result
5/5 pass (covers the 3 mandatory cases + origin-wrap + a combined summary):
1. exact LMP1_intron1 (168,508->168,583) -> cell called, `reads == 1`.
2. long-range chimera (48,000->90,000) -> cell not called.
3. junction 50 bp off LMP1_intron1 -> no match (tol=5).
4. origin-wrap LMP2A intron 1 -> cell called via the swap-role rule.

Run with `PYTHONPATH=src python3 -m pytest tests/test_capture_splice.py -q`
(the worktree has no editable install; existing tests import `rebveal` the same
way).
