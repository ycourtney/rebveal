# Task 2: NC_007605 canonical splice-junction catalog

## What was built

- `src/rebveal/reference/ebv_nc007605_splice_catalog.yaml`, 43 documented EBV
  splice junctions, one per adjacent-exon intron, derived from the Task 1 GTF.
- `tools/twist/make_splice_catalog.py`, derives the catalog from the GTF and
  validates each junction's motif against the NC_007605 sequence.
- `tests/test_splice_catalog.py`, independent validation (7 tests, all pass).
- `src/rebveal/reference/NC_007605.fna`, packaged copy of the 171,823 bp
  NC_007605 sequence, seeded from the session FASTA so the catalog and test are
  self-contained and portable. Companion to the existing `V01555.2.fna`.

## Method

Junctions are grouped by **transcript_id**, not gene_id. This matters: the GTF
lists 8 `BWRF1` exons, but each carries a *distinct* transcript_id
(YP_401635…YP_401643), they are separate single-exon repeat ORFs, not a
spliced transcript, so they correctly produce **zero** junctions. The gap
between two consecutive exons of the *same transcript* is the documented intron.

Coordinate convention mirrors `_splice_scan.check_splice_site`:
- `donor` = 1-based coord of the intron's first base (low reference coord).
- `acceptor` = 1-based coord of the intron's last base (high reference coord).
- `+` strand canonical = GT-AG (minor GC-AG); `−` strand canonical = CT-AC
  (minor CT-GC), the reverse complement read off the plus-strand reference.

Each entry also records `donor_dinuc`, `acceptor_dinuc`, `canonical` (bool),
and `program` (latency / leader / lytic).

## Results: 43 junctions, 43 canonical, 0 flagged non-canonical

Every RefSeq exon boundary validated as canonical, the ideal outcome, and a
good sign the Task 1 GTF coordinates are correct (no off-by-one). Motif split:
37 GT-AG (+ strand), 6 CT-AC (− strand).

Per transcript:

| Gene | Junctions | Strand | Program |
|------|-----------|--------|---------|
| EBNA-LP_exon | 16 | + | leader (W-repeat ladder) |
| LMP2A | 7 | + | latency (1 origin-wrapping) |
| LMP2B | 6 | + | latency |
| A73 | 3 | + | latency (BART) |
| BZLF1 | 2 | − | lytic |
| LMP1 | 2 | − | latency |
| EBNA3A | 1 | + | latency |
| EBNA3B | 1 | + | latency |
| EBNA3C | 1 | + | latency |
| RPMS1 | 1 | + | latency (BART) |
| BGRF1/BDRF1 | 1 | + | lytic |
| BSLF2/BMLF1 | 1 | − | lytic |
| BBLF2/BBLF3 | 1 | − | lytic |

Program totals: 22 latency, 16 leader (EBNA-LP), 5 lytic.

## Origin wrap handling

LMP2A's 5' exon sits at 166,103-166,458 and splices across the genome origin
into the exon cluster at 58-1,680 bp. Coordinate-naive adjacency would report a
bogus 164,423 bp "intron." The builder detects a (+)-strand inter-exon gap
> 50 kb, rotates the high-coordinate exon to the transcript's 5' end, and emits
the crossing junction as:

- `LMP2A_intron1`: donor 166,459 (GT), acceptor 57 (AG), `origin_wrapping: true`,
  intron_len **5,422 bp** computed as (171,823 − 166,459 + 1) + 57.

LMP2B does **not** wrap (all 7 exons in 58-1,680; max gap 88 bp), and no
minus-strand transcript wraps, so LMP2A is the only origin-crossing junction.
Base/dinucleotide lookups use modular (circular) indexing so the wrap validates
cleanly.

## Long-intron review

Only the LMP2A origin-wrap (5,422 bp) approached the 10 kb review threshold and
it is under it. Next longest real introns: RPMS1 4,918 bp and BGRF1/BDRF1
3,341 bp, both normal BART / lytic spans. Nothing exceeds 10 kb.

## Junctions needing a human decision

None. All 43 are canonical GT-AG / CT-AC and match RefSeq exon boundaries. No
non-canonical (U12-type or off-by-one) junctions surfaced. If a future GTF
revision introduces one, it will appear in the catalog with `motif:
non-canonical` and `canonical: false` (kept, not dropped), and the builder logs
it as a warning for adjudication.
