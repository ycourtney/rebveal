# V01555_DELBRIDGE -- the deletion-spanning bridge contig

**Status: built and validated, NOT yet active.** It needs a STAR index rebuild and a
realignment before it does anything. Nothing in the package resolves to it today.

## What problem it solves

A wild-type BART transcript splices across the region B95-8 deleted. On the star_RESCUE
substrate that region lives on its own contig, so the transcript's exons are split:

```
V01555.2 : ... 151,842 |                        | 153,861 ...
EBV_DEL  :             | 9,858 ... 10,625 |
```

A CIGAR `N` op cannot span contigs, so STAR **cannot emit those junctions at all**. They are
not missed by a threshold; they are unrepresentable. BART is the only polyadenylated EBV
transcript in latency 0/I, which is exactly the population per-cell calling is otherwise
blind to, so this is a structural sensitivity limit rather than a tuning one.

## Construction

```
V01555.2[147,013-152,012]  +  EBV_DEL[1-11,831]  +  V01555.2[152,013-157,012]
        5,000 bp                  11,831 bp                  5,000 bp          = 21,831 bp
```

md5 `6694ceea7d20cc3bc4da0f0539a8bacf`

## Why it is provably correct

The bridge is **byte-identical to `NC_007605:134,724-156,554`** -- 21,831 bp, 0 mismatches.
That is not a coincidence to be checked later: NC_007605 is the wild-type genome and contains
the deletion contiguously, so reproducing it exactly is what "spans the deletion correctly"
means. The boundary follows the corrected liftover chain (V:152,012 → NC:139,723,
V:152,013 → NC:151,555).

## What is verified, and what is not

**Verified.** The sequence identity above. One cross-contig junction is canonical:
`NC 139,553 → 149,580` = bridge `4,830 → 14,857`, motif **GT-AG**.

**NOT verified.** The second junction. The NC GTF puts the next BART exon at 153,403, which
implies `NC 150,349 → 153,402` = bridge `15,626 → 18,679`, and that reads **GT-TC**. A ±6
search found no GT-AG pairing nearby. Either the annotated exon boundary is approximate or
the real transcript uses a different exon. It is deliberately **not** asserted anywhere.

This does not weaken the bridge. Its value is that any junction in the region becomes
intra-contig and discoverable de novo -- exactly how the terminal-repeat junction was found
(72 reads, NH=1, with no annotation supplied). The bridge makes junctions findable; it does
not require them to be known in advance.

## Why it is not registered in `BUILDS`

`resolve_reference_set` picks the build overlapping the most of a BAM's contigs. A rescue BAM
carries 3 contigs; a hypothetical bridge build would carry 4 and still overlap only those 3,
so both would score 3 and resolution would turn on dict order. Registering it before an index
exists would make reference resolution order-dependent -- the class of defect this package
spends most of its guards preventing.

Register it when a real index and BAM exist, via `register_build`, which validates the spec.

## To activate

1. Add this FASTA as a fourth EBV contig alongside V01555.2, EBV_DEL and V01555_TRJUNC.
2. Rebuild the STAR index (`rebveal build-index`, which now resolves the GTF from `--fasta`).
3. Realign. There is no way to get these junctions from existing BAMs.
4. `register_build("rescue_bridge", {...})` including `duplicate_arms`:

```python
"duplicate_arms": {
    "contig": "V01555_DELBRIDGE", "host": "V01555.2", "length": 21831,
    # (arm_start_0b, arm_end_0b, offset_to_host_0b)
    "arms": ((0, 5000, 147012), (5000, 16831, -5000), (16831, 21831, 135181)),
}
```

The projection machinery already handles this. `crosses_duplicate_fusion` is defined over
ARMS rather than a single fusion coordinate precisely so a three-arm contig (two fusion
points) works; a single-coordinate test would silently miss the second one. Note the middle
arm's offset maps onto EBV_DEL, not the host, so a non-crossing read there should be projected
to `EBV_DEL` -- wire that when the build is registered.
