# Reference build resolution (1.9.0)

> **Developer note.** Design history for the reference-resolution code, written at the version in the title. Users don't need it. Current behavior: [build_index.md](build_index.md).

Every packaged reference, GTF, FASTA, low-complexity mask, splice catalog, is
now resolved as one **set**, from the BAM's own contigs, by
`rebveal._reference_set.resolve_reference_set`.

## Why this needed a minor bump

1.9.0 **changes every splice-scan number rebveal has produced.** Nothing about
the input changed; the annotation and sequence the scanner compared them against
did.

## What was wrong

`splice_scanner.csv` feeds `_call_internal.py` and switches on
`HAS_SPLICE_SCANNER` (the splice-certain tier and EBNA1 corroboration). It was
built from the packaged **NC_007605** GTF and FASTA regardless of what the reads
were aligned to. Three defects, one shape:

1. **`load_gtf` discarded `fields[0]`, the contig.** Every gene from every contig
   landed in one flat coordinate space. On the packaged rescue GTF, **15 of 145
   exon windows (10.3%)** picked up a gene from a different contig, and the
   leaked ones are latency-defining: reads on `EBV_DEL` and `V01555_TRJUNC` were
   credited **LMP2A, LMP2B, EBER1, EBER2, BNRF1**.

2. **`extract_splice_junctions` scored donor/acceptor motifs against a single
   sequence string**, so on a multi-contig BAM `is_canonical` was decided from
   the wrong assembly. `ref_seq` may now be `{contig: sequence}`; a plain `str`
   still works unchanged for single-contig callers.

3. **`count_bam`'s `mask_bed` defaulted to the NC_007605 mask** and
   `build_cohort_pickle` never overrode it, it had no such parameter. That
   BED's only contig is `NC_007605.1`, which a rescue BAM does not have, so the
   mask matched nothing and 8,249 bp of V01555.2 (4.79%) plus 2,456 bp of
   EBV_DEL (20.8%) were counted unmasked.

## Measured before/after

Raji ground-truth fixture, a real star_RESCUE BAM: 5,380 EBV reads, 52 cells.

| | 1.8.0 (NC_007605) | 1.9.0 (resolved) |
|---|---|---|
| `canonical_spliced` | 57 | **150** |
| `noncanonical_spliced` | 94 | **1** |
| `total_spliced` | 151 | 151 |
| `mapq255_canonical` | 57 | 139 |
| cells with any gene assigned | **0** | **52** |
| distinct genes reported | **none** | 14 |

The same 151 junctions were found both ways, **only the classification was
wrong.** 94 were called non-canonical purely because the GT-AG motif was read
off a different genome. `genes_canonical` was empty for *every* cell, so the
splice-certain tier had no input at all.

Genes 1.9.0 reports: A73, BALF3, BALF4, BARF0, BHRF1, BNRF1, BPLF1,
BYRF1_EBNA2, EBNA-LP_locus, EBV_DEL_region, LF2, LMP2A, LMP2A_TRfusion, LMP2B.

## The splice catalog is a different problem

`ebv_nc007605_splice_catalog.yaml` is a bare list of absolute integers with **no
contig field and no build marker** (LMP2A_intron1 is `donor: 166459,
acceptor: 57, origin_wrapping: true`). NC_007605.1 is 171,823 bp and V01555.2 is
172,281 bp, so the coordinates do not transfer, and
`BUILDS['rescue']['catalog']` is `None`. **There is no rescue splice catalog.**

`_capture_splice` has no contig awareness at all: `iter_read_junctions` takes
junctions from every contig in the BAM and compares them to one flat coordinate
space.

So `call_splice_certain` now **raises** on a build mismatch, naming both builds
and the fact that the target build has no catalog. Pass
`require_matching_build=False` to apply it across builds deliberately. This
matches `resolve_reference_set` and `barcode_overlap`, which also raise on
substrate mismatch rather than returning a plausible number.

**Open work:** build a rescue splice catalog. Until then the hyb/TWIST splice
tier runs only on NC_007605, which is what `assert_hyb_reference` already
enforced, so the two guards agree, but the hyb path departs from the project
substrate rule (`star_hg38_ebv_FIXED` / `star_RESCUE`) by design.

## Using it

```python
from rebveal._reference_set import resolve_reference_set

ref_set = resolve_reference_set(bam.references)   # raises on unknown contigs
run_splice_scan(bam_paths, out_csv, ref_set=ref_set)
build_cohort_pickle(..., mask_bed=ref_set.lowcomplexity_bed)
```

`_run` resolves it from the first readable BAM header automatically. If nothing
resolves it logs a warning and falls back to the 1.8.0 defaults rather than
aborting a cohort.

`ReferenceSet` validates its own internal consistency in `__post_init__`, so a
set whose GTF does not annotate its own contigs cannot be constructed.

## Note for anyone extending this

Writing the resolver was not the fix; **wiring every consumer to it was.** Three
consumers still picked their own reference after `_reference_set.py` existed.

And check the *callee's* signature, not just the caller's source:
`build_cohort_pickle` has no `**kwargs`, so forwarding `mask_bed` before adding
the parameter would have raised `TypeError` on the first real run. A 992-test
suite did not catch it, because no test reached that path with a real BAM.
