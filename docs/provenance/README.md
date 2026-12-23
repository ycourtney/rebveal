# Provenance notes for the NC_007605 reference files

Build reports written when the NC_007605 reference set and the hybridization-capture path
were first added. They record what was generated, from what source, and what was checked
at the time.

They are frozen at the date of writing. Counts in them (features in the GTF, entries in the
splice catalog, test totals) describe the files as first built and have since changed.
Current counts are in [build_index.md](../build_index.md).

The file names don't all match their content, so use this table:

| Document | What it actually describes | Generator script |
|---|---|---|
| [`nc007605_gtf.md`](nc007605_gtf.md) | building `reference/ebv_nc007605.gtf` from the RefSeq record | `tools/twist/make_nc007605_gtf.py` |
| [`lowcomplexity_bed.md`](lowcomplexity_bed.md) | building the NC_007605 splice-junction catalog (`reference/ebv_nc007605_splice_catalog.yaml`) | `tools/twist/make_splice_catalog.py` |
| [`splice_catalog.md`](splice_catalog.md) | the splice-matching caller used by the capture path (`_capture_splice.py`) | (none) |
| [`capture_counts.md`](capture_counts.md) | the count-based caller used by the capture path (`_capture_counts.py`) | (none) |
| [`liftover_chain.md`](liftover_chain.md) | wiring of the `capture_mode: hyb` path into `rebveal run` | (none) |

Not covered by a note here: the low-complexity masks
(`tools/twist/make_lowcomplexity_bed.py`), the coordinate chain
(`tools/twist/lift_v01555_to_nc007605.py`), and the V01555.2 rescue files, whose record is
`src/rebveal/reference/rescue/PROVENANCE.md`.
