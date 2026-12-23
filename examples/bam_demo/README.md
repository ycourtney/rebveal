# BAM builder demo

A synthetic, self-contained check of the BAM-based count builder. It runs in seconds.

```bash
cd examples/bam_demo
./run_demo.sh
```

Needs only an installed rebveal (`pip install -e .` from the repository root), or nothing
at all from a clone: the script puts `src/` on `PYTHONPATH`. No STAR, no real data.
`make smoke` runs this demo as one of its steps.

`make_synthetic_demo.py` writes `demo.bam`, a 12-read BAM on the EBV contig the builder
counts by default (`NC_007605.1`), with Cell Ranger-style `CB` and `UB` tags. The contig
and the read positions are derived from the packaged annotation when the script runs. The
reads are chosen to hit each filter in the builder:

- 5 good reads (91M, inside EBV gene exons, distinct barcode/UMI pairs)
- 3 reads with a short aligned block (40M), rejected by the minimum-match filter (50)
- 2 reads with 4 splices each, rejected by the splice-count filter (at most 2)
- 2 secondary alignments, skipped

`run_demo.sh` then runs the builder, checks that the count file holds exactly the expected
4 barcodes and 5 UMIs, and prints `=== DEMO PASSED ===`.

`demo.bam`, `demo.pkl` and `demo.pkl.reference.json` are run outputs and aren't tracked.

For your own libraries, follow [docs/getting_started.md](../../docs/getting_started.md).
