# The bundled EBV annotations

rebveal ships 3 EBV GTFs, one per reference frame, and picks the right one from the contig
names in your BAM. You don't pass a GTF unless you bring your own reference.

| File (under `src/rebveal/reference/`) | Frame | Feature lines | Genes |
|---|---|---|---|
| `rescue/ebv_rescue.gtf` | V01555.2 + `EBV_DEL` + `V01555_TRJUNC` (the `fetch-index` index) | 362 | 89 |
| `ebv_nc007605.gtf` | NC_007605.1 | 183 | 87 |
| `ebv_v01555.2.gtf` | V01555.2 alone | 155 | 85 |

Which frame to use: [build_index.md](build_index.md). Build notes: [provenance/](provenance/README.md).

These are curated files. They differ from the raw GenBank and RefSeq annotations in the
ways listed below.

## Gene names you'll see in output

Output columns and config keys use the GTF's `gene_id` values.

| Gene | `gene_id` | Notes |
|---|---|---|
| EBNA1 | `EBNA1` | |
| EBNA2 | `BYRF1_EBNA2` | ORF name kept in the ID |
| EBNA-LP | `EBNA-LP_locus` (rescue frame), `EBNA-LP_exon` (the other two) | the rescue frame annotates the full W-repeat leader; the others differ, see below |
| EBNA3A, 3B, 3C | `EBNA3A`, `EBNA3B`, `EBNA3C` | |
| LMP1 | `LMP1` | |
| LMP2A, LMP2B | `LMP2A`, `LMP2B` | |
| LMP2 across the terminal repeat | `LMP2_TRfusion` | rescue frame only; the whole `V01555_TRJUNC` contig |
| BART transcripts | `BART` | one gene for the locus |
| EBERs | `EBER1`, `EBER2` | counted only under `eber_policy: include` |
| Immediate-early lytic | `BZLF1`, `BRLF1` | |

`RPMS1`, `A73` and `BARF0` are older ORF names inside the BART locus. The current GTFs
carry the locus as `BART`. The names stay in the default panel list so that pickles built
on older annotations still resolve.

## Coordinates of the latency genes

V01555.2 coordinates (rescue and plain V01555.2 frames):

| Gene | Exons | Strand |
|---|---|---|
| `LMP2B` first exon | 59 to 272 | + |
| `LMP2A` | 360 to 1,680 (6 exons) plus 5' exon 166,561 to 166,916 | + |
| `EBER1` | 6,629 to 6,795 | + |
| `EBER2` | 6,956 to 7,128 | + |
| `EBNA-LP_exon` (Y1, Y2) | 47,761 to 47,793 and 47,878 to 47,999 | + |
| `BYRF1_EBNA2` | 48,385 to 49,967 | + |
| `EBNA3A` | 92,243 to 95,165 | + |
| `EBNA3B` | 95,353 to 98,247 | + |
| `EBNA3C` | 98,371 to 101,423 | + |
| `BZLF1` | 102,210 to 103,155 (3 exons) | - |
| `BRLF1` | 103,366 to 105,183 | - |
| `EBNA1` | 107,950 to 109,875 | + |
| `LMP1` | 168,160 to 169,474 (3 exons) | - |

The same genes in NC_007605.1 coordinates: `EBNA1` 95,662 to 97,587; `BYRF1_EBNA2` 36,216
to 37,679; `LMP1` 167,702 to 169,016; `BZLF1` 89,922 to 90,867; `BRLF1` 91,078 to 92,895.
`EBER1` and `EBER2` have identical coordinates in both frames.

## What was changed from the public annotations

**Gene names were sequence-anchored.** Every gene in the V01555.2 files was placed by
matching its NC_007605 exon sequence into V01555.2. An earlier version of the V01555.2 GTF
carried several names on the wrong loci (LMP1, LMP2A, LMP2B and EBNA-LP among them), which
corrupted latency labels. That was fixed in v1.6.0.

**Genes the curation found missing or truncated in the V01555.2 record were added:**
`EBNA1`, the main `BRLF1` coding exon, `EBER1` and `EBER2`.

**4 loci were lifted over from NC_007605** (GTF source `rebveal_liftover`): `BHLF1`
(50,578 to 52,557, -), `BFRF1A` (58,524 to 58,931, +), `BDLF3.5` (129,000 to 129,233, -)
and `LF1` (152,008 to 152,152, -). Check these 4 against the source annotation before any
coordinate-exact analysis.

**BART exons** come from a separate curation (GTF source `BART_v2`). In the rescue and
NC_007605 frames part of the locus lies on `EBV_DEL`.

**No genome-wide catch-all feature.** A feature spanning the whole genome makes STARsolo
treat every same-strand read as ambiguous between two genes, which zeroes real counts.

## Rules for editing an annotation

1. **No catch-all or intergenic features.** See above.
2. **No redundant EBV sequence in one index.** Putting NC_007605.1 and V01555.2 in the same
   index makes reads from the shared sequence multi-map. `EBV_DEL` and `V01555_TRJUNC` don't break this
   rule: one is the region B95-8 lacks, the other a junction that exists in no linear
   reference. A human genome in the index doesn't break it either, and is required.
3. **Avoid same-strand overlaps between genes.** STARsolo's `GeneFull_ExonOverIntron`
   drops reads it can't assign to one gene. This is why plain-V01555.2 `LMP2B` holds only
   its distinct first exon, and why `BHLF1` sits where it doesn't overlap `BYRF1_EBNA2`.

After any edit, run `rebveal selftest` and the test suite. Both check that every panel
gene resolves against every packaged GTF.

## Known limitations

1. **Plain V01555.2 can't see most of the BART locus.** The sequence isn't in B95-8. Use
   the rescue frame or NC_007605.
2. **`EBNA-LP` differs between frames.** The rescue frame annotates the W-repeat leader
   (`EBNA-LP_locus`), plain V01555.2 annotates only the Y1/Y2 exons, and NC_007605 lists
   the repeat exons under `EBNA-LP_exon`. EBNA-LP counts aren't comparable across frames.
3. **`BZLF2` counts are approximate in primer-enriched libraries.** In libraries made
   with the v2 pool, BZLF2 reads can split between `BZLF2` and `BZLF1`.
4. **Type 1 only.** No type 2 sequence or annotation is included.

## Check a GTF

```bash
# with the rebveal environment active
GTF=$(python3 -c "import rebveal, pathlib; print(pathlib.Path(rebveal.__file__).parent / 'reference/rescue/ebv_rescue.gtf')")

# unique gene_ids (89 for the rescue GTF)
awk -F'gene_id "' '!/^#/ && NF>1 {split($2, a, "\""); print a[1]}' "$GTF" | sort -u | wc -l

# no catch-all features (0)
grep -ci intergenic "$GTF"

# key genes present
for g in EBNA1 BYRF1_EBNA2 LMP1 LMP2A BART EBER1 EBER2 BZLF1 BRLF1; do
  printf '%s: ' "$g"; grep -c "gene_id \"$g\"" "$GTF"
done
```
