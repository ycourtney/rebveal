# star_RESCUE reference files

The `star_RESCUE` alignment substrate is GRCh38 plus three EBV contigs: `V01555.2`
(packaged one level up as `V01555.2.fna`), `EBV_DEL` and `V01555_TRJUNC`. This directory
holds the two extra contigs and the build inputs, copied from the directory the index
was built in.

| file | bytes | sequence bp | md5 (sequence, newlines stripped) |
|---|---|---|---|
| `EBV_DEL.fa` | 12,038 | **11,831** | `36f16bddd39fe3d423bf4f3fd397c366` |
| `V01555_TRJUNC.fa` | 8,028 | **7,881** | `b50c63da8b4765eb6e5f76417a6d170c` |

Also here:

| file | what it is |
|---|---|
| `ebv_rescue.gtf` | annotation for the three EBV contigs, derived from the GTF the index was built with (`hg38_ebv_RESCUE.gtf`). Its EBNA-LP exon model and BART locus were corrected after the build, which affects counting and not the index |
| `ebv_junctions.tab` | the 45 curated junctions passed to `--sjdbFileChrStartEnd` (file md5 `baa0875b8bcc8770618b2283841b64d4`) |
| `ebv_lowcomplexity_all.bed` | low-complexity mask: 8,249 bp of V01555.2 (4.79%) and 2,456 bp of EBV_DEL (20.8%) |
| `genomeParameters.txt` | STAR's own record of the `--runMode genomeGenerate` invocation. Absolute build paths are reduced to bare filenames; every parameter value is unchanged |
| `ebv_validate.sh`, `ebv_harvest.sh` | the pre-submit and post-run gate scripts used with this substrate |

## V01555_TRJUNC construction

The terminal-repeat fusion joins donor `V01555.2:166,916` to acceptor `V01555.2:58`. Only a
circularised episome places those adjacent, which is why it is the definitive episome marker,
and it is invisible to `SJ.out.tab` because the acceptor coordinate precedes the donor.

**The contig is 7,881 bp**: `V01555.2:166,401-172,281` (5,881 bp, the 3' end of the linear
record) followed directly by `V01555.2:1-2,000` (2,000 bp). Both arms are exact matches to
`V01555.2.fna`. The arm lengths matter: different flank lengths give different alignment
sensitivity and soft-clip behaviour, so calls of the circular-episome tier are only
reproducible against this exact contig.

## EBV_DEL

`EBV_DEL` is the 11,831 bp that the B95-8 deletion removes from `V01555.2`, taken from the
RefSeq record: **`NC_007605.1:139,724-151,554`** (exact match, md5 above).

A liftover-chain derivation gives `NC_007605.1:139,720-151,550`, which is the same length but
4 bp left of the true interval. The lengths agree and the hashes do not (md5 `f0dfeaae...`,
27.94% ungapped identity), because a 4-base offset in a repeat-rich region scrambles ungapped
identity. Use the interval in bold.

## ebv_junctions.tab versus the splice catalogs

These are different lists with different jobs. `ebv_junctions.tab` (45 junctions) is an
ALIGNMENT input: it is what the index was built with and what `rebveal align` passes to STAR for an index with these contigs.
The splice catalogs (`ebv_rescue_splice_catalog.yaml` and its siblings) are larger ANNOTATION
lists used after alignment to label junction reads. Their entry counts are not expected to
match, and changing `ebv_junctions.tab` changes alignment.
