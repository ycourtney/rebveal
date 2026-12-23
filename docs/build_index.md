# The STAR index

rebveal aligns against a combined human + EBV STAR index. This page covers which EBV
reference frame to pick, how to build an index yourself, and how to check one you were given.

For most studies the answer is one command: `rebveal fetch-index --out ~/refs`
([getting_started.md](getting_started.md), step 4).

## Three rules

1. **Combine human and EBV.** With an EBV-only index, human reads have nowhere better to
   go and land on the viral genome. EBV carries homologues of human genes (BCRF1 and IL10,
   BHRF1 and BCL2) and GC-rich repeats that attract unrelated human transcripts. Calls
   inflate and nothing errors.
2. **One frame per index, one index per study.** The frames differ in coordinates and in
   content. Counts from different frames aren't comparable.
3. **Let rebveal resolve the annotation.** It reads the contig names from the BAM (or the
   index) and picks the matching GTF, sequence, mask and splice catalog as a set. An
   unknown EBV contig is an error.

## The reference frames

| Frame | EBV contigs in the index | Get it by | Packaged with it |
|---|---|---|---|
| **V01555.2 rescue** | `V01555.2`, `EBV_DEL`, `V01555_TRJUNC` | `rebveal fetch-index` | GTF, low-complexity mask, 75-entry splice catalog, 45 curated STAR junctions |
| **NC_007605** | `NC_007605.1` | `rebveal build-index` with the packaged FASTA | GTF, low-complexity mask, 50-entry splice catalog plus a 7-entry supplement |
| V01555.2 alone | `V01555.2` | `rebveal build-index` with the packaged FASTA | GTF only. No mask, no splice catalog, no curated junctions |

Notes:

- V01555.2 is the B95-8 sequence (172,281 bp). B95-8 carries a deletion of about 11.8 kb
  that removes much of the BART locus. `EBV_DEL` (11,831 bp, identical to
  `NC_007605.1:139,724-151,554`) puts that sequence back as its own contig.
- `V01555_TRJUNC` (7,881 bp) spans the terminal-repeat junction, which is contiguous only
  in the circular episome. LMP2A transcripts cross it.
- NC_007605.1 is the RefSeq type 1 genome (171,823 bp), which includes the region B95-8 lacks.
- Plain V01555.2 is the weakest choice. Use it only to match an existing analysis.
- `library_prep: twist` requires an NC_007605 index.

### Converting coordinates

The two frames don't differ by a constant. From the shipped chain file
(`src/rebveal/reference/v01555_to_nc007605.chain.tsv`):

| V01555.2 | NC_007605.1 | Offset |
|---|---|---|
| 1 to 12,159 | 1 to 12,159 | 0 |
| 12,160 to 47,613 | no block in the chain | |
| 47,614 to 137,955 | 35,326 to 125,667 | -12,288 |
| 137,956 | 125,667 (again) | -12,289 |
| 137,957 to 152,008 | 125,668 to 139,719 | -12,289 |
| 152,009 to 172,281 | 151,551 to 171,823 | -458 |

V01555.2 has one more base than NC_007605.1 at that point (`GG` at 137,955 to 137,956
against a single `G` at 125,667). The chain file keeps this as 2 blocks whose
NC_007605.1 ends touch, so both V01555.2 positions convert to 125,667. The table shows
the extra base on its own row.

The gap on the NC_007605.1 side, 139,720 to 151,550, is the region B95-8 lacks. Always
convert with the chain.

### Annotation sizes

| GTF | Feature lines | Genes |
|---|---|---|
| `ebv_v01555.2.gtf` | 155 | 85 |
| `ebv_nc007605.gtf` | 183 | 87 |
| `rescue/ebv_rescue.gtf` | 362 | 89 |

Gene naming and the annotation's history: [annotation.md](annotation.md). Build notes:
[provenance/](provenance/README.md).

## Build an index yourself

You need a host genome FASTA and its GTF (for example the GRCh38 files inside a Cell Ranger
reference, or GENCODE), about 32 GB of RAM, and roughly an hour.

NC_007605 frame:

```bash
# with the rebveal environment active, so python3 is the one that has rebveal
EBV_FA=$(python3 -c "import rebveal, pathlib; print(pathlib.Path(rebveal.__file__).parent / 'reference/NC_007605.fna')")

rebveal build-index \
  --fasta         "$EBV_FA" \
  --host-fasta    /path/to/GRCh38/genome.fa \
  --host-gtf      /path/to/GRCh38/genes.gtf \
  --sjdb-overhang 149 \
  --threads       16 \
  --out           ~/refs/GRCh38_NC007605
```

What the command does:

- Concatenates host and EBV FASTA, and host and EBV GTF, then runs `STAR --runMode genomeGenerate`.
- Picks the EBV GTF from the contig names in `--fasta`. Pass `--ebv-gtf` for a genome rebveal doesn't ship.
- Uses an overhang of 149 unless told otherwise. Set `--sjdb-overhang` to your cDNA read
  length minus 1 if reads are longer than 150 nt. A value larger than needed is fine.

| Flag | Default | Meaning |
|---|---|---|
| `--fasta` | required | EBV genome FASTA |
| `--host-fasta` | none | host genome FASTA. Omit only for a deliberate EBV-only index |
| `--host-gtf` | none | host annotation. Without it the index has no human splice junctions |
| `--ebv-gtf` | resolved from `--fasta` | EBV annotation |
| `--sjdb-overhang` | 149 | STAR `--sjdbOverhang` |
| `--threads` | 4 | STAR threads |
| `--out` | required | output index directory |

The host contig naming (`chr1` or `1`) doesn't matter to rebveal. It reads only the EBV contigs.

### Rebuilding the V01555.2 rescue frame

`fetch-index` is the supported way to get this frame, and it gives you the exact index the
packaged files were derived from. To rebuild it against another host genome, concatenate
the three packaged contigs and pass the result as `--fasta`:

```bash
# with the rebveal environment active
REF=$(python3 -c "import rebveal, pathlib; print(pathlib.Path(rebveal.__file__).parent / 'reference')")
cat "$REF/V01555.2.fna" "$REF/rescue/EBV_DEL.fa" "$REF/rescue/V01555_TRJUNC.fa" > ebv_rescue.fa
rebveal build-index --fasta ebv_rescue.fa --host-fasta ... --host-gtf ... --out ...
```

`build-index` doesn't insert the 45 curated junctions at build time. `rebveal align` passes
them at mapping time instead (`--sjdbFileChrStartEnd`) whenever the index carries the
rescue contigs. This rebuild route is covered by unit tests on contig resolution; we
haven't run a full rebuilt index against the downloaded one.

## Check an index

```bash
grep -E 'NC_007605|V01555|EBV' ~/refs/GRCh38-EBV1complete/chrName.txt    # which EBV contigs
wc -l                          ~/refs/GRCh38-EBV1complete/chrName.txt    # human contigs are there too
grep sjdbOverhang              ~/refs/GRCh38-EBV1complete/genomeParameters.txt
```

An index is usable when:

- `chrName.txt` lists human chromosomes and one of the EBV contig sets in the table above.
- `sjdbOverhang` is at least your cDNA read length minus 1. A shorter value loses some
  splice sensitivity; `rebveal align` prints a warning and continues.

`rebveal run` checks that the index directory holds `SA`, `Genome` and `chrName.txt` before
it starts.

`fetch-index` verifies every unpacked file against the md5 manifest it downloads
(`GRCh38-EBV1complete.md5`, kept next to the index directory).

## Using an index you already have

A combined index built for another tool works if its EBV contig is named `NC_007605.1`, or
`V01555.2` (alone, or with both extra contigs). Other names need `gtf:` and
`pipeline.ebv_contigs:` in `study.yaml`, and you lose the packaged mask and splice catalog.

Two common cases:

- The Cell Ranger GRCh38 reference has no EBV. Build a combined index.
- Some GRCh38 analysis sets include EBV as a decoy named `chrEBV`. rebveal doesn't
  recognize that name. Rebuild with the packaged FASTA so the names match.

## Known traps

| Trap | What happens | Guard |
|---|---|---|
| EBV-only index | human reads counted as EBV, calls inflate | none in code. Always pass `--host-fasta` |
| Frame mismatch between index and annotation | zero reads assigned to genes | the build stops with `NoEbvReadsError` |
| Index built for shorter reads than yours | fewer spliced reads detected | `align` warns |
| `--solo-strand Unstranded` | antisense BART reads credited to the lytic genes they overlap | `align` defaults to `Reverse`; `run` warns when the measured strand disagrees |
| Multimappers dropped | W-repeat and EBNA-LP read as zero | `align` defaults to `Unique EM` |
| Stale alignment after switching index | old outputs reused | rerun with `--force` or a new `output_dir` |
