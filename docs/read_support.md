# Reads per UMI and the `min_reads_per_umi` floor

rebveal counts molecules (UMIs). This page covers one setting: how many reads a UMI needs
before it counts as a molecule.

## What counts as a read

A read here is one sequenced fragment, that is one read pair. On a library with a long R1,
`rebveal extract` recovers cDNA from R1 as well as R2, and both pieces of the same pair
can align. They share a read name, a cell barcode and a UMI, and they count as 1 read.
Secondary and supplementary alignments are never counted.

On a library with a 28 bp R1 nothing is recovered from R1, so every read pair gives 1
alignment and the count is the number of alignments.

Versions before 1.18.0 counted alignments, so on a long-R1 library one read pair could
count as 2 reads and pass a floor of 2. A count file built by one of those versions is
rebuilt by `rebveal run`.

## Count files built before 1.18.0

A count file's `.reference.json` sidecar records `"read_support_unit": "fragment"` when
1.18.0 or later built it. `rebveal call` run by itself checks for that whenever the run
reads read support, which means `min_reads_per_umi` above 1, or the `eber_candidate`
tier (on under `eber_policy: include`). If the sidecar is older, or missing, the call
stops. A missing sidecar is treated like an old one, so deleting it opens nothing.

**Who is unaffected**

- Results made with `min_reads_per_umi: 1` and no `eber_candidate` tier. They never read
  read support, and `rebveal call` still runs on the old file with those settings.
- Libraries with a 28 bp R1, and any library aligned without R1 cDNA recovery. Each read
  pair gave 1 alignment record, so the old count and the new count are the same number.
- Matrix-counted libraries, and a count file with no EBV molecules at all. Neither holds
  read support that could be wrong, and neither triggers the stop.

**Two ways forward when the call stops**

1. Rebuild from the BAM. `rebveal run` recounts an older count file by itself, and
   `rebveal build-pickle` does it directly. This is the measured answer; use it whenever
   `star/ebv_only.bam` still exists.
2. Attest. If the BAM is gone and you know every read pair gave 1 record, say so:

   ```bash
   rebveal call --config call_config.yaml --read-support-attested single_record_per_pair
   ```

   or in the config:

   ```yaml
   pipeline:
     read_support_attested: single_record_per_pair
   ```

   The call then runs on the old counts unchanged. rebveal can't check the statement, so
   it writes it down everywhere a reader will look: a `WARNING` in the log, a `# CAVEAT:`
   line in `ebv_positive_cells.csv` saying the read support is `USER-ATTESTED, not
   measured`, and in `summary.json` a `read_support_unit` entry with
   `"source": "attested"`. A measured file reads `"source": "recorded"`.

Don't attest a long-R1 library that went through `rebveal extract`. Its old counts can be
double, and a floor of 2 would let single read pairs through.

`single_record_per_pair` is the only value accepted. On a count file that already records
fragment counts the attestation does nothing, and the outputs say `recorded`.

**`rebveal run` with the BAM gone.** `rebveal run` needs `star/ebv_only.bam` to recount.
If it's missing and the FASTQs are still there, the run aligns again first and logs why.
If the FASTQs are gone too, it stops before any stage starts and prints the same two
choices.

**`rebveal merge`** writes a sidecar for the merged count file. The unit is carried through
when every arm that holds read support agrees (`fragment`, or `alignment` for arms from
before 1.18.0). Matrix-counted arms hold none and don't vote. If the arms disagree, or one
has no sidecar, the merged file says `unknown`, the merge logs a warning, and
`rebveal call` treats it like a file with no sidecar.

## The default

```yaml
pipeline:
  min_reads_per_umi: 1     # default: every UMI counts
```

At 1, a UMI seen in one read and a UMI seen in 40 reads are each one molecule.

The number of read pairs behind a UMI reflects 2 things: how much that molecule was
amplified, and how deeply the library was sequenced. It doesn't tell you where the
molecule came from. An ambient molecule and a molecule from an infected cell go through
the same PCR and the same sequencer.

So a read floor filters on depth. It can't separate errors from real molecules, or ambient
molecules from cell-derived ones. In the libraries checked so far, molecules seen in a single read pair showed no sign of being
sequencing errors. On low-prevalence samples they can make up a large share of the EBV
evidence.

The default is 1. Two reasons it stays there:

- Shallow libraries legitimately have about 1 read per UMI, and a floor of 2 would erase them.
- A silent change of default would move every existing number.

**What a floor of 2 removes:** every UMI seen in exactly 1 read pair, whatever its origin.
In a shallow library that's most molecules. A cell with many distinct molecules, each read
once, drops out entirely.

**When you'd want it:** as a sensitivity check on a deep library, where most molecules are
read several times. Run the call at both floors and report both.

**Where you can't have it:** matrix-counted libraries (`v1`, `v2`, `v2.2` by default).
They keep no reads per UMI. See [below](#matrix-counted-libraries-carry-no-read-support).

**The rule:**

1. Use 1, the default. Nothing measured so far shows that a floor of 2 removes more wrong
   molecules than right ones.
2. Don't use 2 on a shallow library. If `singleton_fraction` is above about a half, a floor
   of 2 removes most of the evidence and reports depth, with little to say about EBV.
3. On a deep library, 2 is a reasonable second run. If the calls hold, say so. If they
   don't, report both sets and don't pick the one you prefer.
4. Always report the floor you used. `rebveal_diagnostics.json` stores it as
   `read_support.current_min_reads`.

## How to decide

`rebveal_diagnostics.json` → `read_support` shows the run at floors of 1, 2 and 3:

```json
"by_threshold": {
  "1": {"molecules": 1149, "cells": 212, "is_current": true},
  "2": {"molecules": 834,  "cells": 197, "is_current": false},
  "3": {"molecules": 282,  "cells": 115, "is_current": false}
}
```

(Shape only; your numbers will differ.) `singleton_fraction` is the share of molecules
with a single read.

- Small drop from 1 to 2: the calls don't depend on single-read molecules. Either floor is defensible.
- Large drop: many calls rest on one read each. Rerun the call with the floor at 2 and
  report both numbers. In a shallow library a large drop is expected and says little.

```yaml
pipeline:
  min_reads_per_umi: 2
```

Rerunning `rebveal run` with this change reuses the alignment and the count file. Only the
call stage is recomputed. The one exception is a count file built before 1.18.0, which is
recounted from the BAM first (see [What counts as a read](#what-counts-as-a-read)).

## Matrix-counted libraries carry no read support

The floor needs reads per UMI, which only the BAM-counted build records
(`library_prep: none`, `latency16`, or `count_substrate: bam`).

Builds from the STARsolo matrix (`v1`, `v2`, `v2.2` by default) store each molecule with a
read count of 1. On those:

- `read_support` reports every molecule as a singleton. That reflects the file format,
  and tells you nothing about the library.
- A floor of 2 would remove **every** molecule. `rebveal run` refuses that combination
  with a config error before it starts.

Leave the floor at 1 for matrix-counted libraries, or switch them to
`count_substrate: bam` if you need a read floor.

## Templated UMIs: a diagnostic

On a 5' library, R1 is cell barcode, UMI, template-switch oligo (TSO), then cDNA. A few R1
reads hold the barcode followed directly by transcript sequence. The bases read as the
UMI are then the reference sequence 13 bases (1 TSO length) upstream of where the
recovered R1 cDNA aligns. That UMI is set by position, so it can't separate 2 molecules
that start at 1 site.

`rebveal build-pickle` counts these molecules on any library with R1-recovered
alignments. For each counted alignment it compares the UMI with the reference upstream of
the read's 5' end, on either strand, allowing 1 mismatch. Each library's entry in the
`.reference.json` sidecar gets a `templated_umi` record:

| key | meaning |
| --- | --- |
| `n_templated_molecules` | molecules with a matching UMI |
| `n_molecules` | all molecules counted in the library |
| `fraction_templated` | the first over the second |
| `n_alignments_tested`, `n_templated_alignments` | the same at alignment level |
| `expected_by_chance` | matching alignments expected from random UMIs |
| `r1_derived_identified` | `true` when R1-recovered alignments were told apart by read length; `false` means every alignment was tested |

| `n_molecules_collapsed` | molecules removed by the collapse below |
| `collapsed_groups` | one record per `(cell, gene)` group that collapsed |

A library with a count above 0 logs 1 warning line. The record is `null` when no
reference FASTA was loaded.

### What happens to them

A cell's flagged UMIs of one gene are counted as a SINGLE molecule. The reads carry a
full cDNA alignment, so the viral sequence is real; only the molecule count is unknowable,
because the UMI is the reference at the read's position rather than a tag on the molecule.
Collapsing says what the data supports, that at least one transcript of this gene was in
this droplet, and nothing more.

A group of 1 is left exactly as it was. That is deliberate: a genuine random UMI matches
the reference about once per 1,000 tested alignments (`expected_by_chance` reports the
figure for your library), and such a coincidence lands twice in the same cell and gene far
more rarely still. So requiring 2 keeps real molecules that were flagged by chance.

The surviving molecule keeps the group's LARGEST read support, never the sum. The reads
come from different positions, so summing them would let a group clear a read floor that
no single molecule in it clears.

## Where it's implemented

`rebveal._pickle_compat.load_pickle(path, min_reads=...)` applies the floor when the caller
loads the count file. The count file itself always keeps the full `{UMI: reads}` map, so
changing the floor never needs a rebuild. `rebveal._read_support.FragmentTally` counts the
distinct read names behind each UMI when the file is built, and the file's
`.reference.json` sidecar records `"read_support_unit": "fragment"`.
`rebveal._read_support.check_read_support` is the check `rebveal call` runs on that sidecar.
