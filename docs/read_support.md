# Reads per UMI and the `min_reads_per_umi` floor

rebveal counts molecules (UMIs). This page covers one setting: how many reads a UMI needs
before it counts as a molecule.

## The default

```yaml
pipeline:
  min_reads_per_umi: 1     # default: every UMI counts
```

At 1, a UMI seen in one read and a UMI seen in 40 reads are each one molecule.

In a deeply sequenced library most real molecules are read several times. A UMI seen once
is then more likely a sequencing or PCR error in the UMI, or a stray ambient fragment. On
low-prevalence samples those single-read molecules can make up a large share of the EBV evidence.

The default is 1. Two reasons it stays there:

- Shallow libraries legitimately have about 1 read per UMI, and a floor of 2 would erase them.
- A silent change of default would move every existing number.

**What a floor of 2 removes:** every UMI seen in exactly 1 read. That takes out most
single-read sequencing errors and stray fragments. It also takes out every real molecule
that happened to be read once, and in a shallow library that's most of them.

**When you'd want it:** the library is deep (most molecules are read several times) and
`read_support` shows that a large share of the EBV evidence is single-read. Then run the
call at both floors and report both.

**Where you can't have it:** matrix-counted libraries (`v1`, `v2`, `v2.2` by default).
They keep no reads per UMI. See [below](#matrix-counted-libraries-carry-no-read-support).

rebveal doesn't recommend one floor over the other. Whichever you use is recorded:
`rebveal_diagnostics.json` stores it as `read_support.current_min_reads`.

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
call stage is recomputed.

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

## Where it's implemented

`rebveal._pickle_compat.load_pickle(path, min_reads=...)` applies the floor when the caller
loads the count file. The count file itself always keeps the full `{UMI: reads}` map, so
changing the floor never needs a rebuild.
