# Reference integration audit: what must be true for a rescue run to be correct

> **Developer note.** Design history for the reference-resolution code, written at the version in the title. Users don't need it. Current behavior: [build_index.md](build_index.md).

Status: **all 5 fixed in 1.9.1** (`02e29e4`). Found after 1.9.0 shipped; 1.9.0
had fixed only the GTF, FASTA and mask.

Measured end-to-end on the Raji fixture through `run_splice_scan`:

| | 1.8.0 | 1.9.0 | 1.9.1 |
|---|---|---|---|
| `total_spliced` | 151 | 151 | **218** |
| `canonical_spliced` | 57 | 150 | **217** |
| `noncanonical_spliced` | 94 | 1 | 1 |
| cells with a gene | 0 | 52 | **57** |

The 1.9.0 → 1.9.1 jump in `total_spliced` is the short introns that were being
dropped outright; the 1.8.0 → 1.9.0 jump in `canonical` was motifs being scored
against the wrong genome.

**The rule, restated because it was broken twice:** adding a resolver is not the
fix, wiring every consumer to it is. 1.9.0 shipped `resolve_reference_set` and
left three consumers on module defaults. 1.9.1 initially repeated this exactly:
`get_classifier_for_contigs` was added and neither consumer called it. Assert on
the CONSUMER, never on the helper.

The pattern is always the same: a packaged reference is selected by a
module-level default instead of by the data. `_reference_set.resolve_reference_set`
exists to end this, and the remaining work is wiring, not design.

## The chain is the authority for any coordinate lift

`reference/v01555_to_nc007605.chain.tsv`. **The offset is not a constant**,
four blocks, and a flat `+12288` is wrong for the BART/RPMS1/LMP1 region:

| V01555.2 | NC_007605 | offset (NC = V + offset) |
|---|---|---|
| 1-12,159 | 1-12,159 | 0 |
| 47,614-137,955 | 35,326-125,667 | −12,288 |
| 137,956-152,008 | 125,667-139,719 | −12,289 |
| 152,009-172,281 | 151,551-171,823 | **−458** |

V01555.2 12,160-47,613 has **no** NC equivalent. `tools/twist/lift_v01555_to_nc007605.py`
implements the lift; use it rather than arithmetic.

---

## 1. Fixed: `SHORT_INTRON_TARGETS` was NC-coordinate (2.26x signal loss)

`_splice_scan.py:62`, live at `:357`. An intron under `MIN_N_GAP` (500 bp) is
kept **only** if it matches this list, so a wrong list silently DROPS junctions
before anything can classify them.

Measured on the Raji fixture (a real rescue BAM, ground-truth latency III):

| | short-intron reads kept |
|---|---|
| current NC list | **65** |
| chain-lifted V01555.2 list | **147** (2.26x) |

Specifically lost:
- `47794-47877`, **n=70**, EBNA-LP terminal acceptor (Y1/Y2), a latency III diagnostic
- `157196-157303`, **n=12**, RPMS1 exon 3-4 (BART; the only polyadenylated EBV RNA in latency 0/I)

The correct V01555.2 coordinates are already written in the comments beside the
NC ones. Only the four W-repeat entries (273/459/789/1197) work today, because
they sit in the offset-0 block, which is exactly why the Raji splice test
showed LMP2A junctions and nothing else.

## 2. Fixed: the junction classifier defaulted to NC_007605

`splice/classifier.py:188` (`get_default_classifier`) and `:48`
(`from_reference`), plus `splice/loaders.py:82`.

A complete, native **V01555.2 pattern set already exists**,
`splice/references/v01555_2.yaml`, 23 patterns over 14 genes, derived from 8 LCL
samples with per-pattern literature provenance. Nothing selects it. Its
docstring calls V01555.2 "legacy", which is backwards: V01555.2 is the current
substrate and NC_007605 is the hyb-path reference.

**22 of 23 patterns differ between the two files.** Feeds
`_call_internal.classify_junction_latency` and `_latency_composition`, so the
latency flags (`ebna1_active`, `bzlf1_active`, `rpms1_active`…), the EBNA1
corroboration and the lone-EBNA2 guard all run blind on rescue data.

Introduced by `c257948` ("migrate splice classifier + short-intron + polyC
constants to NC_007605"), the same commit as defect 1.

## 3. Fixed: the primer-panel guard was INVERTED

`_build_pickle.py:1004`:

```python
if panel is not None and panel.reference != EBV_CONTIG:   # EBV_CONTIG is a CONSTANT
```

`EBV_CONTIG` is `DEFAULT_EBV_CONTIGS[0]`, permanently `"NC_007605.1"`, not the
contig the reads are on. `count_bam` has the real list and even stores it
(`stats["ebv_contigs"]`, line 1029). Demonstrated:

| panel | guard verdict | correct for a rescue BAM? |
|---|---|---|
| builtin `v2` (NC_007605.1) | **passes** | no, amplicons ~12 kb off |
| `primers/v2.yaml` (V01555.2) | **rejected** | yes |

So the guard admits the wrong panel and blocks the right one. Compare against
the resolved set's contigs instead.

## 4. Fixed: only NC primer panels were reachable by name

`_enriched.py:24` hardcodes `_PRIMER_DIR = reference/primers/nc007605`. The
V01555.2 panels exist (`primers/v1.yaml`, `primers/v2.yaml`) but are loadable
only by explicit path, and **v2.1 / v2.2 / v2.3 have no V01555.2 version at
all**. `in_amplicon` is live at `_build_pickle.py:418`, so an EBVseq run on
rescue substrate filters reads by NC amplicon windows.

## 5. Fixed: `_splice_scan.CONTIG_NAME` pinned NC_007605.1

`_splice_scan.py:47`. 1.9.0 gave `run_splice_scan` a `ref_set` parameter, but
the module's `main()` path still calls `load_reference(EBV_FASTA, CONTIG_NAME)`.

---

## Not defects (checked, deliberate)

- `_capture_mode.HYB_*`, the hyb path is intentionally NC_007605 and
  `assert_hyb_reference` enforces it.
- `_capture_splice.DEFAULT_CATALOG_PATH`, guarded since `dcc42ca`.
- polyC island coordinates, comments only; masking is data-driven via the BED.
- `R/`, `tools/`, no runtime genome pins (`tools/` are dev utilities).
- Config surface, `gtf`, `ebv_contigs` and `reference_fasta` are all
  user-overridable from the study YAML.

## What was swept

Module-level packaged-reference defaults; `from_reference` and reference-name
string literals; every 4-6 digit numeric literal in EBV coordinate range across
`src/rebveal/` and `src/rebveal/splice/`; EBER coordinates; genome-length
assumptions; all packaged `.yaml`/`.bed`/`.tab`/`.gtf` data files; singular-vs-plural
`EBV_CONTIG` usage; `R/` and `tools/`.

## The rule this audit exists to enforce

**Nothing may select a reference by module-level default.** Every consumer takes
the resolved `ReferenceSet`. A guard must compare against the *data*, not
against a constant, defect 3 is a guard written specifically to prevent this
class of bug, which fails because it validates against the wrong thing.


## How each was fixed (1.9.1)

1. Targets lifted per build through `reference/v01555_to_nc007605.chain.tsv`
   and matched against the read's own contig. `nc_to_v01555` returns None for
   unmappable coordinates rather than inventing a locus.
2. `splice.get_classifier_for_contigs`, wired into BOTH `_call_internal` and
   `_latency_composition`. `_run` records the resolved contigs in
   `call_config.yaml` as the handoff. `_latency_composition._classifier()` is
   deliberately a function, not a module singleton, binding at import time is
   how the NC default became universal.
3. `panel_matches_contigs(panel_reference, contigs)` compares against the BAM's
   own header. Not the `ebv_contigs` allowlist either: its default names both
   genomes, so it matches whatever it is asked.
4. `panel_path_for_reference(name, reference)` returns None rather than
   substituting another build's file, and trusts the file's own `reference:`
   field over the directory convention.
5. `CONTIG_NAME` is overridable via `REBVEAL_CONTIG`; `main()` loads every
   contig in the FASTA instead of one pinned name.
