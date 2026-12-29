# Changelog

Notable changes to rebveal, newest first. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versions follow
`MAJOR.MINOR.PATCH`; while the tool is in beta, a minor release can change calls, so read
the "Changed" sections before re-running a study on a new version.

## [1.18.0] - 2026-12-28

**This release changes calls on standard libraries.** Read "Changed" before re-running.

### Added

- **`junction_read_counts` in the splice-scanner CSV**, reads per canonical junction as
  `516-5938:1|6611-9857:4`. The scanner collected its junctions in a set, which threw away
  exactly the number the gate above needs. A CSV written before 1.18.0 has no such column:
  the caller then falls back to the total canonical count, which settles the single-read
  case and otherwise refuses to guess, naming the re-run in its message.

### Changed

- **The splice-certain tier now needs 2 reads on the latency junction.** That tier promotes
  a cell to `high` on structure alone, with no ambient test, on the argument that its claim
  is about the read rather than the read's rarity. The hole in that argument: the structure
  proves the MOLECULE is genuine EBV latency mRNA, not that the molecule was transcribed in
  that droplet's cell, and ambient is genuine mRNA in the wrong droplet. Measured on two
  cohorts, every doubtful splice-certain call was the single-read one, while the defensible
  ones carried 4 to 198 reads (`docs/validation_results.md`). On 62 ANCA libraries this
  moves exactly 1 cell of 19 `high` down to `evidence_only`, where it is still reported.
  Set `pipeline.min_latency_junction_reads: 1` to restore the old behaviour.
- **`eber_policy` now defaults by library.** With `library_prep: none` (standard 10x gene
  expression) the default is `include`: EBER1 and EBER2 count as latency evidence. Every
  enriched prep (`v1`, `v2`, `v2.2`, `latency16`, `twist`) keeps `exclude`. An explicit
  `eber_policy:` in the config always wins, so a config that already sets it is unaffected.
  Before this release the default was `exclude` everywhere, and a standard library whose
  EBER reads looked like real per-cell signal stopped with a message telling you to set
  `include`. A standard-library config with no `eber_policy` line now calls more cells
  than it did under 1.17.4. To reproduce 1.17.4 numbers, set `eber_policy: exclude` and
  `eber_policy_ack: true`.
- `rebveal call` run by itself, without `rebveal run`, has no library prep to read and still
  defaults to `exclude`. Pass `--eber-policy include` there for a standard library.
- `eber_policy` has one effective value. `pipeline.eber_policy` in a `rebveal run` config
  used to be passed to the caller without `rebveal run` looking at it, so a run could
  report one policy and apply the other. It's now read as the policy. Setting it and the
  top-level key to different values is a config error, and `downweight` there is refused
  like it is at the top level. `rebveal call` also refuses 2 different values.
- A config with `library_prep: none`, no `eber_policy`, and a sample that declares
  `library: eber`, `twist` or `ebvseq`, or `enriched: true`, now stops at load and asks
  you to set `eber_policy`. The new default would count EBER in an enriched library, where
  it can be a bulk amplicon.
- A v1-format count pickle stops `rebveal call` with a 1-line message saying to rebuild
  it. It used to end in a traceback.

### Added

- **A new `call` value, `eber_candidate`, in `ebv_positive_cells.csv`.** A B cell with
  fewer than 2 latency molecules is never tested. Under `eber_policy: include`, on a
  BAM-counted library, such a cell is now marked `eber_candidate` when it holds at least 1
  EBER1/EBER2 molecule with 2 or more read pairs whose UMI passes a screen (no 8-base piece of
  the 10x template-switch oligo, no run of 6 of the same base, only A/C/G/T). Before, it
  was `evidence_only`. A candidate is unconfirmed: it was never tested, has no `fdr`, and
  a single ambient EBER molecule in an uninfected B cell looks identical.
- The tier changes no call. The `high` rows, every `fdr`, `positive_cells.csv`, the rate
  and `n_calls` are the same with it on and off. Code that selects `call == "high"` is
  unaffected; code that assumes 3 `call` values should expect 4.
- A molecule whose UMI the same cell also holds on a non-EBER gene never makes a
  candidate, and a candidate's `why` says how many EBV molecules it holds off the latency
  panel.
- The answer file's header gains an `EBER CANDIDATES (call == eber_candidate): N` line
  directly under the rate, and an ambient-context line: how many empty droplets hold a
  screened EBER molecule, and what that rate predicts among the B cells. An empty droplet
  is a depth-table barcode that isn't a cell, with 10 or more UMIs and at most a tenth of
  the depth of that sample's shallowest 1% of cells; a sample needs 100 of them to count.
  Otherwise the line says `not measured`. `summary.json` gains `n_eber_candidates` and
  `eber_candidate_tier`.
- `pipeline.eber_candidates` (default true, must be `true` or `false`) and
  `rebveal call --no-eber-candidates` switch the tier off.
- `rebveal call --eber-policy {exclude,include}`.
- The answer file says where the policy came from, for example
  `# eber_policy: include (default for library_prep: none)`, and `summary.json` gains
  `eber_policy_source` (`default`, `config` or `cli`) and `eber_policy_check`.
- The EBER data check now runs in both directions. With `eber_policy: include` and a
  library whose EBER reads look like a bulk amplicon, the run continues, logs a warning,
  and puts a `# CAVEAT:` on the answer file naming the libraries. `eber_policy_ack: true`
  silences it.
- **`read_support_attested: single_record_per_pair`**, as `pipeline.read_support_attested`
  or `rebveal call --read-support-attested single_record_per_pair`. For people who kept a
  count file from before 1.18.0 and deleted the BAM: it states that every read pair gave
  1 alignment record (a 28 bp R1, or no R1 cDNA recovery), so the old counts equal
  read-pair counts and `rebveal call` can apply a read floor to them. It changes no count.
  The log, a `# CAVEAT:` line in `ebv_positive_cells.csv`, and `read_support_unit` in
  `summary.json` (`"source": "attested"`) all say the unit was attested by the user and
  not measured. See `docs/read_support.md`.
- `summary.json` gains `read_support_unit`: for each count file, the unit of its read
  support and whether the build recorded it or the user attested it.
- `rebveal merge` writes a `.reference.json` sidecar for the merged count file and carries
  the read-support unit through when the arms agree. Arms that disagree, or an arm with
  no sidecar, give `unknown` and a warning, and `rebveal call` then treats the merged
  file like one with no sidecar. `merge_stats.json` gains `read_support_unit` and
  `read_support_unit_by_arm`.
- `rebveal fetch-index` prints how to cite the index when it finishes.
- **A build-time count of templated UMIs.** A few R1 reads on a 5' library hold the cell
  barcode followed directly by transcript sequence, with no UMI and no TSO. The 10 or 12
  bases read as the UMI are then the reference sequence 13 bases upstream of the recovered
  R1 cDNA, so the UMI is set by position. `rebveal build-pickle` now counts the molecules
  whose UMI matches the reference there (1 mismatch allowed), writes the count and the
  fraction to the pickle sidecar under `libraries.<id>.templated_umi`, and logs 1 warning
  line per library when the count is above 0. It needs the reference FASTA, which the
  packaged references supply by default. See `docs/read_support.md`.
- **Templated UMIs of one gene now count as one molecule per cell.** Such a UMI is fixed
  by the read's position, so one transcript primed at several sites was recorded as
  several molecules. The reads carry a full cDNA alignment, so the viral sequence is real
  and the molecule count is not; collapsing each `(cell, gene)` group states only what the
  data supports. Groups of 1 are left alone, which is what protects the screen's chance
  hits: a real UMI matches the reference about once per 1,000 tested alignments, and twice
  in one cell and gene far more rarely. The survivor keeps the group's LARGEST read
  support, never the sum, so a group can't clear a read floor no molecule in it clears.
  The sidecar gains `n_molecules_collapsed` and `collapsed_groups`. Measured on 62 ANCA
  libraries: 5 molecules of 308 removed, across 2 cells, and **not one call changed**
  (65 called cells, 19 `high`, identical before and after).
- **Empty droplets carrying no viral molecule now enter the ambient GLM.** `empty_vec` is
  built by walking the pickle, which only holds barcodes with a viral read, so every empty
  droplet the caller saw carried EBV by construction: a numerator with no denominator. On
  62 ANCA libraries it saw 56 empties where the depth tables hold 5,049,105 non-cell
  droplets, 54 of which carry a molecule. Supplying depths for non-cell barcodes (the
  metadata stays the authority on what is a cell) now contributes those droplets to the
  ambient null at `y = 0` and their own log depth, and `n_empty_droplets` reports droplets
  ASSAYED rather than droplets that happened to carry EBV. Without them the empty arm of
  the GLM was fit on an all-positive population, which overstates ambient and makes real
  cells harder to call, the exact failure that arm exists to prevent. It never fired on
  ANCA, where the largest library has 20 such barcodes against a `MIN_EMPTY_FOR_GLM` of
  200, so no call was affected; this closes it before it can be.
  Verified on 62 libraries re-called with the full droplet universe: not one call changed.
- The package is on PyPI: `pip install rebveal`.

### Fixed

- **The missing-GEX check now names the fix for a primer-spiked standard library.**
  `library_prep` is top-level and outranks the sample name, so a whole-transcriptome
  library whose cDNA was spiked before the size split resolves to an enrichment kind and
  trips the check, even when its file is named `*_GEX`. The message offered only
  `gex_absent_ack: true` and a config split, and neither fits: the standard library is
  present, and declaring `library_prep: none` for it would default `eber_policy` to
  `include` on a library that carries the EBER amplicon. The message now names
  `library: gex` as the first option, with the condition that makes it correct, and warns
  against using it on a genuinely enriched library. `docs/getting_started.md` gains
  arrangement C with a complete config, and marks where `library_prep: none` is right for
  a standard library and where it is not. No behaviour changed.

- **Results now record their read floor.** Two runs that differed only in
  `min_reads_per_umi` wrote the same `summary.json` and the same header, so a call set
  couldn't say which floor made it. `summary.json` now has a `read_floor` block with
  `min_reads_per_umi`, `min_latency_umi`, `read_support_unit` and `count_substrate`, and
  the same values sit in `provenance`. `ebv_positive_cells.csv` states it near the
  top, for example `# read floor: every molecule seen in at least 2 read pairs`.
  `rebveal verify` prints it. No call changes.
- **A null that was assumed is now reported as assumed.** `threshold_calibrated: true` only
  ever meant that a match threshold was selected. On a library with few or no non-B cells
  it read `true` while 0 known negatives were tested and the dispersion fell back to
  Poisson. The key keeps its meaning, and `summary.json` gains `ambient_null_measured` per
  sample plus an `ambient_null` block with the counts it rested on and the reasons. When
  it's `false`, the answer file carries an `AMBIENT NULL ASSUMED, NOT MEASURED` warning
  directly under the EBV+ and EBER-candidate counts. The test, the thresholds and the calls are unchanged.
- **The read-support note in the run diagnostics says read pairs.** It said "read(s)".

- **One read pair counted as 2 reads on libraries with R1 cDNA recovery.** On a library
  with a long R1 (for example 151 bp), `rebveal extract` recovers cDNA from R1 as well as
  R2. Both pieces of one read pair can align with the same read name, cell barcode and
  UMI. The BAM-counted build counted alignments, so that single sequenced fragment gave
  its UMI a read support of 2. Read support is now the number of distinct read names per
  cell barcode, UMI and gene, over primary alignments.
- Affected: BAM-counted libraries (`library_prep: none`, `latency16`, or
  `count_substrate: bam`) whose R1 is long enough for R1 cDNA recovery. The alignment
  count is as old as the first release in this repository's history (1.7.0). It has
  changed calls since 1.15.0, where `min_reads_per_umi` became settable. A floor of 2 on
  such a library let through molecules seen in a single read pair, which are the ones the
  floor is there to remove.
- **Calls on those libraries can drop** under `min_reads_per_umi: 2` or higher, and so
  can the `>=2` and `>=3` rows of `read_support` in `rebveal_diagnostics.json`.
  Calls at the default `min_reads_per_umi: 1` are unchanged. Libraries with a 28 bp R1,
  and matrix-counted libraries, are unchanged at every floor.
- The `eber_candidate` tier, new in this release, uses the corrected count: 1 read pair
  of EBER does not make a candidate.
- The EBER amplicon check reads median reads per molecule, so its numbers on a long-R1
  library are lower than before.
- A count file's sidecar now records `"read_support_unit": "fragment"`. `rebveal run`
  rebuilds a BAM-counted count file that lacks it. `rebveal call` run by itself stops on
  a count file whose sidecar lacks it, or that has no sidecar, when a read floor above 1
  or the `eber_candidate` tier is in use. The message says what changed, who is
  unaffected, and the two ways forward. A count file with no molecules, a matrix-counted
  one, and any call at `min_reads_per_umi: 1` without the tier are never stopped.
- `rebveal run` on an old count file whose `star/ebv_only.bam` is gone now says so before
  it starts. With FASTQs present it logs that it will align again. With none it stops
  with the choices, where it used to fail inside `extract`.

### Tests and CI

- A golden-output test (`tests/test_golden_read_support.py`): a synthetic long-R1 BAM goes
  through the count build and `rebveal call` at read floors of 1 and 2, and the per-UMI
  read support and the call rows are held against a checked-in file. It fails if read
  support goes back to counting alignments.
- A test that a library with 1 record per read pair (a 28 bp R1) gets the same per-UMI
  counts from the fragment count as from the alignment count used before 1.18.0
  (`tests/test_read_support_short_r1.py`). Synthetic reads only. The same check on a real
  28 bp R1 library is still owed.
- `make smoke-tier1-wheel HOST_FA=chr14.fa.gz` runs the Tier 1 alignment check on the
  built wheel, installed in a new environment, and a `wheel-tier1` CI job runs it on the
  public export. Before this, no job ran the wheel, and no job aligned from the public
  tree.

### Documentation

- The README and `docs/interpreting_results.md` no longer say every call is
  FDR-controlled. Calls from the test are; a `splice`-tier call is made without it, and
  the null is partly assumed when a sample has too few non-B cells.
- Both now say the same thing about ambient: the amount is fit on non-B cells, the gene
  mix comes from EBV-carrying barcodes that aren't cells, and `rebveal run` records no
  depth for empty droplets.
- A new "Know your library" section in `docs/interpreting_results.md`: B-cell-pure
  libraries, a spiked-in capture primer declared as `library_prep: none` (not detected),
  28 bp R1, 3' chemistry, and no empty droplets in the depth table.
- `docs/read_support.md` no longer says a single-read UMI is more likely an error. It
  says what read depth behind a UMI does and doesn't tell you, and gives a rule for the
  floor: default 1, not 2 on a shallow library, report the floor used.
- The EBER section no longer calls EBER on a standard library "real per-cell signal".
- The 55% recall in the detection-floor model is labelled as an assumption.

## [1.17.4] - 2026-12-23

The first release prepared for users outside the lab that wrote it. No change to the
statistics: for the same inputs and settings, the same cells are called as in 1.17.3.
Some inputs that used to run now stop with a message; see "Changed".

### Added

- `rebveal verify <results>` prints the rebveal version, git commit and reference behind a
  result set, and exits non-zero for one that can't say. `--min-version` also fails
  anything older. `rebveal.provenance` exposes the same check to Python.
- `rebveal run` and `rebveal call` warn about config keys that have no effect: a misspelt
  key (with a "Did you mean" suggestion), a real key at the wrong level, and the 3 accepted
  but fixed settings `pipeline.min_latency_umi`, `pipeline.restrict_to_bcells` and
  `pipeline.seed`.
- The preflight warns when STAR is older than 2.7.11b or samtools is older than 1.17.
  Older versions aren't refused.
- A real end-to-end smoke test. `make smoke-tier1 HOST_FA=chr14.fa.gz` generates a 10x 5'
  library with a known answer, runs `rebveal build-index` and `rebveal run` against a
  combined chr14 + EBV index with a real STAR, and asserts the alignment, the counts and
  the calls exactly, for both packaged reference frames.
- `make smoke` gains a `rebveal selftest` step (6 steps in all). `make smoke-quick` skips
  the test suite.
- CI runs the test suite on Python 3.9 to 3.12, and runs `make smoke` and
  `make smoke-tier1` on every push and pull request.
- `examples/slurm/rebveal_preflight.sh`: a shell function that fails a job when the
  installed rebveal isn't the version the job asks for.
- `CONTRIBUTING.md`, `SECURITY.md`, `CODE_OF_CONDUCT.md`, and issue and pull request
  templates.
- An external primer-panel directory. Set the environment variable `REBVEAL_PANEL_DIR`,
  or `panel_dir:` at the top level of a `study.yaml` (also read from
  `rebveal build-pickle --config`), to a directory laid out as `<dir>/<name>.yaml`
  (V01555.2 coordinates) and `<dir>/nc007605/<name>.yaml` (NC_007605 coordinates). It is
  searched before the packaged panels.
- `rebveal selftest` checks the primer panels. A panel that isn't installed is listed as
  `not installed (optional)` and doesn't fail the check.

### Changed

- **The `v2`, `v2.2` and `latency16` primer-panel files are distributed separately.** The
  public package ships the published `v1` panel only. `library_prep: none`, `v1` and
  `twist` work out of the box. `library_prep: v2`, `v2.2` or `latency16` (and
  `rebveal build-pickle --panel` with one of those names) needs the panel files, which are
  available from the author on request, in a directory named by `REBVEAL_PANEL_DIR` or
  `panel_dir:`. Without them the run stops at config load, before any alignment, with one
  message that says so. An install that has the files behaves as before.
- Citation and licence: `CITATION.cff` cites the software alone, and the README carries a
  ready-to-paste citation.
- **Cell IDs in `metadata:` and depth tables are matched more tolerantly, and a failed
  match now stops the run.** Accepted forms: `SAMPLE_BARCODE`, `SAMPLE_BARCODE-1`, separate
  `sample` and `barcode` columns (with or without the `-1` suffix), and a bare `BARCODE` or
  `BARCODE-1` when the config lists exactly 1 sample. Before, an ID with a `-1` suffix
  matched nothing and the run finished with zero calls. A run now stops, with example IDs
  from both sides, when none of a sample's IDs match, when a sample in the run is never
  named in the table, or when 2 different IDs collapse onto one cell.
- **Metadata that covers only some of a run's samples is an error.** Every sample of the
  run needs rows in the `metadata:` table; a sample with none used to be reported as 0
  EBV+ cells.
- **A bare `BARCODE` in `metadata:` is refused whenever the config lists more than 1
  sample, also under `rebveal run --sample` and `--sample-index`.** A one-sample task used
  to accept it and count every row of a cohort-wide table as a cell of that sample.
- **Metadata rows that aren't in the sample's Cell Ranger barcodes are bounded.** Such rows
  still count as cells. A run stops when fewer than 50% of a sample's rows are found
  (`pipeline.metadata_allow_unmatched: true` overrides the stop), and between 50% and 90%
  it continues with a warning and a `# CAVEAT:` line in `ebv_positive_cells.csv`. For a
  sample with `paired_cellranger_dir`, the paired GEX run's barcodes are the reference, so
  labels exported from the paired GEX object pass.
- A `metadata:` or depth table saved as "CSV UTF-8" (with a byte-order mark) is read
  correctly, and cell IDs are taken from an unnamed first column (R and pandas row names)
  when there is no `cell` column. A table with no cell ID column, a cell labelled both B
  and non-B on duplicate rows, zero B cells after labelling, and a sample with counts but
  no row in either table each stop with a message; the first 3 used to end in zero B cells
  or an `IndexError`.
- **`ebv_positive_cells.csv`:** the answer file no longer lists a cell twice, so the count
  of further rows and the evidence ladder in its header drop by the number of formerly
  duplicated cells. The header's first count line reads `EBV+ CELLS (call == high): N`
  (it was `HIGH-CONFIDENCE EBV+ CELLS: N`, which clashed with the `confidence` column of
  `positive_cells.csv`). `n_latency_umi` now counts distinct molecules like `n_ebv_umi`,
  so it can't exceed it: a molecule in exons shared by LMP2A and LMP2B was counted twice.
  `n_latency_loci` is filled in (it was always blank). The header defines these columns,
  and its false-positive and dispersion notes are reworded in plain terms. The calls, and
  every column of `positive_cells.csv` the test uses, are unchanged.
- `positive_cells.csv` writes the `umi_EBNA-LP` column once (it appeared twice).
  `splice/splice_scanner.csv` fills `is_known_cell` and `is_b_cell` from the run's cell
  labels (both were `False` on every row).
- `library_prep: twist` with a STAR index that isn't in the NC_007605 frame is reported by
  the preflight with the fix, in place of a traceback after extraction.
- The error for an enriched-only config states what one config supports: run the GEX
  libraries in their own config, set `gex_absent_ack: true` in the enriched one, and use
  `paired_cellranger_dir` for the cells.
- `rebveal fetch-index` stops before downloading unless free space covers the bytes still
  to download plus the unpacked index (`--skip-space-check` overrides). A part that stays
  incomplete after the retries is kept, and re-running resumes it; a part is deleted only
  when it is complete and its md5 is wrong. Unfinished parts are stored as
  `<name>.<md5 prefix>.partial`. A missing checksum or an empty manifest is an error.
  HTTP 429 and 5xx are retried, honouring `Retry-After`. Disk-full, unpack and connection
  errors print one line with the command to re-run.
- `PROVENANCE.json` is removed before a re-unpack starts, and `rebveal run` and
  `rebveal align` warn when a fetched index has none.
- `rebveal run` prints one line for each stage it skips on a rerun
  (`S1: extract: reusing existing output (use --force to redo)`), prints its log lines on
  stderr with a `[rebveal run]` prefix, and prints each ignored-config-key warning once.
- `--help` for every subcommand is rewritten in plain terms. `rebveal run --help` no
  longer says `cellranger_dir` must hold the Cell Ranger BAM (only the filtered matrix is
  read), and `rebveal align --help` shows `45%` where it showed `45%%`.
- `rebveal build-pickle --library-prep latency16 --panel ...` explains that a BAM-counted
  prep applies no panel.
- `rebveal_diagnostics.json`: `read_support.note` states the default floor (1) and what a
  floor of 2 removes, without recommending a value; the detection-floor `report` spells
  out its assumptions.
- A STAR failure on Apple Silicon that names `geneInfo.tab` adds a hint to use an x86_64
  STAR.
- `make smoke` and `make smoke-quick` write the mini example's results to a temp
  directory (`REBVEAL_SMOKE_OUT` keeps them) and leave the working tree clean.
- **`pipeline.min_reads_per_umi` above 1 on a matrix-counted library is a config error.**
  The STARsolo matrix (the default substrate for `v1`, `v2` and `v2.2`) records no per-UMI
  read counts, so such a floor used to drop every molecule and the sample read as empty.
  Set it to 1, or count from the BAM with `count_substrate: bam`.
- **`rebveal fetch-index` needs about 60 GB free at the peak, down from about 85 GB, and
  deletes the downloaded parts once the index has verified.** `--keep-archive` keeps them.
- **`ebv_positive_cells.csv`:** the `tier` column is now `T3` or `splice` (it was `T3` on
  every called row), and the header legend lists the 3 `call` values that occur (`high`,
  `filtered`, `evidence_only`). It used to describe a `marginal` value that nothing assigns.
- `examples/slurm/study_cohort.yaml` defaults to `library_prep: none`. The SLURM scripts
  take every site-specific setting from environment variables and the `sbatch` command
  line, and need no editing.
- `environment.yml` requires STAR 2.7.11b or newer and no longer pulls from the `defaults`
  channel.

### Fixed

- `rebveal fetch-index` no longer ends in a `KeyError` after a complete download. It also
  streams the 7 archive parts straight into the extractor, resumes a half-downloaded part,
  recognises a finished index, checks free space before it starts, and prints progress.
- `rebveal align` decompresses with `gzip -dc` in place of `zcat`, which reads only `.Z`
  files on macOS and BSD. It accepts gzipped or plain FASTQs, and names the problem when
  the 2 inputs are mixed.
- `ebv_positive_cells.csv`: a cell removed by the composition filter and then called on
  its splice junction was written twice, as `high` and as `filtered`. It now has one `high`
  row. The `why` text for a splice-only call no longer says it passed the significance test.
- `rebveal build-pickle --library-prep` accepts `latency16`, like a run config does.
- `R/rebveal_seurat.R`: `add_rebveal_calls` reads the files rebveal writes today
  (`ebv_positive_cells.csv` or `positive_cells.csv`) and stops when no call matches a cell.
  `export_for_rebveal` writes `cell = SAMPLE_BARCODE` with no `-1` suffix.
- First-run config mistakes (a YAML syntax error, a config that isn't a mapping, a missing
  key, a missing index, STAR or samtools not on `PATH`) give one line with a next step
  in place of a traceback.
- `make smoke` passes again. Its adapter step expected a gene name the annotation had
  since merged into `BART`.
- The mini example's fixtures are reproducible byte for byte, so running the test suite
  no longer modifies tracked files.

### Removed

- The unused `_extract_align.sh` alignment template inside the package.
- An example benchmark script that needed data that isn't public. The demo directory it
  lived in is now `examples/bam_demo/`.

### Documentation

- README and `docs/` rewritten for an outside reader: a linear walkthrough
  (`docs/getting_started.md`), a guide to what a call means and its limits
  (`docs/interpreting_results.md`), and reference pages checked against the code.
- This changelog was condensed. Entries before 1.17.4 are summaries.

## [1.17.3] - 2026-12-07

### Fixed

- A sample with no EBV reads finishes. The build used to stop with `NoEbvReadsError`
  whenever no read landed on EBV. It now stops only on a reference mismatch; a matched
  reference with no EBV reads is built as an empty entry, flagged `zero_ebv_reads`, and
  named as undetermined in a `# CAVEAT:` line of `ebv_positive_cells.csv`.
- A library where STAR mapped nothing raises `ZeroFromFailedAlignmentError`, so an
  alignment failure can't pass as a zero.
- The preflight no longer aborts on a samtools whose `--version` text isn't UTF-8.
- A Python module that is installed but can't be imported on the run node stops the run
  in the preflight, before alignment.
- The calibration plot can no longer fail a finished run.
- `align` no longer advises rebuilding an index whose `sjdbOverhang` is longer than the
  reads need, and reports the EBV junctions an NC_007605 index carries.

## [1.17.2] - 2026-11-27

### Added

- 10x 3' libraries. `solo_strand: auto | Reverse | Forward | Unstranded` in `study.yaml`,
  study-wide or per sample; `auto` reads the chemistry from R1. `extract --r1-cdna auto`
  skips R1 cDNA recovery on 3' reads. UMI length is detected for 3' v2. Tested on synthetic
  reads only.
- A warning when a library's EBV reads sit on the strand the other setting expects.
- An `exclude` column in the metadata CSV sets a cell aside: it's kept out of the B-cell
  set, the non-B negative set and the empty-droplet pool, and is never called.

### Changed

- `solo_strand` defaults to `auto` (it was pinned to `Reverse`). A 3' library with a 28 nt
  R1 still needs `solo_strand: Forward` set by hand.
- Threshold calibration counts non-B cells that carry no viral molecule as negatives. A
  sample that used to fall back to an uncalibrated threshold can now calibrate, which keeps
  its threshold or makes it stricter.

### Fixed

- The answer file says "NOT TESTED" and gives an upper bound when no non-B cell carried a
  viral molecule. It used to report a measured 0%.
- A threshold clamped to the strictest option, because every option missed the
  false-positive target, gets its own caveat.

## [1.17.1] - 2026-10-16

### Fixed

- The hybridisation-capture path writes the counts the detection-floor diagnostics need.

## [1.17.0] - 2026-09-04

### Added

- `rebveal merge` pools the results of an enriched library and its standard partner by
  barcode and UMI.
- `donor` and `library` fields on each sample.
- A two-stream molecule table and a cell-rescue step for cells that the standard cell
  list misses.

### Changed

- A config whose samples are all enriched libraries stops unless `gex_absent_ack: true`
  is set.
- A read that can't be assigned to one strand's gene is recorded as ambiguous. It used to
  be credited to both genes.
- The answer file reports molecules. It used to count (gene, UMI) pairs.

### Fixed

- The answer file says when the null model was assumed and when it was measured, carries
  an unverified EBER exclusion as a caveat, and no longer quotes a false-positive rate
  from another run as its own.

## 1.16 and earlier

Condensed. Calls made before 1.12.0 used an annotation with known errors and shouldn't be
compared with later ones.

- **1.16.0** (2026-09-02). The significance test no longer takes a library-dependent
  branch. The strand-purity scan is limited to the EBV contigs, which removes a quadratic
  slowdown on a combined annotation. Adds `library_prep: latency16`.
- **1.15.0** (2026-08-29). `fetch-index` handles an index published in parts.
  `cellranger multi` output is readable. An `eber_policy` that contradicts the data stops
  the run. `min_reads_per_umi` is settable and recorded. Adds `rebveal run --sample` and
  `--sample-index`; thread count and sort memory size themselves from the job's
  allocation; the preflight executes STAR and samtools.
- **1.14.0** (2026-08-14). Adds `rebveal fetch-index`. Documentation brought back in line
  with the code, with tests that pin it.
- **1.13.x** (2026-08-12 to 2026-08-13). Lytic labels require lytic transcripts. Adds
  `Latency_IIb`, more lytic panel genes, and the evidence ladder in every answer file.
  Fixes a blank `latency_program` on called cells.
- **1.12.0** (2026-08-11). A large correction of the V01555.2 rescue annotation: BART
  annotated, EBNA-LP and LF1 fixed, the coordinate chain corrected, masks extended to the
  terminal-repeat contig. Latency III becomes reachable in the classifier. Every barcode
  with EBV evidence is reported. A reference record is written beside every count file.
  A reference rebveal doesn't ship can be used through `gtf:`.
- **1.8 to 1.11** (2026-08). `library_prep` becomes a required key. Strand-aware gene
  assignment. Primer panels are checked against the counting reference. The packaged
  references are resolved as one set from the BAM's contigs. Adds
  `rebveal_diagnostics.json`, `paired_cellranger_dir` and the detection-floor model.
  `align` writes a coordinate-sorted BAM, defaults to `--soloStrand Reverse` and
  `--soloMultiMappers Unique EM`, and EBER is excluded from the latency panel by default.
- **1.7.0** (2026-08-04). Combined host + EBV index through `build-index --host-fasta`.
  `extract` takes raw FASTQs and keeps every read. `align` keeps only the EBV-mapped reads.
  Adds the rescue reference files, NC_007605 primer panels and the hybridisation-capture
  path.
- **1.6.0** (2026-07-05). Corrects gene labels in the packaged EBV annotation. Gene labels
  from earlier versions are wrong for several latency genes.
- **1.0 to 1.5** (2026-04 to 2026-07). First packaged releases: the ambient model, the
  per-cell test with FDR control, latency labels, and the command-line stages.
