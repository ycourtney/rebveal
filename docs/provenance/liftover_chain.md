# Task 5: `capture_mode: hyb` preset wiring

Wire the two hyb-capture tiers (Tasks 3-4) into a `capture_mode` config key so
`rebveal run` calls EBV+ cells on TWIST data end-to-end.

## What shipped

New config key **`capture_mode`** (default `standard`; `standard | hyb`), validated
in `load_run_config`. `standard`/absent = legacy behavior; `hyb` routes to the
NC_007605 two-tier path.

**Files touched (worktree only):**

- `src/rebveal/_capture_mode.py` (new), hyb wiring:
  - `HYB_FASTA` / `HYB_GTF` / `HYB_CATALOG` = NC_007605 reference selection.
  - `HYB_STAR_OVERRIDES` = relaxed splice-junction STAR preset (alignIntronMax
    170000 to span the origin-wrap LMP2A intron, SJ overhang mins, score floor).
  - `read_cell_barcodes`, `capture_call_sample` (runs both tiers per sample,
    restricts to the CellRanger cell whitelist, empties → ambient null),
    `combine_tiers` (splice-certain wins label, keeps count stats),
    `write_positive_cells`.
- `src/rebveal/_run.py`:
  - `load_run_config`: default + validate `capture_mode`.
  - `run_pipeline`: one-line guard at top, `hyb` → `_run_capture_pipeline`,
    else the existing body runs verbatim.
  - `_run_capture_pipeline`: extract → `_align_hyb` (NC_007605 + relaxed preset)
    → two-tier call → combined `positive_cells.csv` (+ `summary.json`).
  - `_align_hyb`, `_capture_call` thin wrappers (patchable in tests).
- `src/rebveal/cli.py`: `align --capture-mode {standard,hyb}`; hyb applies
  `HYB_STAR_OVERRIDES` via new `_apply_star_overrides`. Default standard =
  byte-identical STAR command.

**Combined `positive_cells.csv`** columns:
`cell, confidence, matched_junctions, umi, expected_null, pval, fdr`.
`confidence` ∈ {`splice_certain`, `count_only`}; `matched_junctions` populated
for splice hits.

## Standard-path unchanged: how it's guaranteed

- `run_pipeline` branches on `cfg.get("capture_mode","standard") == "hyb"` at the
  very first line; for standard/absent the original function body executes
  unmodified (no edits inside it).
- `align`'s STAR command is only mutated inside `if capture_mode == "hyb"`;
  the standard `_align` wrapper never passes `--capture-mode`, so the arg list is
  identical to before.
- Two regression tests assert this: `capture_mode` absent AND explicit
  `standard` both drive the standard caller only (`calls == ["call"]`, hyb
  wrappers never fire).

## Tests: `tests/test_capture_mode.py` (7)

- Regression: absent + explicit-standard → standard caller only.
- Config default/validation of the key.
- Routing: `hyb` selects NC_007605 (catalog/gtf/fasta) + two-tier caller;
  combined CSV has `confidence` with both tiers; `summary.json` reference =
  NC_007605. Count tier driven by the real `call_counts_over_null` on synthetic
  counts; splice tier by a synthetic catalog-hit dict.
- Unit: `combine_tiers` label precedence; `_apply_star_overrides` in-place replace.

## Result

`PYTHONPATH=src python3 -m pytest tests/ -q` → **213 passed, 3 failed**.
Previously-passing count rose 206 → 213 (7 new). The 3 failures are the
pre-existing STAR-fixture tests (`test_annotate_emits_cell_is_b_cell`,
`test_mini_build_to_call`, `test_run_pipeline_relative_output_dir_end_to_end`),
unchanged by this work.
