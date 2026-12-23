# Task 4: Counting-based sensitivity tier (`_capture_counts`)

## What shipped
- `src/rebveal/_capture_counts.py` exposing
  `call_counts_over_null(cell_umi, empty_umi, ncount=None, fdr=0.01) -> dict[str, dict]`
  plus the optional helper
  `count_unique_ebv_umis(bam_path, feature_gtf) -> (cell_umi, per_gene)`.
- `tests/test_capture_counts.py` (6 tests, synthetic).

## Role
Lower-confidence complement to the splice-certainty tier (`_capture_splice`).
The splice tier only calls on a base-for-base catalog junction match, so it is
blind to cells that carry real EBV signal but no *captured* splice. This tier
recovers those by testing each cell's unique-map (MAPQ255) EBV UMI count against
the empty-droplet ambient null.

## Two TWIST defenses
1. **Unique-mapping only (MAPQ 255).** Enforced when building `cell_umi` /
   `empty_umi`; the optional BAM helper drops any read with
   `mapping_quality != 255`. Real EBV reads map uniquely; the mismapped-chimera
   artifact is mostly multimapped and is excluded.
2. **Empty-droplet null.** The ambient rate `mu0` is estimated per-sample from
   empty droplets. A cell is called only if its count is significantly above
   that floor after BH FDR. Optional `ncount` (per-cell depth) scales the null
   expectation proportionally to depth (log-slope 1), so a deep non-B-like cell
   is held to a higher expectation and is not called merely for being deep,
   the historical TWIST specificity failure.

## Method
```
mu0 = mean(empty_umi)                        # ambient rate (see reuse note)
mu0 = max(mu0, floor)                         # guard degenerate all-zero pool
for each cell c:
    pred = mu0 * (ncount[c] / median_cell_depth)   if ncount given else mu0
    dev  = compute_enrichment_deviance(obs_c, pred)
    p_c  = chi2.sf(dev, 1)  if obs_c > pred else 1.0   # one-sided
fdr = bh_fdr(all p_c)
return {c: {umi, expected_null, pval, fdr} for c where fdr[c] < fdr_threshold}
```

## `_call_internal` machinery: reused vs written fresh
The reusable stats in `_call_internal` (`bh_fdr`, `compute_enrichment_deviance`,
`fit_poisson_glm`, `neg_poisson_ll`, and the `chi2.sf(dev,1)` p-value in
`calibrate_threshold`) are **nested functions inside `_call_internal.main()`**,
so they cannot be imported without refactoring that module, which the task
forbids. Handling:

- **Reused (verbatim port, source function named in each docstring):**
  - `_bh_fdr` <- `_call_internal.main().bh_fdr`
  - `_compute_enrichment_deviance` <- `_call_internal.main().compute_enrichment_deviance`
  - the **one-sided `chi2.sf(deviance, 1)`** p-value route <- exactly what
    `_call_internal.main().calibrate_threshold` uses to test non-B cells.
  This tier's calibration is the same skeleton as `calibrate_threshold`
  (fit null rate -> per-cell enrichment deviance -> chi2 p -> BH FDR -> call),
  with empty droplets as the null instead of non-B cells.
- **Not ported (would be dead code here):** `fit_poisson_glm` / `neg_poisson_ll`.
  The main caller regresses the ambient rate on `log_depth`; empty droplets
  arrive here as a bare count list with no per-droplet depth, so that GLM
  collapses to its intercept-only special case whose MLE is exactly
  `mean(empty_umi)`. `mu0` is set to that mean directly (documented in the
  module), avoiding a degenerate zero-variance `polyfit` (and its LAPACK noise).
- **Written fresh:** empty-droplet-null orchestration, optional depth scaling of
  the per-cell expectation, the ambient-rate floor guard, and the optional
  `count_unique_ebv_umis` BAM front-end (MAPQ255 filter + UMI dedup + GTF
  overlap assignment, reusing `_splice_scan.get_barcode` for cell identity).

## Test result
`PYTHONPATH=src python3 -m pytest tests/test_capture_counts.py -q` -> **6 passed**.
Covers the 3 mandatory cases (enriched cell called; ambient cell not; non-B-like
ambient cell not), plus a high-depth non-B specificity trap, an all-ambient
cohort (zero calls), and multiple enriched cells all recovered. The FDR-passing
set equals exactly the enriched cell(s) in each case.

Full suite: 206 passed, 3 pre-existing failures (`test_annotate`,
`test_examples`, `test_run`, `FileNotFoundError` for external tools/data,
fail identically with this task's files stashed).
