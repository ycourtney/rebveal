# Examples

**Verifying an install? Run the smoke tests. They run everything in this directory for you:**

```bash
make smoke                               # Tier 0: no aligner, no data, 2 to 5 min
make smoke-tier1 HOST_FA=chr14.fa.gz     # Tier 1: real STAR, a few minutes
```

See [`smoke/README.md`](smoke/README.md). Tier 0 runs `pytest`, `rebveal selftest`, the 2
demos below and the molecule-table adapter checks. Tier 1 generates a small 10x library
with a known answer, then runs `rebveal build-index` and `rebveal run` on it against a
combined chr14 + EBV index, for both shipped reference frames, and asserts the alignment,
the counts and the calls.

| Directory | What it is |
|---|---|
| `mini/` | a synthetic mini cohort that runs `build-counts` → `annotate-cells` → `call` in a few seconds. No STAR, samtools or Cell Ranger needed. Described below |
| [`bam_demo/`](bam_demo/README.md) | a synthetic BAM through the BAM-based count builder |
| [`smoke/`](smoke/README.md) | the tiered install check |
| [`slurm/`](slurm/README.md) | job templates for running a cohort as a SLURM array |

No sequencing data ships with rebveal. Everything here is generated.

## Mini example (build → annotate → call)

`extract` and `align` need raw FASTQs and STAR, so this example starts one stage later. It
uses a fabricated STARsolo EBV matrix (`mini/solo/`) and a fabricated Cell Ranger
`filtered_feature_bc_matrix` (`mini/filtered/`), and runs the real `build-counts` →
`annotate-cells` → `call` chain on them.

```bash
mkdir -p examples/mini/results

# 1. Build the EBV count file from the synthetic Solo.out matrix.
rebveal build-counts \
    --solo-dir examples/mini/solo --sample-id S1 \
    --out examples/mini/results/rebveal_cell_genes.pkl

# 2. Marker-based B-cell annotation from the synthetic filtered matrix.
#    --cohort rebveal writes rebveal_ncount.csv and rebveal_metadata.csv,
#    the names the caller expects in output_dir.
rebveal annotate-cells S1,examples/mini/filtered \
    --cohort rebveal --out-dir examples/mini/results

# 3. Call. `output_dir: results` in mini.yaml resolves relative to the
#    config file, so this reads and writes examples/mini/results/.
rebveal call --config examples/mini/mini.yaml
```

Expect exit 0 and `examples/mini/results/summary.json`. The fixture has 1 cell (`AAAC`)
with a strong latency III profile (EBER1, EBER2, LMP1, LMP2A) against 200 background
cells, and `summary.json` reports `n_b_cells: 1` and `n_calls: 1`.

This example checks the wiring: the 3 stages run and agree on file paths. A cohort this
small says nothing about the caller's statistics.

`tests/test_examples.py` runs an equivalent in-memory version of this chain.

## What's generated and what's checked in

`examples/make_mini.py`, `examples/mini/solo/`, `examples/mini/filtered/` and
`examples/mini/mini.yaml` are checked in. `python examples/make_mini.py` regenerates the
fixtures byte for byte. Anything under `examples/mini/results/` is your own run output and
isn't tracked. `make smoke` doesn't write there: it runs this chain in a temporary
directory (set `REBVEAL_SMOKE_OUT=/some/dir` to keep the results).
