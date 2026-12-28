# Using rebveal output with Seurat and scanpy

Both recipes read `ebv_positive_cells.csv`, where `call == "high"` marks the EBV+ cells.

Cell IDs in rebveal output are `<sample>_<barcode>` with no `-1` suffix, where `<sample>`
is the name from `study.yaml`. Your object's cell names probably differ (Cell Ranger
appends `-1`; Seurat merges add their own prefixes). The R helper reconciles the common
spellings. In Python, build a matching key first. Either way, check how many calls matched
before plotting anything.

## Seurat

`R/rebveal_seurat.R` holds 2 helper functions. It's a plain file to `source()`, not an R
package.

```r
source("path/to/rebveal/R/rebveal_seurat.R")

seu <- add_rebveal_calls(seu, "results/my_study/S1/ebv_positive_cells.csv")
DimPlot(seu, group.by = "rebveal_call")
table(seu$rebveal_latency, useNA = "ifany")
```

`add_rebveal_calls(seurat_obj, calls_csv, sample_col = NULL, cell_id_fn = NULL)` reads
`ebv_positive_cells.csv` (recommended) or `positive_cells.csv` and adds these metadata
columns:

| Column | Content |
|---|---|
| `rebveal_call` | `TRUE` for a `high` call, `FALSE` otherwise |
| `rebveal_call_level` | `high`, `filtered`, `eber_candidate`, `evidence_only`, or `NA` for a cell rebveal didn't list. `eber_candidate` is unconfirmed and `rebveal_call` is `FALSE` for it |
| `rebveal_latency` | the latency label of a called cell, `NA` otherwise |
| `rebveal_confidence`, `rebveal_fdr`, `rebveal_tier`, `rebveal_stability` | as in the file; `NA` when the file doesn't carry the column |

How cells are matched:

- By default, Seurat cell names are read as `SAMPLE_BARCODE` (a trailing `-1` is ignored),
  or as the bare barcode when the calls cover 1 sample.
- `sample_col = "orig.ident"` names the metadata column that holds the rebveal sample name.
  Use it when cell names carry no sample prefix and the calls cover several samples.
- `cell_id_fn = function(sample, barcode) ...` returns the exact cell name in your object,
  for any other naming.

The helper prints how many calls matched a cell, and stops with example IDs from both
sides when none do. Calls on barcodes your QC removed stay unmatched; that's expected.

A cell without a call is uncalled, which is a weaker statement than uninfected.

## scanpy

```python
import pandas as pd
import scanpy as sc

calls = pd.read_csv("results/my_study/S1/ebv_positive_cells.csv", comment="#")
pos = calls[calls["call"] == "high"].set_index("cell_id")

adata = sc.read_h5ad("my_adata.h5ad")
# Build "<sample>_<barcode>" keys from your object. Adjust to your naming.
key = adata.obs["sample"].astype(str) + "_" + adata.obs_names.str.replace(r"-1$", "", regex=True)

adata.obs["rebveal_call"] = key.isin(pos.index).values
adata.obs["rebveal_latency"] = key.map(pos["latency_program"]).values

assert adata.obs["rebveal_call"].sum() == len(pos), "some calls didn't match a cell"
sc.pl.umap(adata, color="rebveal_call")
```

## A cohort

Each `rebveal run --sample` writes its own answer file. Concatenate them:

```python
import glob
import pandas as pd

calls = pd.concat(pd.read_csv(f, comment="#")
                  for f in glob.glob("results/my_study/*/ebv_positive_cells.csv"))
```

## Sending your cell types to rebveal

Going the other way, export your annotation as the `metadata:` CSV described in
[getting_started.md](getting_started.md) (step 5).

```r
source("path/to/rebveal/R/rebveal_seurat.R")
export_for_rebveal(seu, out_dir = "rebveal_in", cohort_name = "my_study",
                   sample_col = "orig.ident", celltype_col = "celltype")
```

This writes `rebveal_in/my_study_metadata.csv` (`cell,celltype,is_b_cell`, with
`cell = SAMPLE_BARCODE` and no `-1` suffix) and `rebveal_in/my_study_ncount.csv`
(`sample,barcode,nCount_RNA`). Point `metadata:` at the first. `rebveal run` builds its own
depth table, so the second is only for a standalone `rebveal call`.

- The values in `sample_col` must equal the sample `name`s in `study.yaml`, and must be
  unique per library. The function stops if 2 cells share a sample and barcode.
- `is_b_cell` comes from a regular expression on the labels (`bcell_regex`). Check the
  B-cell count the function prints against your annotation.

From scanpy, write the same 2 columns yourself:

```python
key = adata.obs["sample"].astype(str) + "_" + adata.obs_names.str.replace(r"-1$", "", regex=True)
pd.DataFrame({"cell": key.values, "celltype": adata.obs["celltype"].values}).to_csv(
    "celltypes.csv", index=False)
```
