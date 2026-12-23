# Younis cohort manifest

Public SRA accessions for a systemic lupus erythematosus (SLE) and healthy control (HC)
cohort: NCBI BioProject PRJNA1301449 (Younis et al. 2025, *Science Translational Medicine*).
It's listed here as a public dataset you can run rebveal on.

## Samples

The BioProject holds 17 gene expression runs. `manifest.tsv` lists 16 of them, 8 SLE and
8 HC. `SRR35978551` is left out because its data couldn't be used when the manifest was
built.

| Status | n | Donor labels (from the SRA `LibraryName` field) |
|---|---|---|
| HC | 8 | HC1, HC2, HC4, HC6, HC7, HC8c, HC9, HC10 |
| SLE | 8 | SLE1, SLE2b, SLE4, SLE4p, SLE6, SLE7, SLE8b, SLE9 |

Library names in the BioProject follow `{HC|SLE}{N}[suffix]_{gex|bcr|cit}`. All 16 rows in
the manifest are `_gex` libraries.

`manifest.tsv` columns: `sample_id` (the SRA run), `project`, `disease_status`,
`patient_id` (the public donor label) and `sra_bioproject`.

## Running it

1. Download the FASTQs for each run from SRA.
2. Run Cell Ranger on them.
3. Write a `study.yaml` with one `samples:` entry per run and `library_prep: none`, then
   follow [docs/getting_started.md](../../docs/getting_started.md).

Confirm the chemistry from the SRA records before you choose a whitelist, `umi_len` and
`solo_strand`. The BioProject pairs each gene expression library with a BCR library, which
points to the 10x 5' kit; `737K-august-2016.txt` is the whitelist for the v2 chemistries
(10 nt UMI). The whitelist table in the walkthrough lists the others.

No rebveal results for this cohort are stored in the repository.
