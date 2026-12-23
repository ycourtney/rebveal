---
name: Bug report
about: A command failed, or a result looks wrong
title: ""
labels: bug
assignees: ""
---

<!--
Do NOT paste patient identifiers or raw patient data: no names, record numbers, dates of
birth or sequencing reads. Replace real sample names with sample1, sample2. Cell barcodes
and log text are fine.
-->

## What happened

<!-- One or two sentences. What did you expect instead? -->

## The command

```bash
# the exact command that failed
```

## The end of the log

```
# the last 30 or so lines of output, including the full error text
```

## Versions

Output of `rebveal --version`:

```
```

Output of `rebveal selftest` (the last lines are enough if it passes):

```
```

Output of `STAR --version` and `samtools --version | head -1`:

```
```

## The library

- Chemistry (for example 10x 5' v2, 5' v3, 3' v3.1):
- R1 and R2 read lengths:
- `library_prep` in your config:
- Index: from `rebveal fetch-index`, or built yourself (which EBV frame)?
- Operating system, and whether this ran under a scheduler such as SLURM:

## Your config

```yaml
# study.yaml, with paths shortened and sample names replaced if needed
```

## Anything else

<!-- For a result that looks wrong: the header lines (starting with #) of
ebv_positive_cells.csv and the `warnings` list from rebveal_diagnostics.json help a lot. -->
