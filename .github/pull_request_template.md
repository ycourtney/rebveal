## What this changes

<!-- One or two sentences, and the issue it closes if there is one. -->

## Why

## How it was checked

- [ ] `python -m pytest tests -q` passes
- [ ] `make smoke` passes
- [ ] `make smoke-tier1 HOST_FA=chr14.fa.gz` passes (needed for changes to extract, align, the count builders or the reference files)
- [ ] A test fails without this change and passes with it

## Does it change results?

<!-- Could the same inputs give different calls, counts or output columns after this
change? If yes, say how, and add a "Changed" line to CHANGELOG.md. -->

- [ ] No change to calls, counts or output files
- [ ] Yes, described above and in `CHANGELOG.md`

## Checklist

- [ ] Docs updated for any changed command, flag, config key, output column or default
- [ ] `CHANGELOG.md` has a line for this change
- [ ] No patient identifiers, real sample names, unpublished results or site-specific paths
- [ ] Commit messages follow Conventional Commits
