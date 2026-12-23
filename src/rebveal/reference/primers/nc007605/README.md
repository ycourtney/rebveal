# EBVseq primer panels, NC_007605 coordinates

Panels are per EBVseq version. Call each primer-enriched library with the
panel matching the primers that made it (`rebveal build-pickle --library-prep
<prep>`, or `library_prep:` in a `rebveal run` config). Hybridization-capture
libraries use no panel. The V01555.2 builds of the same panels sit one level
up.

| Panel | Primers | In the public package | Use for |
|---|---|---|---|
| `v1.yaml` | 23, of which 21 map | yes | libraries prepped with the published v1 pool (Younis et al.); BZLF1 and LMP2_a are omitted because they have no hit within 2 mismatches |
| `v2.yaml` | 24 | no | v2-prepped libraries |
| `v2.2_physical.yaml` (name `v2.2`) | 16 | no | v2.2-prepped libraries |

The v2, v2.2 and latency16 panel files are not distributed with the public
package. They are available from the author on request. Put them in a
directory with this layout and name it with `REBVEAL_PANEL_DIR` or
`panel_dir:` in your study.yaml:

    <dir>/<name>.yaml             panels in V01555.2 coordinates
    <dir>/nc007605/<name>.yaml    panels in NC_007605 coordinates

Regenerate `v1.yaml` with `tools/build_primer_reference.py v1` (defaults to
NC_007605). See `../schema.md` for the file format.
