#!/usr/bin/env python3
"""Regenerate src/rebveal/reference/ebv_v01555.2.gtf from the APPROVED mapping table.

Provenance for the 2026-07 EBV GTF re-annotation. Deterministic, reproducible
from the repo alone:  `python3 tools/gtf_reannotation/build_gtf.py`

The current rebveal GTF was systematically mislabeled: its gene_id strings were
shifted off their true V01555.2 coordinates (64 of 101 features carried the
wrong gene_id for the locus they sat on). This script rebuilds the GTF from the
APPROVED NC_007605 -> V01555.2 mapping table (one row per gene, sequence-anchored
and cross-checked; see the Task 2 report).

Rules:
  * Preserve the current GTF header comment block verbatim.
  * "set X -> coords" action: emit one `exon` line per exon at the
    true_v01555_coords, gene_id/gene_name = normalized caller gene id, strand
    from the table, synthetic transcript_id "<gene_id>_t1" (transcript_id is not
    used by the caller; gene_id is the load-bearing key).
  * Leave unchanged (copy current-GTF lines verbatim): the 8 verified-correct
    genes EBER1, EBER2, EBNA1, BYRF1_EBNA2, EBNA3B, EBNA3C, BZLF1, BRLF1.
  * Preserve the 4 NC_007605 liftover genes verbatim (rebveal_liftover block):
    BHLF1, BFRF1A, BDLF3.5, LF1.
  * Exclude action "exclude" (LF2, LF3 - B95-8 deletions).
  * "cannot place / leave to current GTF" (BWRF1 W-repeat copies): keep the
    current-GTF BWRF1 lines, except the 9675 locus which the table relabels to
    BCRF1.

Naming normalization (NC_007605 dash/slash forms -> caller/normalized gene_id):
  EBNA-3A       -> EBNA3A        (required by CLEAN_LATENCY_GENES)
  BSLF2/BMLF1   -> BMLF1         (required by LYTIC_GENES; the SM / EB2 gene)
  BBLF2/BBLF3   -> BBLF2_BBLF3   (slash -> underscore, matches GTF convention)
  BGRF1/BDRF1   -> BGRF1_BDRF1   (slash -> underscore, matches GTF convention)
"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TSV = os.path.join(HERE, "mapping_table.APPROVED.tsv")
GTF = os.path.join(REPO, "src", "rebveal", "reference", "ebv_v01555.2.gtf")

LEAVE_UNCHANGED = {
    "EBER1", "EBER2", "EBNA1", "BYRF1_EBNA2",
    "EBNA3B", "EBNA3C", "BZLF1", "BRLF1",
}
LIFTOVER_PRESERVE = {"BHLF1", "BFRF1A", "BDLF3.5", "LF1"}

NORMALIZE = {
    "EBNA-3A": "EBNA3A",
    "BSLF2/BMLF1": "BMLF1",
    "BBLF2/BBLF3": "BBLF2_BBLF3",
    "BGRF1/BDRF1": "BGRF1_BDRF1",
}

GENE_ID_RE = re.compile(r'gene_id "([^"]*)"')


def parse_current_gtf(path):
    """Return (header_lines, feature_lines, liftover_block_lines)."""
    header, features, liftover = [], [], []
    in_liftover = False
    with open(path) as fh:
        for line in fh:
            raw = line.rstrip("\n")
            if raw.startswith("# === Four lytic"):
                in_liftover = True
            if in_liftover:
                liftover.append(raw)
                continue
            if raw.startswith("#"):
                header.append(raw)
                continue
            if raw.strip():
                features.append(raw)
    return header, features, liftover


def gene_id_of(line):
    m = GENE_ID_RE.search(line)
    return m.group(1) if m else None


def start_of(line):
    return int(line.split("\t")[3])


def emit_exon(gene_id, start, end, strand):
    tid = f"{gene_id}_t1"
    attrs = f'gene_id "{gene_id}"; gene_name "{gene_id}"; transcript_id "{tid}";'
    return f"V01555.2\tNCBI\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}"


def main():
    header, cur_features, liftover_block = parse_current_gtf(GTF)

    body = []  # (start, end, gene_id, line)

    # 1. Verbatim leave-unchanged lines from the current GTF.
    for line in cur_features:
        if gene_id_of(line) in LEAVE_UNCHANGED:
            body.append((start_of(line), int(line.split("\t")[4]),
                         gene_id_of(line), line))

    # 2. BWRF1 W-repeat copies: keep current-GTF BWRF1 lines except 9675.
    bwrf1_kept = 0
    for line in cur_features:
        if gene_id_of(line) == "BWRF1" and start_of(line) != 9675:
            body.append((start_of(line), int(line.split("\t")[4]), "BWRF1", line))
            bwrf1_kept += 1

    # 3. Table-driven "set" actions.
    excluded, set_genes = [], []
    with open(TSV) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            action = row["action"].strip()
            true_coords = row["true_v01555_coords"].strip()
            strand = row["strand"].strip()

            if action.startswith("leave unchanged"):
                continue
            if action.startswith("exclude"):
                excluded.append(row["nc_gene"])
                continue
            if "cannot place" in action or "leave to current GTF" in action:
                continue
            if not action.startswith("set "):
                continue  # (no ambiguous 'resolve by hand' rows in APPROVED table)

            raw_gene = action[len("set "):].split(" ->")[0].strip()
            gene_id = NORMALIZE.get(raw_gene, raw_gene)
            if gene_id in LIFTOVER_PRESERVE or raw_gene in LIFTOVER_PRESERVE:
                continue
            if not true_coords or true_coords == "UNMAPPED":
                continue

            for span in true_coords.split(";"):
                s, e = (int(x) for x in span.split("-"))
                body.append((s, e, gene_id, emit_exon(gene_id, s, e, strand)))
            set_genes.append(gene_id)

    body.sort(key=lambda t: (t[0], t[1], t[2]))

    out = list(header) + [t[3] for t in body] + liftover_block
    with open(GTF, "w") as fh:
        fh.write("\n".join(out) + "\n")

    print(f"WROTE {GTF}")
    print(f"  header={len(header)} body={len(body)} liftover={len(liftover_block)}")
    print(f"  set-genes={len(set_genes)} BWRF1-kept={bwrf1_kept} excluded={excluded}")


if __name__ == "__main__":
    main()
