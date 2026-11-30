#!/usr/bin/env python3
"""Counts drawn in ED Fig. 9a,b: haplotypes retained after each QC filter, per chromosome.

The filters are applied in the order of the figure (Err = 0, then COLLAPSE = 0, then
COLLAPSE_VAR = 0), with the join rule of ../scripts/QCfilter_apply.R: a contig is kept on
chromosome c when it appears in the input BED of c and its (c, centromere) row in the QC
table passes. "Unfiltered" is the number of contigs in the input BED of c.

Usage: python3 edfig9_counts.py <aggregate_qc_v4.curated.tsv> <PER_CHR_BED_DIR>
Writes a TSV to stdout (chrom, four stage columns, then a total row) and stops with an
error if no contig of the BEDs is found in the QC table, so a naming mismatch cannot
produce a table of zeros.
"""
import csv
import gzip
import os
import sys
from collections import defaultdict

CHRS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
STAGES = [
    ("Unfiltered", None),
    ("No Erroneous", ["_n_Err"]),
    ("No Collapsed", ["_n_Err", "_n_COLLAPSE"]),
    ("No Collapsed (with Variants)", ["_n_Err", "_n_COLLAPSE", "_n_COLLAPSE_VAR"]),
]


def num(x):
    return 0.0 if x in (".", "") else float(x)


def main(qc_path, bed_dir):
    contigs = {}
    for c in CHRS:
        path = os.path.join(bed_dir, f"pangenome.{c}.centromere.KS_human_CHM13.presmoothed.region.bed")
        # the committed inputs are gzipped
        with (open(path) if os.path.exists(path) else gzip.open(path + ".gz", "rt")) as f:
            contigs[c] = {line.split("\t", 1)[0] for line in f if line.strip()}
    rows = defaultdict(list)
    with open(qc_path, newline="") as f:
        for d in csv.DictReader(f, delimiter="\t"):
            if d["region"] == "centromere":
                rows[d["chromosome"]].append(d)
    matched = sum(len(contigs[c] & {d["contig"] for d in rows[c]}) for c in CHRS)
    if matched == 0:
        sys.exit("error: no BED contig matches a QC-table contig (check the contig naming)")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["chrom"] + [s for s, _ in STAGES])
    totals = [0] * len(STAGES)
    for c in CHRS:
        counts = []
        for i, (_, flags) in enumerate(STAGES):
            if flags is None:
                n = len(contigs[c])
            else:
                ok = {d["contig"] for d in rows[c] if all(num(d[k]) <= 0 for k in flags)}
                n = len(contigs[c] & ok)
            counts.append(n)
            totals[i] += n
        out.writerow([c] + counts)
    out.writerow(["total"] + totals)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
