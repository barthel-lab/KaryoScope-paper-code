#!/usr/bin/env python3
"""Collate run_cen_salvage.sh: centromere_representation_salvage.tsv.

Reads $KS_WORK/a2_step4/job4_centromere/labels/salv_<representation>_<k>.tsv (run_cen_salvage.sh)
and labels_published.tsv (run_job4_cluster*.sh); writes $KS_WORK/a2_step4/centromere_representation_salvage.tsv.
Per representation: minor haplotypes and chromosomes with a split at k = 21/31/51, per-haplotype
major/minor concordance (%) between k values, k = 31 vs published, and how many of the 12
(FISH-validated sample x k) combinations keep a minor haplotype. The computation is the one that made
the committed table (session of 2026-09-03), which read the published calls from
centromere_by_k.tsv; labels_published.tsv holds the same calls.
"""
import os, sys
import pandas as pd

KS_WORK = os.environ.get("KS_WORK", "$KS_WORK")  # see the repository README, Paths
W = KS_WORK + "/a2_step4/job4_centromere"
OUT = KS_WORK + "/a2_step4/centromere_representation_salvage.tsv"
REPS = ["published", "lengthw", "abundonly", "abundlw", "edgesabund"]
FISH = [("chr3", "NA21144"), ("chr5", "HG00558"), ("chr9", "HG02630"), ("chr12", "HG03816")]

need = [f"{W}/labels/labels_published.tsv"] + [f"{W}/labels/salv_{c}_{k}.tsv" for c in REPS for k in (21, 31, 51)]
missing = [f for f in need if not os.path.exists(f)]
if missing:
    sys.exit("collate_salvage.py: missing label file(s): " + ", ".join(missing))

pub = pd.read_csv(f"{W}/labels/labels_published.tsv", sep="\t", dtype={"k": str}).set_index("haplotype")["major_minor"]
rows = []
for c in REPS:
    L = {k: pd.read_csv(f"{W}/labels/salv_{c}_{k}.tsv", sep="\t").set_index("haplotype") for k in (21, 31, 51)}
    def conc(a, b):
        i = L[a].index.intersection(L[b].index)
        return round(100 * (L[a].loc[i, "major_minor"] == L[b].loc[i, "major_minor"]).mean(), 2)
    def nsplit(k):
        return int(L[k].groupby("chromosome")["major_minor"].apply(lambda s: (s == "minor").any()).sum())
    i31 = L[31].index.intersection(pub.index)
    fish = sum(1 for ch, s in FISH for k in (21, 31, 51)
               if (L[k][(L[k].chromosome == ch) & (L[k].index.str.startswith(s + "#"))].major_minor == "minor").any())
    rows.append(dict(representation=c,
                     minor_k21=int((L[21].major_minor == "minor").sum()),
                     minor_k31=int((L[31].major_minor == "minor").sum()),
                     minor_k51=int((L[51].major_minor == "minor").sum()),
                     chroms_split_k21=nsplit(21), chroms_split_k31=nsplit(31), chroms_split_k51=nsplit(51),
                     concord_21v31=conc(21, 31), concord_51v31=conc(51, 31), concord_21v51=conc(21, 51),
                     k31_vs_published=round(100 * (L[31].loc[i31, "major_minor"] == pub.loc[i31]).mean(), 2),
                     fish_minor_of_12=fish))
d = pd.DataFrame(rows)
d.to_csv(OUT, sep="\t", index=False)
print(d.to_string(index=False))
print(f"wrote {OUT}")
