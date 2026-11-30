#!/usr/bin/env python3
"""Make the 24 per-chromosome centromere BEDs of this directory from the per-sample KaryoScope output.

The two KaryoScope-archive rules that made them (2026-02-11), without Snakemake:

1. `get_centromeres_assembly` (workflow/rules/smooth.smk): per sample,
   `vendored/KaryoScope-archive/get_centromeres.py` on the 1 Mb and 100 kb binned region BEDs
   writes the sample's centromere intervals (`<sample>.centromeres.bed`).
2. `pangenome_T2T_chromosomes_centromere` (workflow/rules/KaryoScope.smk):
   `vendored/KaryoScope-archive/pangenome_T2T_chromosome_centromere2.py` takes, for every sample,
   the chromosome-level (`CM...`) contigs and their chromosome from `scaffold_stats.tsv`, the
   interval from step 1, and the 100 kb region bins, keeps the bins from the first to the last
   centromeric bin inside the interval, and writes them per chromosome, for all samples.

Per sample, under RESULTS (the KaryoScope-archive results directory, v1 database KS_human_CHM13,
pre-smoothing), it reads
  <S>/KaryoScope/KS_human_CHM13/presmoothed/<S>.KS_human_CHM13.presmoothed.scaffold_stats.tsv[.gz]
  <S>/assembly/combined/KaryoScope/KS_human_CHM13/<S>.assembly.KS_human_CHM13.region.presmoothed.scaffolded.binned{1000000,100000}.features.bed.gz

The files of the 231 samples are committed in results/ in this layout (scaffold_stats.tsv gzipped):
make_inputs.py results OUT_DIR.

usage: make_inputs.py RESULTS OUT_DIR [--samples samples.txt] [--work DIR]
"""
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
VENDORED = HERE.parent.parent / "vendored" / "KaryoScope-archive"
DB, SM = "KS_human_CHM13", "presmoothed"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("out_dir")
    ap.add_argument("--samples", default=str(HERE / "samples.txt"),
                    help="sample list, one per line (default: the 231 samples of the published files)")
    ap.add_argument("--work", default=None, help="directory for the per-sample intervals (default: OUT_DIR/intervals)")
    a = ap.parse_args()
    samples = [line.strip() for line in open(a.samples) if line.strip()]
    work = Path(a.work or Path(a.out_dir) / "intervals")
    work.mkdir(parents=True, exist_ok=True)

    def region(s, b):
        return (f"{a.results}/{s}/assembly/combined/KaryoScope/{DB}/"
                f"{s}.assembly.{DB}.region.{SM}.scaffolded.binned{b}.features.bed.gz")

    stats = [f"{a.results}/{s}/KaryoScope/{DB}/{SM}/{s}.{DB}.{SM}.scaffold_stats.tsv" for s in samples]
    missing = [p for s in samples for p in (region(s, 1000000), region(s, 100000))]
    missing += [p for p in stats if not os.path.exists(p + ".gz")]
    missing = [p for p in missing if not os.path.exists(p)]
    if missing:
        sys.exit(f"{len(missing)} input files missing, e.g. {missing[0]}")
    # scaffold_stats.tsv may be gzipped (as committed in results/); step 2 reads it as plain text
    for i, p in enumerate(stats):
        if not os.path.exists(p):
            plain = work / os.path.basename(p)
            with gzip.open(p + ".gz", "rb") as src, open(plain, "wb") as dst:
                shutil.copyfileobj(src, dst)
            stats[i] = str(plain)

    # Step 1: per-sample centromere intervals
    intervals = []
    for s in samples:
        out = work / f"{s}.centromeres.bed"
        subprocess.run([sys.executable, str(VENDORED / "get_centromeres.py"),
                        "--input_coarse", region(s, 1000000), "--input_fine", region(s, 100000),
                        "--output", str(out)], check=True, stdout=subprocess.DEVNULL)
        intervals.append(str(out))

    # Step 2: per-chromosome files across all samples (the rule's input order)
    os.makedirs(a.out_dir, exist_ok=True)
    snakemake = types.SimpleNamespace(
        input=stats + [region(s, 100000) for s in samples] + intervals,
        output=[f"{a.out_dir}/pangenome.{c}.centromere.{DB}.{SM}.region.bed" for c in CHROMS],
        params=types.SimpleNamespace(samples=samples, chromosomes=CHROMS))
    script = VENDORED / "pangenome_T2T_chromosome_centromere2.py"
    exec(compile(script.read_text(), str(script), "exec"), {"snakemake": snakemake, "__name__": "__main__"})


if __name__ == "__main__":
    main()
