#!/bin/bash
# Make the eight KaryoScope BEDs of data/
#   pangenome.{chr4,chr10}.subtelo_q.KS_human_CHM13.presmoothed.{region,gene,repeat,subtelomeric}.bed
# from the public HPRC Release 2 FASTAs (see the repository README, Paths).
#
# The 582 windows are the last 500 kb of each chr4 and chr10 CM contig in forward orientation
# (revision/a2-k-sensitivity/step4/results/d4z4_windows.tsv). Each window is extracted with
# 100 bases more on its left, so that the first 100 bp bin of the window sees the same bases as
# in the whole-contig annotation. The windows are annotated with KaryoScope (v1 database
# KS_human_CHM13, presmoothed), binned at 100 bp in contig coordinates with bin_features.py as of
# KaryoScope-archive 18dccc6, clipped to the window, and written relative to its start.
#
# Needs samtools, python3, and the karyoscope command (v2.3.0 was used) with KS_human_CHM13
# installed (index: doi:10.5281/zenodo.17873678). About 3 min of annotation with 16 threads,
# 18 GB peak memory.
#
# usage (from d4z4/): KARYOSCOPE_DB_ROOT=<registry> bash make_karyoscope_inputs.sh <work dir> [output dir, default data]
set -euo pipefail
: "${KS_REFERENCES:?set KS_REFERENCES (see the repository README, Paths)}"
: "${KARYOSCOPE_DB_ROOT:?set KARYOSCOPE_DB_ROOT to the KaryoScope database directory that holds KS_human_CHM13}"
THREADS=${THREADS:-16}
W=${1:?usage: make_karyoscope_inputs.sh <work dir> [output dir]}
OUT=${2:-data}
PAD=100
R=$(cd "$(dirname "$0")/.." && pwd)
S=$R/revision/a2-k-sensitivity/step4
WINDOWS=$S/results/d4z4_windows.tsv
mkdir -p "$W/fasta" "$OUT"

# windows in the order of the published files (by sample, then haplotype)
for chrom in chr4 chr10; do
  FA=$W/fasta/windows_$chrom.fa; : > "$FA"
  awk -F'\t' -v c=$chrom '$3==c' "$WINDOWS" | LC_ALL=C sort -t$'\t' -k2,2 |
  while IFS=$'\t' read -r pub pansn ch hap fasta L start end; do
    fasta=${fasta/\$KS_REFERENCES/$KS_REFERENCES}
    samtools faidx "$fasta" "${pansn}:$((start - PAD + 1))-${end}" | sed "1s/.*/>${pansn}/" >> "$FA"
  done
  samtools faidx "$FA"
done

rm -rf "$W/annot"; mkdir -p "$W/annot"
karyoscope annotate -i "$W/fasta/windows_chr4.fa" -i "$W/fasta/windows_chr10.fa" -o "$W/annot" \
  --db KS_human_CHM13 --db-root "$KARYOSCOPE_DB_ROOT" \
  --feature-set region --feature-set subtelomeric --feature-set gene --feature-set repeat \
  -t "$THREADS" --no-bgzip --no-smooth

python3 "$S/scripts/job3-d4z4/d4z4_postprocess.py" --annot-dir "$W/annot" --db KS_human_CHM13 \
  --windows "$WINDOWS" --bin-script "$S/scripts/v1-region-rebuild/bin_features_feb2026.py" \
  --pad $PAD --outdir "$OUT"
