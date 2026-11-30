#!/bin/bash
# Make the CHM13 `subtelomeric` and `acrocentric` feature sets of HKS_human_CHM13_v2
# (CHM13_subtelo.{bed,priority.txt} and CHM13_acro.{bed,priority.txt}), the two sets that
# KaryoScope's docs/recipes/human-chm13v2.md does not cover.
#
# The commands are the rules of KaryoScope-archive workflow/rules/resources.smk (commit
# 7c976e04), in the same order and with the same arguments:
#   subtelomeric: seqtk_CHM13, telo_fasta_CHM13, canonical_noncanonical_telo_bed_CHM13,
#                 TAR1_repeatmasker_CHM13, TAR1_merged_CHM13, TTAGGG_repeatmasker_CHM13,
#                 ITS_repeatmasker_CHM13, ITS_merged_CHM13, subtelomeric_CHM13,
#                 merge_subtelomeric_CHM13, get_subtelomeric_featureset_CHM13
#   acrocentric:  merge_acrocentric_CHM13, get_acrocentric_featureset_CHM13
# The scripts are the copies in this directory (and priority_merge.py from
# vendored/KaryoScope-archive/workflow/scripts/). The acrocentric input
# andrea.fixed.plus.PHR.bed is curated (SST1, PJ, PHR, DJ and rDNA intervals on the five
# acrocentric chromosomes) and is not derived by any rule; it is copied here.
#
#   sbatch --mem=16G featuresets/make_acro_subtelo.sh <outdir>
#
# Inputs it downloads into <outdir>: the CHM13v2.0 analysis-set FASTA and the T2T
# RepeatMasker 4.1.2p1 2022Apr14 BED (the per-fragment BED of the S3 annotation bucket,
# which these rules use; the `repeat` set uses the UCSC bigBed instead). Set CHM13_FASTA_GZ
# and RM_OLD_BED to use local copies.
# Tools: seqtk, bedtools, samtools, python3, and an Rscript with dplyr.
#SBATCH --job-name=chm13_acro_subtelo
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --output=make_acro_subtelo_%j.log
: "${KS_SOFTWARE:?set KS_SOFTWARE (see the repository README, Paths)}"
SELF=${BASH_SOURCE[0]}
[[ $(basename "$SELF") == slurm_script ]] && SELF=$(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' | head -n 1)
HERE=$(cd "$(dirname "$SELF")" && pwd)
PAPER_CODE=$(cd "$HERE/../../../.." && pwd)
set -euo pipefail

OUT=${1:?usage: make_acro_subtelo.sh <outdir>}
mkdir -p "$OUT"; cd "$OUT"
S=$HERE
PM=$PAPER_CODE/vendored/KaryoScope-archive/workflow/scripts/priority_merge.py
# tools (the cluster environments; replace with your own)
TOOLS=${KS_SOFTWARE}/miniforge3_new/envs/KaryoScope_env/bin
SEQTK=${SEQTK:-$TOOLS/seqtk}; BEDTOOLS=${BEDTOOLS:-$TOOLS/bedtools}; SAMTOOLS=${SAMTOOLS:-$TOOLS/samtools}
BGZIP=${BGZIP:-$TOOLS/bgzip}; PY=${PY:-$TOOLS/python3}
RSCRIPT=${RSCRIPT:-${KS_SOFTWARE}/miniforge3_new/envs/snakemake/bin/Rscript}

# get_fasta_CHM13, index_CHM13
if [[ -n "${CHM13_FASTA_GZ:-}" ]]; then ln -sf "$CHM13_FASTA_GZ" CHM13.fasta.gz
else wget -q https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz -O - | zcat | "$BGZIP" > CHM13.fasta.gz; fi
[[ -s CHM13.fasta.gz.fai ]] || "$SAMTOOLS" faidx CHM13.fasta.gz
# get_old_repeatmasker_CHM13
if [[ -n "${RM_OLD_BED:-}" ]]; then ln -sf "$RM_OLD_BED" CHM13.RepeatMasker.old.bed
else wget -q https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed -O CHM13.RepeatMasker.old.bed; fi

# ---- subtelomeric
"$SEQTK" telo CHM13.fasta.gz > CHM13.telo.bed
"$BEDTOOLS" getfasta -fi CHM13.fasta.gz -bed CHM13.telo.bed > CHM13.telo.fasta
"$PY" "$S/canonical_noncanonical_telo_bed.py" --input CHM13.telo.fasta --output CHM13.canonical_noncanonical_telo.bed
grep 'TAR1' CHM13.RepeatMasker.old.bed | cut -f1-6 | "$BEDTOOLS" sort -i - -g CHM13.fasta.gz.fai > CHM13.TAR1.bed
"$PY" "$S/distance_merge.py" --input CHM13.TAR1.bed --output CHM13.TAR1.merged.bed --maxgap 1000 --label TAR1
"$RSCRIPT" "$S/TTAGGG_repeatmasker.R" CHM13.RepeatMasker.old.bed CHM13.TTAGGGs.simple.degenerated.bed
"$BEDTOOLS" intersect -a CHM13.TTAGGGs.simple.degenerated.bed -b CHM13.telo.bed -v > CHM13.ITS.bed
"$PY" "$S/distance_merge.py" --input CHM13.ITS.bed --output CHM13.ITS.merged.bed --maxgap 1000 --label ITS
cat CHM13.canonical_noncanonical_telo.bed CHM13.ITS.merged.bed CHM13.TAR1.merged.bed \
    | "$BEDTOOLS" sort -i - -g CHM13.fasta.gz.fai > CHM13.subtelomeric.bed
"$PY" "$PM" --input CHM13.subtelomeric.bed --order canonical_telomere,noncanonical_telomere,TAR1,ITS \
    --output CHM13.subtelomeric.merged.bed
"$PY" "$S/get_subtelomeric_featureset.py" --input CHM13.subtelomeric.merged.bed --lengths CHM13.fasta.gz.fai \
    --output CHM13_subtelo.bed --priority CHM13_subtelo.priority.txt

# ---- acrocentric
"$PY" "$PM" --input "$S/andrea.fixed.plus.PHR.bed" --order SST1,PJ,PHR,DJ,rDNA --output acrocentric.merged.bed
"$PY" "$S/get_acrocentric_featureset.py" --input acrocentric.merged.bed --lengths CHM13.fasta.gz.fai \
    --output CHM13_acro.bed --priority CHM13_acro.priority.txt

wc -l CHM13_subtelo.bed CHM13_acro.bed
sha256sum CHM13_subtelo.bed CHM13_subtelo.priority.txt CHM13_acro.bed CHM13_acro.priority.txt
