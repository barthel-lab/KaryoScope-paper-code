#!/bin/bash
# Make the CHM13 `chromosome` and `gene` feature sets of HKS_human_CHM13_v2
# (CHM13_chr.{bed,priority.txt} and CHM13_gen.{bed,priority.txt}).
#
# The commands are the rules of KaryoScope-archive workflow/rules/resources.smk (commit
# 7c976e04), in the same order and with the same arguments:
#   get_fasta_CHM13, index_CHM13, get_chromosome_featureset_CHM13,
#   get_gtf_CHM13, get_gene_featureset_CHM13
# The scripts are the copies in this directory.
#
#   sbatch --mem=8G featuresets/make_chr_gen.sh <outdir>
#
# Inputs it downloads into <outdir>: the CHM13v2.0 analysis-set FASTA and the NCBI RefSeq
# annotation GCF_009914755.1-RS_2025_08 (GTF md5 93449ecc8a1b2c67148a9ab40956089a). The
# rule get_gtf_CHM13 downloads the GTF from the assembly directory of the NCBI FTP site,
# which always holds the newest annotation release; by 2026-11-30 NCBI had replaced
# RS_2025_08 there with RS_2026_11 (annotation date 2026-11-07), which gives a different
# gene set. This script therefore reads RS_2025_08 from the NCBI annotation_releases
# archive. Set CHM13_FASTA_GZ and CHM13_GTF_GZ to use local copies.
# Tools: bgzip, samtools, python3.
#SBATCH --job-name=chm13_chr_gen
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --output=make_chr_gen_%j.log
: "${KS_SOFTWARE:?set KS_SOFTWARE (see the repository README, Paths)}"
SELF=${BASH_SOURCE[0]}
[[ $(basename "$SELF") == slurm_script ]] && SELF=$(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' | head -n 1)
HERE=$(cd "$(dirname "$SELF")" && pwd)
set -euo pipefail

OUT=${1:?usage: make_chr_gen.sh <outdir>}
mkdir -p "$OUT"; cd "$OUT"
S=$HERE
# tools (the cluster environment; replace with your own)
TOOLS=${KS_SOFTWARE}/miniforge3_new/envs/KaryoScope_env/bin
SAMTOOLS=${SAMTOOLS:-$TOOLS/samtools}; BGZIP=${BGZIP:-$TOOLS/bgzip}; PY=${PY:-$TOOLS/python3}

# get_fasta_CHM13, index_CHM13
if [[ -n "${CHM13_FASTA_GZ:-}" ]]; then ln -sf "$CHM13_FASTA_GZ" CHM13.fasta.gz
else wget -q https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz -O - | zcat | "$BGZIP" > CHM13.fasta.gz; fi
[[ -s CHM13.fasta.gz.fai ]] || "$SAMTOOLS" faidx CHM13.fasta.gz

# get_chromosome_featureset_CHM13
"$PY" "$S/get_chromosome_featureset.py" --lengths CHM13.fasta.gz.fai \
    --output CHM13_chr.bed --priority CHM13_chr.priority.txt

# get_gtf_CHM13 (annotation release RS_2025_08, see above)
if [[ -n "${CHM13_GTF_GZ:-}" ]]; then ln -sf "$CHM13_GTF_GZ" CHM13.gtf.gz
else wget -q https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_009914755.1-RS_2025_08/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz -O CHM13.gtf.gz; fi
echo "CHM13.gtf.gz md5 $(md5sum < CHM13.gtf.gz | cut -d' ' -f1) (RS_2025_08: 93449ecc8a1b2c67148a9ab40956089a)"

# get_gene_featureset_CHM13
"$PY" "$S/get_gene_featureset.py" --input CHM13.gtf.gz --lengths CHM13.fasta.gz.fai \
    --output CHM13_gen.bed --priority CHM13_gen.priority.txt

wc -l CHM13_chr.bed CHM13_gen.bed
sha256sum CHM13_chr.bed CHM13_chr.priority.txt CHM13_gen.bed CHM13_gen.priority.txt
