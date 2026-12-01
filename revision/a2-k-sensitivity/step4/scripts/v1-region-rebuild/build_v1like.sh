#!/bin/bash
# Build HKS_human_CHM13_v1like_region_k<K> (A2 Step 4): the v1 region set, regenerated, at k = K.
#
#   sbatch --export=ALL,K=31 build_v1like.sh        (K = 21, 31 or 51: build.k<K>.yaml, this directory)
#
# 1. Regenerates the v1 region BED and priority file into ${KS_WORK}/a2_step4/common/v1/ (skipped when
#    they are there): KaryoScope-archive resources/KS_human_CHM13/old.CHM13.censat.processed.bed minus
#    the rDNA rows, through get_region_featureset.py @ 0d1cb76 (git show from the archive checkout,
#    $KS_ARCHIVE, default ${KS_SOFTWARE}/github/barthel/KaryoScope-archive) driven by
#    run_v1_generator.py; see ../../RESULTS.md. Stops unless the BED has sha256 5acf54ac…1960 and the
#    priority file equals ../../results/CHM13_reg.v1.priority.txt.
# 2. Expands ${KS_REFERENCES} and ${KS_WORK} in build.k<K>.yaml (karyoscope build does not expand
#    variables) into ${KS_WORK}/ks_build_sources/v1like_ksweep/build.k<K>.yaml and builds into
#    ${KS_WORK}/ks_build_sources/v1like_ksweep/db, the --db-root of the A2 v1-like scripts.
#SBATCH --job-name=v1like_build
#SBATCH --partition=compute
#SBATCH --constraint=2.80GHz&Ice_Lake
#SBATCH --exclude=g-c-1-4-20
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=build_k%j.log
: "${KS_SOFTWARE:?set KS_SOFTWARE (see the repository README, Paths)}"
: "${KS_REFERENCES:?set KS_REFERENCES (see the repository README, Paths)}"
: "${KS_WORK:?set KS_WORK (see the repository README, Paths)}"
set -uo pipefail
K="${K:?}"; W=${KS_WORK}/ks_build_sources/v1like_ksweep
# Under sbatch the job runs from a spool copy named slurm_script, so take the submitted path from SLURM.
SELF=${BASH_SOURCE[0]}
[[ $(basename "$SELF") == slurm_script ]] && SELF=$(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' | head -n 1)
HERE=$(cd "$(dirname "$SELF")" && pwd)
KS=${KS_SOFTWARE}/miniforge3_new/envs/karyoscope/bin/karyoscope
PY=${KS_SOFTWARE}/miniforge3_new/envs/karyoscope/bin/python
export KARYOSCOPE_HKS=${KS_SOFTWARE}/github/barthel/HKS/target/release/hks
ARCH=${KS_ARCHIVE:-${KS_SOFTWARE}/github/barthel/KaryoScope-archive}
V1=${KS_WORK}/a2_step4/common/v1
BED_SHA256=5acf54ac91b04f22b2631efb3bec49654ceced08642a49410d3178b4747f1960
mkdir -p "$V1" "$W/db" "$W/metrics" "$W/extmem/k$K"
echo "=== v1-like region build k=$K job ${SLURM_JOB_ID:-none} node $(hostname) mem=${SLURM_MEM_PER_NODE:-?}M ==="; $KS --version

# 1. v1 region BED + priority file (built in a private directory, then moved, so parallel jobs do not collide)
if [[ ! -s $V1/CHM13_reg.v1.bed || ! -s $V1/CHM13_reg.v1.priority.txt ]]; then
  T=$(mktemp -d "$V1/gen.XXXXXX")
  awk -F'\t' '$4!="rDNA"' "$ARCH/resources/KS_human_CHM13/old.CHM13.censat.processed.bed" > "$T/CHM13.censat.processed.v1.bed"
  git -C "$ARCH" show 0d1cb76:workflow/scripts/get_region_featureset.py > "$T/gen_v1.py"
  "$PY" "$HERE/run_v1_generator.py" "$ARCH/resources/KS_human_CHM13/CHM13/KS_human_CHM13.CHM13.fasta.gz.fai" \
      "$T/CHM13.censat.processed.v1.bed" "$T/CHM13_reg.v1.bed" "$T/CHM13_reg.v1.priority.txt" "$T/gen_v1.py" \
    || { echo "FATAL: v1 region generator"; exit 1; }
  mv -f "$T/CHM13_reg.v1.priority.txt" "$V1/"; mv -f "$T/CHM13_reg.v1.bed" "$V1/"; rm -rf "$T"
fi
[[ $(sha256sum "$V1/CHM13_reg.v1.bed" | cut -d' ' -f1) == "$BED_SHA256" ]] \
  || { echo "FATAL: $V1/CHM13_reg.v1.bed sha256 differs from $BED_SHA256"; exit 1; }
cmp "$V1/CHM13_reg.v1.priority.txt" "$HERE/../../results/CHM13_reg.v1.priority.txt" \
  || { echo "FATAL: priority file differs from results/CHM13_reg.v1.priority.txt"; exit 1; }
echo "v1 region set: $(wc -l < "$V1/CHM13_reg.v1.bed") rows, sha256 $BED_SHA256; priority file = results/CHM13_reg.v1.priority.txt"

# 2. spec + build
sed -e "s|\${KS_REFERENCES}|${KS_REFERENCES}|g" -e "s|\${KS_WORK}|${KS_WORK}|g" "$HERE/build.k$K.yaml" > "$W/build.k$K.yaml"
/usr/bin/time -v $KS -v build --spec $W/build.k$K.yaml --db-root $W/db --force 2> $W/metrics/k$K.time.txt
RC=$?; grep -E "Elapsed|Maximum resident" $W/metrics/k$K.time.txt; echo "rc=$RC"
rm -rf "$W/extmem/k$K"
du -sh "$W/db/HKS_human_CHM13_v1like_region_k$K" 2>/dev/null
ls $W/db/HKS_human_CHM13_v1like_region_k$K/ 2>/dev/null; cat $W/db/HKS_human_CHM13_v1like_region_k$K/hierarchy.tsv 2>/dev/null | head -30
exit $RC
