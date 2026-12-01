#!/bin/bash
# Build HKS_human_CHM13_v2_k<K>, one database of the A2 k-sweep family.
#
#   sbatch --export=ALL,K=31 --mem=96G build_ksweep.sh                       # as in A2
#   sbatch --export=ALL,K=31,EXTMEM=1 --mem=40G build_ksweep.sh              # external memory
#
# Writes the spec with make_spec.sh (same directory) to $KSWEEP_DIR/build.k<K>.yaml and
# builds into $KSWEEP_DIR/db, the --db-root the A2 scripts read
# (${KS_WORK}/ks_build_sources/chm13v2_ksweep/db). Peak memory measured in A2 at -t 16 without
# external memory: k = 11-31 ~75 GB, k = 41-61 ~150 GB (docs/commands/build.md of KaryoScope,
# "Resource requirements"); with EXTMEM=1 a build needs 32 to 35 GB
# (measured 2026-11-30: k = 21 and 31, 32.3 GB; k = 51, 34.7 GB; 28 to 52 min).
# Based on the A2 driver (ks_build_chm13v2_ksweep.sh, recovered in part from a session
# transcript); the per-file checksum section of that driver is not reproduced.
#
# colors.tsv: the file deposited with HKS_human_CHM13_v2 (doi:10.5281/zenodo.21150216, member
# HKS_human_CHM13_v2/colors.tsv of HKS_human_CHM13_v2.tar.gz), sha256 below. Unless
# KS_V2_COLORS is set, the script takes it from HKS_human_CHM13_v2 in the database registry
# (${KS_SOFTWARE}/github/barthel/KaryoScope/resources/registry, the --db-root of
# `karyoscope download HKS_human_CHM13_v2`): colors.tsv, or
# colors.tsv.bak.20261104 where colors.tsv has since gained the `strand` rows (the cluster
# copy, 2026-11-04). It stops if the file's sha256 differs from the deposited one.
#SBATCH --job-name=ks_build_chm13v2_ksweep
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --output=build_ksweep_%j.log
: "${KS_SOFTWARE:?set KS_SOFTWARE (see the repository README, Paths)}"
: "${KS_REFERENCES:?set KS_REFERENCES (see the repository README, Paths)}"
: "${KS_WORK:?set KS_WORK (see the repository README, Paths)}"
# Under sbatch the job runs from a spool copy named slurm_script, so take the submitted path from SLURM.
SELF=${BASH_SOURCE[0]}
[[ $(basename "$SELF") == slurm_script ]] && SELF=$(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' | head -n 1)
HERE=$(cd "$(dirname "$SELF")" && pwd)
set -euo pipefail

K="${K:?set K via --export=ALL,K=<k>}"
KSWEEP_DIR=${KSWEEP_DIR:-${KS_WORK}/ks_build_sources/chm13v2_ksweep}
DBROOT=$KSWEEP_DIR/db
KARYOSCOPE=${KS_SOFTWARE}/miniforge3_new/envs/karyoscope/bin/karyoscope
COLORS_SHA256=12e8bc6a93fc22ba822f78e4ffd3ee70ee19c4276c24f0489f3ad1169d5d7a5e
if [[ -z "${KS_V2_COLORS:-}" ]]; then
    REG=${KS_SOFTWARE}/github/barthel/KaryoScope/resources/registry/HKS_human_CHM13_v2
    for c in "$REG/colors.tsv" "$REG/colors.tsv.bak.20261104"; do
        if [[ -s "$c" && $(sha256sum "$c" | cut -d' ' -f1) == "$COLORS_SHA256" ]]; then
            KS_V2_COLORS=$c; break
        fi
    done
fi
if [[ -z "${KS_V2_COLORS:-}" || $(sha256sum "$KS_V2_COLORS" | cut -d' ' -f1) != "$COLORS_SHA256" ]]; then
    echo "KS_V2_COLORS: need the deposited HKS_human_CHM13_v2 colors.tsv (sha256 $COLORS_SHA256)" >&2
    exit 1
fi
export KS_V2_COLORS
export KARYOSCOPE_HKS=${KARYOSCOPE_HKS:-${KS_SOFTWARE}/github/barthel/HKS/target/release/hks}
SPEC=$KSWEEP_DIR/build.k${K}.yaml
DBID=HKS_human_CHM13_v2_k${K}
mkdir -p "$DBROOT" "$KSWEEP_DIR/logs" "$KSWEEP_DIR/metrics"

EXTDIR=""
if [[ -n "${EXTMEM:-}" ]]; then EXTDIR=$KSWEEP_DIR/extmem/k${K}; mkdir -p "$EXTDIR"; fi
bash "$HERE/make_spec.sh" "$K" $EXTDIR > "$SPEC"

echo "=== job ${SLURM_JOB_ID:-none} k=${K} on $(hostname) ==="
echo "cpus=${SLURM_CPUS_PER_TASK:-?} mem=${SLURM_MEM_PER_NODE:-?}M"
echo "spec=$SPEC  sha256=$(sha256sum "$SPEC" | cut -d' ' -f1)"
echo "colors=$KS_V2_COLORS  sha256=$COLORS_SHA256"
"$KARYOSCOPE" --version || true
"$KARYOSCOPE_HKS" 2>&1 | grep -m1 -o 'version [0-9.]*' || true

START=$(date +%s)
set +e
/usr/bin/time -v "$KARYOSCOPE" -v build --spec "$SPEC" --db-root "$DBROOT" --force \
    2> >(tee "$KSWEEP_DIR/metrics/k${K}.time.txt" >&2)
RC=$?
set -e
END=$(date +%s)
echo "=== build finished rc=$RC in $((END - START))s ==="
grep -E "Elapsed|Maximum resident" "$KSWEEP_DIR/metrics/k${K}.time.txt" || true
[[ -n "$EXTDIR" ]] && rm -rf "$EXTDIR"
du -sh "$DBROOT/$DBID" || true
"$KARYOSCOPE" info "$DBID" --db-root "$DBROOT" || true
exit $RC
