#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# stage_inputs.sh
#
# Fill data/robs/ for one assembly from its per-base KaryoScope BEDs (README,
# step 2 b-d). The source directory holds, for each feature set, the per-assembly
# per-base presmoothed scaffolded BED:
#   <asm>.KS_human_CHM13.<set>.presmoothed.scaffolded.bed.gz            (step 2 b)
#   or <asm>.KS_human_CHM13.<set>.presmoothed.scaffolded.features.bed.gz
# for set in chromosome acrocentric region repeat gene subtelomeric, and may hold
# <asm>.KS_human_CHM13.region.presmoothed.scaffolded.centromeres.bed[.gz].
#
# For each feature set it writes into the destination:
#   - the per-base BED as <asm>.KS_human_CHM13.<set>.presmoothed.scaffolded.bed.gz
#     (Extended Data Fig. 7 a-c, breakpoint refinement);
#   - 100 bp, 100 kb and 1 Mb bins with `karyoscope bin` (no --db), named
#     ...scaffolded.binned<b>.features.bed.gz (Fig. 3; the tracks of Extended
#     Data Fig. 7 a-c). Only these three sizes: the Fig. 3 zoom plot uses the
#     largest available bin that divides each window.
# and for the chromosome set a BGZF copy with a tabix index,
#   <asm>.KS_human_CHM13.chromosome.presmoothed.scaffolded.features.bed.gz(.tbi)
# (Extended Data Fig. 7 d). The centromere BED, when present, is copied.
#
# Bins are per scaffold, so --scaffold NAME (repeatable) bins only those
# scaffolds' rows, which gives the same bins for them in a fraction of the time.
# Extended Data Fig. 7 reads only the fusion scaffold (breakpoint_groups.
# <sample>_robertsonian[0].scaffold in the configuration); Fig. 3 draws only the
# fusion scaffolds of its entries. Without --scaffold every scaffold is binned.
#
# Needs karyoscope (v1.1.0 or v2.3.0), bgzip and tabix (htslib) on PATH.
#
# usage:
#   scripts/stage_inputs.sh -a <asm> -i <source dir> [-o data/robs] [-t 8]
#                           [--scaffold NAME ...] [--link]
#     -a, --asm       assembly name in the file names, e.g. GM03417.assembly
#     -i, --input     directory with the per-base BEDs
#     -o, --output    destination (default: data/robs next to this script's parent)
#     -t, --threads   threads for karyoscope bin (default 8)
#     --scaffold      bin only this scaffold (repeatable)
#     --link          symlink the per-base BEDs instead of copying them
# -----------------------------------------------------------------------------
set -euo pipefail

ASM=""; SRC=""; DEST="$(cd "$(dirname "$0")/.." && pwd)/data/robs"; THREADS=8; LINK=0; SCAFFOLDS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -a|--asm) ASM="$2"; shift 2 ;;
        -i|--input) SRC="$2"; shift 2 ;;
        -o|--output) DEST="$2"; shift 2 ;;
        -t|--threads) THREADS="$2"; shift 2 ;;
        --scaffold) SCAFFOLDS+=("$2"); shift 2 ;;
        --link) LINK=1; shift ;;
        -h|--help) sed -n '2,44p' "$0"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ -n "$ASM" && -n "$SRC" ]] || { echo "usage: $0 -a <asm> -i <source dir> [-o dir] [-t N] [--scaffold NAME ...] [--link]" >&2; exit 2; }
for tool in karyoscope bgzip tabix; do
    command -v "$tool" > /dev/null || { echo "$tool not found on PATH" >&2; exit 1; }
done
mkdir -p "$DEST"
DB=KS_human_CHM13
SETS=(chromosome acrocentric region repeat gene subtelomeric)
TMP=$(mktemp -d "${DEST}/.stage_${ASM}.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

is_gzip() { [[ "$(head -c 2 "$1" | od -An -tx1 | tr -d ' \n')" == "1f8b" ]]; }

for set in "${SETS[@]}"; do
    stem="${ASM}.${DB}.${set}.presmoothed.scaffolded"
    src=""
    for cand in "$SRC/${stem}.bed.gz" "$SRC/${stem}.features.bed.gz"; do
        [[ -s "$cand" ]] && { src=$(readlink -f "$cand"); break; }
    done
    [[ -n "$src" ]] || { echo "missing per-base BED for $set in $SRC (${stem}[.features].bed.gz)" >&2; exit 1; }
    is_gzip "$src" || { echo "not gzip: $src" >&2; exit 1; }

    pb="$DEST/${stem}.bed.gz"
    if [[ "$src" != "$(readlink -f "$pb" 2>/dev/null || true)" ]]; then
        rm -f "$pb"
        if (( LINK )); then ln -s "$src" "$pb"; else cp "$src" "$pb"; fi
    fi

    # bin input: the whole file, or only the named scaffolds' rows
    if (( ${#SCAFFOLDS[@]} )); then
        binin="$TMP/${set}.scaffolds.bed.gz"
        zcat "$pb" | awk -F'\t' -v list="$(IFS=,; echo "${SCAFFOLDS[*]}")" \
            'BEGIN { n = split(list, a, ","); for (i = 1; i <= n; i++) keep[a[i]] = 1 } $1 in keep' \
            | gzip > "$binin"
        [[ -n "$(zcat "$binin" | head -1)" ]] || { echo "no rows for ${SCAFFOLDS[*]} in $pb" >&2; exit 1; }
    else
        binin="$pb"
    fi
    for b in 100 100000 1000000; do
        out="$DEST/${stem}.binned${b}.features.bed.gz"
        part="$TMP/${set}.binned${b}.partial.bed.gz"      # keep .bed.gz: karyoscope bin picks the format from it
        karyoscope bin -i "$binin" -b "$b" -t "$THREADS" -o "$part" > "$TMP/${set}.${b}.log" 2>&1 \
            || { cat "$TMP/${set}.${b}.log" >&2; exit 1; }
        is_gzip "$part" || { echo "karyoscope bin did not write gzip: $part" >&2; exit 1; }
        rm -f "$out"; mv "$part" "$out"
        echo "$ASM $set binned$b: $(zcat "$out" | wc -l) bins"
    done
done

# Extended Data Fig. 7 d: BGZF chromosome BED with a tabix index
stem="${ASM}.${DB}.chromosome.presmoothed.scaffolded"
feat="$DEST/${stem}.features.bed.gz"
pbsrc=$(readlink -f "$DEST/${stem}.bed.gz")
rm -f "$feat" "$feat.tbi"
if (( LINK )); then ln -s "$pbsrc" "$feat"; else cp "$pbsrc" "$feat"; fi
if ! tabix -f -p bed "$feat" 2> /dev/null; then
    # plain gzip (e.g. the step 2 b concatenation): recompress as BGZF
    rm -f "$feat" "$feat.tbi"
    zcat "$pbsrc" | bgzip -c > "$feat"
    tabix -f -p bed "$feat"
fi
echo "$ASM chromosome: BGZF + tabix index $(basename "$feat")"

# centromere BED, when present
for cen in "$SRC/${ASM}.${DB}.region.presmoothed.scaffolded.centromeres.bed.gz" \
           "$SRC/${ASM}.${DB}.region.presmoothed.scaffolded.centromeres.bed"; do
    if [[ -s "$cen" ]]; then cp "$cen" "$DEST/"; echo "$ASM centromeres: $(basename "$cen")"; break; fi
done
echo "staged $ASM in $DEST; run scripts/check_data.sh once every assembly is staged"
