#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# check_data.sh
#
# Verify that data/ contains the KaryoScope BEDs that conf/hg002.yaml reads (both analyses read
# data/KS_human_CHM13_v2/ only):
#   - the centromere window file (centromeres_v1coords.bed, committed in data/KS_human_CHM13_v2/)
#   - scaffolded feature BEDs across featuresets × bin sizes
#
# Does NOT check database.info.txt files -- those are bundled with the
# KaryoScope software repo at
#   $KS_RESOURCES/databases/KS_human_CHM13{,_v2}/
# and are not expected inside this project's data/ directory.
#
# Exits non-zero if anything required is missing. Intended to be run after
# the data were copied into data/.
# -----------------------------------------------------------------------------
set -u

LOCAL_BASE="$(cd "$(dirname "$0")/.." && pwd)/data"
FEATURESETS_V2=(chromosome region repeat gene acrocentric subtelomeric)
BINSIZES=(binned100 binned100000 binned1000000)

missing=0
report_missing() { echo "  MISSING: $1"; missing=$((missing + 1)); }

check_one() {
    local pattern="$1"
    # shellcheck disable=SC2086
    if ! compgen -G "$pattern" > /dev/null; then
        report_missing "$pattern"
    fi
}

check_version() {
    local version="$1"
    local prefix="$2"         # e.g. HG002.assembly.KS_human_CHM13 or ..._v2
    # Remaining args are the featureset list (avoids bash 3.2 nameref issues on macOS)
    shift 2
    local featuresets=("$@")
    local dir="$LOCAL_BASE/$version"

    echo "==> $version ($dir)"
    if [[ ! -d "$dir" ]]; then
        echo "  MISSING: directory $dir"
        missing=$((missing + 1))
        return
    fi

    # centromere windows (v1 coordinates on the v2 scaffold names; see README, Centromere windows)
    check_one "$dir/${prefix}.region.presmoothed.scaffolded.centromeres_v1coords.bed"

    # scaffolded feature BEDs across featuresets × bin sizes
    for fs in "${featuresets[@]}"; do
        for bin in "${BINSIZES[@]}"; do
            check_one "$dir/${prefix}.${fs}.presmoothed.scaffolded.${bin}.features.bed*"
        done
    done
}

check_version "KS_human_CHM13_v2" "HG002.assembly.KS_human_CHM13_v2" "${FEATURESETS_V2[@]}"

echo
if (( missing == 0 )); then
    echo "OK: all expected files present."
    exit 0
else
    echo "FAIL: $missing expected files/patterns missing. Copy the missing files into data/."
    exit 1
fi
