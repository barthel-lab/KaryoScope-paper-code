#!/usr/bin/env python3
"""
Process a CenSat annotation BED file into a simplified BED file with
grouped centromeric satellite annotations in the 4th column.

For new-style CenSat v2.1 annotations, parenthetical details are
stripped and the prefix is kept as the group label (e.g.,
'active_hor(S1C1/5/19H1L)' → 'active_hor', 'bSat(BSR_Beta)' → 'bSat').

For old-style CenSat annotations, names are mapped to the equivalent
new-style CenSat v2.1 names.

Adjacent regions with the same group label are merged.

GAP entries (Ns in assembly) are skipped — these will naturally be
unannotated ("novel") by KaryoScope since k-mers containing Ns are
not in the database.

Output group names (matching CenSat v2.1):
  active_hor, hor, dhor, mon, mixedAlpha,
  HSat1A, HSat1B, HSat2, HSat3,
  bSat, gSat, cenSat, ct, rDNA
"""

import sys
import argparse


# ── Annotation-to-group mapping ──────────────────────────────────────

# New-style CenSat v2.1 names: strip parenthetical, keep prefix as-is.
# These are checked by prefix match, longest prefixes first to avoid
# ambiguity (e.g., 'active_hor' before 'hor').
NEW_STYLE_PREFIXES = [
    "active_hor",
    "mixedAlpha",
    "HSat1A",
    "HSat1B",
    "HSat2",
    "HSat3",
    "cenSat",
    "bSat",
    "gSat",
    "dhor",
    "hor",
    "mon",
    "ct",
    "rDNA",
]

# Old-style CenSat names → new-style CenSat v2.1 equivalents
OLD_STYLE_MAP = {
    "hsat1A":  "HSat1A",
    "hsat1B":  "HSat1B",
    "hsat2":   "HSat2",
    "hsat3":   "HSat3",
    "bsat":    "bSat",
    "gsat":    "gSat",
    "censat":  "cenSat",
}

OLD_STYLE_PREFIXES = list(OLD_STYLE_MAP.keys())


def get_group_from_annotation(annotation):
    """
    Map a CenSat annotation string to a group name matching CenSat v2.1
    naming conventions.

    Handles both new-style (e.g., bSat(BSR_Beta), active_hor(S1C1/5/19H1L))
    and old-style (e.g., bsat_13_1, hor_1_5(S1C1/5/19H1L)) naming.

    Returns None for annotations that should be skipped (e.g., GAP).
    """
    # Skip GAP entries (Ns in assembly — naturally unannotated by KaryoScope)
    if annotation.startswith("GAP"):
        return None

    # Check new-style prefixes (strip parenthetical, keep prefix)
    for prefix in NEW_STYLE_PREFIXES:
        if annotation.startswith(prefix):
            return prefix

    # Check old-style prefixes and map to new-style names
    for old_prefix in OLD_STYLE_PREFIXES:
        if annotation.startswith(old_prefix):
            return OLD_STYLE_MAP[old_prefix]

    # Old-style active HOR detection: hor entries ending in "L)"
    if annotation.startswith("hor") and annotation.endswith("L)"):
        return "active_hor"

    # Old-style inactive HOR: hor entries not ending in "L)"
    if annotation.startswith("hor"):
        return "hor"

    # Old-style divergent HOR
    if annotation.startswith("dhor"):
        return "dhor"

    # Old-style monomeric
    if annotation.startswith("mon"):
        return "mon"

    # Unrecognized annotation
    print(f"Warning: Unrecognized annotation '{annotation}'", file=sys.stderr)
    return annotation


# ── Main processing ──────────────────────────────────────────────────

def process_censat(censat_path, output_path):
    """
    Read a CenSat BED file, classify annotations into CenSat v2.1 group
    names, merge adjacent same-group regions, and write the result.
    """
    print(f"Processing {censat_path}...", file=sys.stderr)
    current_chrom, current_start, current_stop, current_group = None, None, None, None

    with open(censat_path, "r") as in_fh, open(output_path, "w") as out_fh:

        def flush_region():
            """Write the current merged region to output."""
            if current_chrom is not None and current_group is not None:
                out_fh.write(
                    f"{current_chrom}\t{current_start}\t{current_stop}\t{current_group}\n"
                )

        for line in in_fh:
            # Skip header / track lines
            if line.startswith("track") or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            chrom, start, stop, annotation = parts[0], parts[1], parts[2], parts[3]

            group = get_group_from_annotation(annotation)

            # Skip entries that map to None (e.g., GAP)
            if group is None:
                continue

            # Merge adjacent same-group regions on the same chromosome
            if current_group is None:
                current_chrom, current_start, current_stop, current_group = (
                    chrom, start, stop, group
                )
                continue

            if (
                chrom == current_chrom
                and group == current_group
                and int(start) == int(current_stop)
            ):
                current_stop = stop
            else:
                flush_region()
                current_chrom, current_start, current_stop, current_group = (
                    chrom, start, stop, group
                )

        # Flush the last region
        flush_region()

    print("Processing complete.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Process CenSat annotations into grouped centromeric "
                    "satellite BED using CenSat v2.1 naming conventions."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input CenSat BED file."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output processed BED file."
    )
    args = parser.parse_args()

    process_censat(args.input, args.output)


if __name__ == "__main__":
    main()
