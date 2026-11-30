#!/usr/bin/env python3
"""
Fill gaps in a CenSat-annotated BED file to produce a complete tiling
of each chromosome, then generate the priority tree file for the
KaryoScope database build.

Input:
  - A processed CenSat BED file (4th column = group label).
  - A samtools .fai index file for chromosome names and lengths.

Output:
  - A BED file where every base pair is covered by exactly one feature,
    with gaps filled by 'p_arm' or 'q_arm' based on centromere
    boundaries derived from ct (centromeric transition) features.
  - A priority tree file defining the feature hierarchy for smoothing.

Gap-filling logic:
  - Centromere boundaries are defined by the first and last 'ct' feature
    on each chromosome.  If no ct features exist, the extent of all
    centromeric features is used as a fallback.
  - Gaps before the centromere start  → p_arm  (entire short arm)
  - Gaps after the centromere end     → q_arm  (entire long arm)
  - Gaps within the centromere        → p_arm  (fallback; the new
    genome-wide CenSat has complete centromeric coverage so this
    case should not arise in practice)
  - Scattered satellite remnants in the arms (pericentromeric gSat,
    cenSat, etc.) are kept as-is; gaps around them are labelled as
    arm regions.

NOTE: The following choices are baked into this script and may need
editing for different use cases:

  1. chrM is written as a single 'exclude' region spanning the full
     chromosome.

  2. The gap-fill labels are 'p_arm' and 'q_arm'.

  3. Chromosome sort order assumes human naming conventions
     (chr1-22, chrX, chrY, chrM).
"""

import sys
import argparse
from collections import defaultdict

EXCLUDE_LABEL = "exclude"


def natural_sort_key(chrom_name):
    """Sort key for human chromosome names: chr1-22, chrX, chrY, chrM."""
    c = chrom_name.lstrip("chr")
    if c.isdigit():
        return (1, int(c))
    order = {"X": 100, "Y": 101, "M": 102}
    return (2, order.get(c.upper(), 999))


def read_fai(file_path):
    """Read a samtools .fai index file and return {chrom: length}."""
    chrom_sizes = {}
    print(f"Reading chromosome sizes from {file_path}...", file=sys.stderr)
    with open(file_path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                chrom_sizes[parts[0]] = int(parts[1])
    print(f"Found {len(chrom_sizes)} chromosomes.", file=sys.stderr)
    return chrom_sizes


def find_centromere_boundaries(bed_lines_by_chrom):
    """
    Determine centromere boundaries per chromosome using 'ct' (centromeric
    transition) features.  Returns {chrom: (cen_start, cen_end)}.

    The centromere extent is defined as the region from the start of the
    first ct feature to the end of the last ct feature on each chromosome.

    If a chromosome has no ct features, falls back to the extent of all
    centromeric features (everything except gap-fill labels).
    """
    # Labels that are NOT centromeric features (gap-fill or exclude labels)
    NON_CENTROMERIC = {"p_arm", "q_arm", "exclude"}

    boundaries = {}
    for chrom, lines in bed_lines_by_chrom.items():
        ct_start, ct_end = None, None
        all_start, all_end = None, None

        for line in lines:
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            try:
                start, end, label = int(parts[1]), int(parts[2]), parts[3]
            except (ValueError, IndexError):
                continue

            # Track ct boundaries
            if label == "ct":
                if ct_start is None or start < ct_start:
                    ct_start = start
                if ct_end is None or end > ct_end:
                    ct_end = end

            # Track extent of all centromeric features (fallback)
            if label not in NON_CENTROMERIC:
                if all_start is None or start < all_start:
                    all_start = start
                if all_end is None or end > all_end:
                    all_end = end

        # Prefer ct boundaries; fall back to all-feature extent
        if ct_start is not None:
            boundaries[chrom] = (ct_start, ct_end)
            print(f"  {chrom}: centromere {ct_start:,}-{ct_end:,} "
                  f"(from ct features)", file=sys.stderr)
        elif all_start is not None:
            boundaries[chrom] = (all_start, all_end)
            print(f"  {chrom}: centromere {all_start:,}-{all_end:,} "
                  f"(fallback: all features)", file=sys.stderr)
        else:
            print(f"  {chrom}: WARNING — no centromeric features found",
                  file=sys.stderr)

    return boundaries


def fill_bed_gaps(fai_path, input_bed_path, output_bed_path):
    """
    Fill gaps in a CenSat BED file based on chromosome sizes and
    centromere boundaries derived from ct (centromeric transition)
    features.

    Gap labelling:
      - Gaps before the centromere start  → p_arm
      - Gaps after the centromere end     → q_arm
      - Gaps within the centromere        → p_arm  (fallback; should
        not occur with genome-wide CenSat)

    This correctly handles genome-wide CenSat annotations where
    scattered satellite remnants (e.g., pericentromeric gSat, cenSat)
    may appear far from the centromere core.  Those features are kept
    in the BED as-is, and the gaps around them in the arms are labelled
    p_arm or q_arm.
    """
    chrom_sizes = read_fai(fai_path)

    # Read all BED entries grouped by chromosome
    print(f"Reading features from {input_bed_path}...", file=sys.stderr)
    bed_lines_by_chrom = defaultdict(list)
    with open(input_bed_path, "r") as f_in:
        for line in f_in:
            if not line.strip() or line.startswith("#"):
                continue
            try:
                chrom = line.split("\t")[0]
                bed_lines_by_chrom[chrom].append(line)
            except IndexError:
                print(f"Warning: Skipping malformed line: {line.strip()}",
                      file=sys.stderr)

    # Determine centromere boundaries from ct features
    print("Determining centromere boundaries...", file=sys.stderr)
    cen_bounds = find_centromere_boundaries(bed_lines_by_chrom)

    sorted_chroms = sorted(chrom_sizes.keys(), key=natural_sort_key)

    print(f"Writing complete feature set to {output_bed_path}...", file=sys.stderr)
    with open(output_bed_path, "w") as f_out:
        for chrom in sorted_chroms:
            chrom_len = chrom_sizes[chrom]

            # chrM is excluded entirely
            if chrom == "chrM":
                f_out.write(f"chrM\t0\t{chrom_len}\t{EXCLUDE_LABEL}\n")
                continue

            features_on_chrom = bed_lines_by_chrom[chrom]

            # If a chromosome has no censat features, there is an issue
            assert features_on_chrom, (
                f"No features found for {chrom}. Check the input BED file."
            )

            # Get centromere boundaries for this chromosome
            cen_start, cen_end = cen_bounds.get(chrom, (None, None))
            if cen_start is None:
                print(f"Warning: No centromere boundary for {chrom}; "
                      f"all gaps will be labelled p_arm/q_arm.",
                      file=sys.stderr)

            last_pos = 0

            for line in features_on_chrom:
                try:
                    parts = line.strip().split("\t")
                    start, end = int(parts[1]), int(parts[2])
                except (ValueError, IndexError):
                    continue

                # Fill gap before this feature
                if start > last_pos:
                    gap_start = last_pos
                    gap_end = start
                    label = _gap_label(gap_start, gap_end,
                                       cen_start, cen_end)
                    f_out.write(f"{chrom}\t{gap_start}\t{gap_end}"
                                f"\t{label}\n")

                # Write the original feature
                f_out.write(line)

                last_pos = end

            # Fill the final gap to end of chromosome
            if last_pos < chrom_len:
                label = _gap_label(last_pos, chrom_len,
                                   cen_start, cen_end)
                f_out.write(f"{chrom}\t{last_pos}\t{chrom_len}"
                            f"\t{label}\n")

    print("Gap-filling complete.", file=sys.stderr)


def _gap_label(gap_start, gap_end, cen_start, cen_end):
    """
    Determine the label for a gap region based on its position relative
    to the centromere boundaries.

      - Entirely before centromere  → p_arm
      - Entirely after centromere   → q_arm
      - No centromere boundaries    → p_arm (safe default)
      - Within centromere           → p_arm (fallback; should not occur
        with genome-wide CenSat that fully covers centromeres)
    """
    if cen_start is None:
        # No centromere on this chromosome — label as p_arm
        return "p_arm"
    if gap_end <= cen_start:
        return "p_arm"
    if gap_start >= cen_end:
        return "q_arm"
    # Gap within centromere — should not happen with complete CenSat
    return "p_arm"


def write_priority_tree(output_path):
    """
    Write the priority tree file defining the feature hierarchy for
    the region feature set.  Names match CenSat v2.1 conventions.

    Hierarchy:
      categorized
      ├── centromeric (priority 1)
      │   ├── aSat (priority 1)
      │   │   ├── alpha_hor (priority 1)
      │   │   │   ├── active_hor (priority 1)
      │   │   │   ├── dhor (priority 1)
      │   │   │   ├── hor (priority 1)
      │   │   │   └── mixedAlpha (priority 1)
      │   │   └── mon (priority 1)
      │   ├── bSat (priority 1)
      │   ├── cenSat (priority 1)
      │   ├── ct (priority 1)
      │   ├── gSat (priority 1)
      │   └── HSat (priority 1)
      │       ├── HSat1 (priority 1)
      │       │   ├── HSat1A (priority 1)
      │       │   └── HSat1B (priority 1)
      │       ├── HSat2 (priority 1)
      │       └── HSat3 (priority 1)
      ├── rDNA (priority 2)
      └── arm (priority 3)
          ├── p_arm (priority 1)
          └── q_arm (priority 1)
    """
    print(f"Writing priority tree to {output_path}...", file=sys.stderr)

    alpha_hor_features = ["active_hor", "dhor", "hor", "mixedAlpha"]
    centromeric_features = ["bSat", "cenSat", "ct", "gSat"]
    hsat1_features = ["HSat1A", "HSat1B"]
    hsat_features = ["HSat2", "HSat3"]

    with open(output_path, "w") as f:
        # Centromeric branch
        f.write("centromeric\t1\tcategorized\n")
        f.write("aSat\t1\tcentromeric\n")
        f.write("alpha_hor\t1\taSat\n")
        for feature in alpha_hor_features:
            f.write(f"{feature}\t1\talpha_hor\n")
        f.write("mon\t1\taSat\n")
        for feature in centromeric_features:
            f.write(f"{feature}\t1\tcentromeric\n")
        f.write("HSat\t1\tcentromeric\n")
        f.write("HSat1\t1\tHSat\n")
        for feature in hsat1_features:
            f.write(f"{feature}\t1\tHSat1\n")
        for feature in hsat_features:
            f.write(f"{feature}\t1\tHSat\n")
        # rDNA branch (separate from centromeric)
        f.write("rDNA\t2\tcategorized\n")
        # Arm branch
        f.write("arm\t3\tcategorized\n")
        f.write("p_arm\t1\tarm\n")
        f.write("q_arm\t1\tarm\n")

    print("Priority tree complete.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Fill gaps in a CenSat BED file and generate the "
                    "priority tree for the region feature set."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input processed CenSat BED file (4th column = group label)."
    )
    parser.add_argument(
        "--lengths", required=True,
        help="Samtools .fai index file (e.g., CHM13.fasta.gz.fai)."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output BED file with complete chromosome tiling."
    )
    parser.add_argument(
        "--priority", required=True,
        help="Output priority tree file for the KaryoScope build."
    )
    args = parser.parse_args()

    fill_bed_gaps(args.lengths, args.input, args.output)
    write_priority_tree(args.priority)


if __name__ == "__main__":
    main()
