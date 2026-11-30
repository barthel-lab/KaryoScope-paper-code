#!/usr/bin/env python3
"""
fill_gaps_censat.py

Fill gaps in a processed/sorted censat BED file to produce a complete
tiling of each chromosome, using gap-labelling logic consistent with
get_region_featureset.py (used during KaryoScope index construction).

Gap-filling logic:
  - Centromere boundaries are defined by the first and last 'ct'
    (centromeric transition) feature on each chromosome.  If no ct
    features exist, the extent of all centromeric features is used
    as a fallback.
  - Gaps before the centromere start  -> p_arm
  - Gaps after the centromere end     -> q_arm
  - Gaps within the centromere        -> p_arm  (fallback; complete
    CenSat should fully cover centromeres so this case should not
    arise in practice)
  - No centromere boundaries at all   -> p_arm  (safe default)
  - chrM -> exclude (entire chromosome)

When --kmer-size is specified, the effective end of each chromosome
is trimmed by k-1 bases.

When --gaps is specified (a BED file of N-gap regions), those regions
are labeled 'exclude' in the output, overriding whatever label would
otherwise be assigned.  This is used when assemblies contain modeled
but unsequenced regions (e.g., rDNA arrays represented as Ns).

Also outputs centromere coordinates (ct boundaries) as a second file.

Usage:
    python fill_gaps_censat.py --fai genome.fai --input sorted.bed \\
        --output filled.bed --centromeres centromeres.bed \\
        [--kmer-size 31] [--gaps n_regions.bed]
"""

import sys
import argparse
from collections import defaultdict

EXCLUDE_LABEL = "exclude"

# Labels that are NOT centromeric features (used for ct-fallback logic)
NON_CENTROMERIC = {"p_arm", "q_arm", "exclude"}


def _gap_label(gap_start, gap_end, cen_start, cen_end):
    """
    Determine the label for a gap region based on its position relative
    to the centromere boundaries.

    Matches the logic in get_region_featureset.py:
      - Entirely before centromere  -> p_arm
      - Entirely after centromere   -> q_arm
      - No centromere boundaries    -> p_arm (safe default)
      - Within centromere           -> p_arm (fallback; should not occur
        with genome-wide CenSat that fully covers centromeres)
    """
    if cen_start is None:
        return "p_arm"
    if gap_end <= cen_start:
        return "p_arm"
    if gap_start >= cen_end:
        return "q_arm"
    # Gap within centromere -- should not happen with complete CenSat
    return "p_arm"


def find_centromere_boundaries(chrom_features):
    """
    Determine centromere boundaries per chromosome using 'ct'
    (centromeric transition) features, with fallback to the extent
    of all centromeric features.

    Matches the logic in get_region_featureset.py.

    Returns {chrom: (cen_start, cen_end)}.
    """
    boundaries = {}
    for chrom, features in chrom_features.items():
        ct_start, ct_end = None, None
        all_start, all_end = None, None

        for start, stop, label in features:
            # Track ct boundaries
            if label == "ct":
                if ct_start is None or start < ct_start:
                    ct_start = start
                if ct_end is None or stop > ct_end:
                    ct_end = stop

            # Track extent of all centromeric features (fallback)
            if label not in NON_CENTROMERIC:
                if all_start is None or start < all_start:
                    all_start = start
                if all_end is None or stop > all_end:
                    all_end = stop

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
            print(f"  {chrom}: WARNING -- no centromeric features found",
                  file=sys.stderr)

    return boundaries


def read_gaps(gap_file, kmer_size=0):
    """
    Read a BED file of gap regions (e.g., N-runs in the assembly).
    Returns {chrom: [(start, end), ...]} sorted by start position.

    If kmer_size > 1, each gap is extended by k-1 bases on the left
    (start) side, because k-mers overlapping even one N are invalid.
    The first valid k-mer after a gap starts exactly at gap_end, so
    no right-side extension is needed.
    """
    extend = max(0, kmer_size - 1) if kmer_size > 1 else 0
    gaps = defaultdict(list)
    with open(gap_file, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            start = max(0, start - extend)
            gaps[chrom].append((start, end))
    # Sort each chromosome's gaps by start position
    for chrom in gaps:
        gaps[chrom].sort()
    total = sum(len(v) for v in gaps.values())
    if extend > 0:
        print(f"Read {total} gap regions from {gap_file} "
              f"(extended {extend} bp left for k={kmer_size}).",
              file=sys.stderr)
    else:
        print(f"Read {total} gap regions from {gap_file}.", file=sys.stderr)
    return gaps


def write_with_gap_overlay(f_out, chrom, start, end, label, gap_intervals):
    """
    Write a BED region, splitting it if it overlaps any gap intervals.
    Gap-overlapping portions are written as 'exclude'; non-overlapping
    portions keep the original label.

    gap_intervals is a sorted list of (gap_start, gap_end) for this chromosome.
    """
    if not gap_intervals:
        f_out.write(f"{chrom}\t{start}\t{end}\t{label}\n")
        return

    pos = start
    for gap_start, gap_end in gap_intervals:
        # Skip gaps entirely before our region
        if gap_end <= pos:
            continue
        # Stop if gaps are entirely past our region
        if gap_start >= end:
            break

        # Write portion before the gap
        if gap_start > pos:
            f_out.write(f"{chrom}\t{pos}\t{gap_start}\t{label}\n")

        # Write the gap overlap as exclude
        overlap_start = max(pos, gap_start)
        overlap_end = min(end, gap_end)
        f_out.write(f"{chrom}\t{overlap_start}\t{overlap_end}\t{EXCLUDE_LABEL}\n")

        pos = overlap_end

    # Write remainder after all gaps
    if pos < end:
        f_out.write(f"{chrom}\t{pos}\t{end}\t{label}\n")


def main():
    parser = argparse.ArgumentParser(
        description="Fill gaps in a censat BED file with arm labels, "
                    "using logic consistent with get_region_featureset.py."
    )
    parser.add_argument("--fai", required=True,
                        help="Chromosome sizes file (.fai).")
    parser.add_argument("--input", required=True,
                        help="Input sorted censat BED file.")
    parser.add_argument("--output", required=True,
                        help="Output BED file with gaps filled.")
    parser.add_argument("--centromeres", required=True,
                        help="Output centromere coordinates BED file.")
    parser.add_argument("--kmer-size", type=int, default=0,
                        help="If set, trim the last k-1 bases from each "
                             "chromosome to exclude positions that KaryoScope "
                             "cannot annotate (default: 0, no trimming).")
    parser.add_argument("--gaps", default=None,
                        help="BED file of N-gap regions to label as 'exclude' "
                             "(e.g., from find_n_regions.py). Optional.")
    args = parser.parse_args()

    trim = max(0, args.kmer_size - 1) if args.kmer_size > 0 else 0
    if trim > 0:
        print(f"Trimming last {trim} bp from each chromosome "
              f"(kmer-size={args.kmer_size}).", file=sys.stderr)

    gaps = read_gaps(args.gaps, kmer_size=args.kmer_size) if args.gaps else {}

    # Read chromosome lengths from FAI (preserving file order)
    chrom_lengths = {}
    chrom_order = []
    with open(args.fai) as f:
        for line in f:
            parts = line.strip().split('\t')
            chrom = parts[0]
            chrom_lengths[chrom] = int(parts[1])
            if chrom not in chrom_order:
                chrom_order.append(chrom)

    print(f"Read {len(chrom_lengths)} chromosomes from {args.fai}.",
          file=sys.stderr)

    # Read existing BED features, grouped by chromosome
    chrom_features = defaultdict(list)
    print(f"Reading features from {args.input}...", file=sys.stderr)
    with open(args.input) as f:
        for line in f:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom, start, stop, name = parts[0], int(parts[1]), int(parts[2]), parts[3]
            if chrom in chrom_lengths:
                chrom_features[chrom].append((start, stop, name))

    # Determine centromere boundaries from ct features
    print("Determining centromere boundaries...", file=sys.stderr)
    cen_bounds = find_centromere_boundaries(chrom_features)

    # Collect centromere coordinates for the centromeres output file
    centromeres = []
    for chrom in chrom_order:
        if chrom in cen_bounds:
            cen_start, cen_end = cen_bounds[chrom]
            centromeres.append((chrom, cen_start, cen_end))

    # Write output with gaps filled
    print(f"Writing gap-filled features to {args.output}...", file=sys.stderr)
    with open(args.output, 'w') as out:
        for chrom in chrom_order:
            raw_length = chrom_lengths[chrom]
            effective_length = raw_length - trim
            features = sorted(chrom_features[chrom], key=lambda x: x[0])
            chrom_gaps = gaps.get(chrom, [])

            # chrM is excluded entirely
            if chrom == 'chrM':
                out.write(f"{chrom}\t0\t{effective_length}\t{EXCLUDE_LABEL}\n")
                continue

            # Get centromere boundaries for this chromosome
            cen_start, cen_end = cen_bounds.get(chrom, (None, None))

            # Handle chromosomes with no features
            if not features:
                label = _gap_label(0, effective_length, cen_start, cen_end)
                write_with_gap_overlay(
                    out, chrom, 0, effective_length, label, chrom_gaps
                )
                continue

            pos = 0
            for start, stop, name in features:
                # Clamp feature to effective chromosome length
                if start >= effective_length:
                    break
                stop = min(stop, effective_length)

                # Fill gap before this feature
                if start > pos:
                    label = _gap_label(pos, start, cen_start, cen_end)
                    write_with_gap_overlay(
                        out, chrom, pos, start, label, chrom_gaps
                    )

                # Write the feature
                write_with_gap_overlay(
                    out, chrom, start, stop, name, chrom_gaps
                )
                pos = stop

            # Fill final gap to effective end of chromosome
            if pos < effective_length:
                label = _gap_label(pos, effective_length, cen_start, cen_end)
                write_with_gap_overlay(
                    out, chrom, pos, effective_length, label, chrom_gaps
                )

    print("Gap-filling complete.", file=sys.stderr)

    # Write centromere coordinates
    print(f"Writing centromere coordinates to {args.centromeres}...",
          file=sys.stderr)
    with open(args.centromeres, 'w') as cen_out:
        for chrom, start, stop in centromeres:
            cen_out.write(f"{chrom}\t{start}\t{stop}\tcentromere\n")

    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
