#!/usr/bin/env python3
"""
Merge nearby features in a sorted BED file based on genomic distance.

Given a sorted BED file, this script merges features on the same
chromosome that are within a specified maximum gap distance. All
merged regions are assigned a single user-specified label.

Input:
  - A sorted BED file (at least 3 columns: chrom, start, end).

Output:
  - A 4-column BED file where nearby features have been merged and
    labelled with the specified label.

NOTE:
  1. The input BED must be sorted by chromosome and position.
  2. Features on different chromosomes are never merged.
  3. The label column from the input (if any) is ignored; all output
     regions receive the label specified by --label.
"""

import sys
import argparse


def merge_bed_features(input_bed, output_bed, max_distance, label):
    """
    Merges features in a sorted BED file that are within a specified distance.

    Args:
        input_bed (str): Path to the input sorted BED file.
        output_bed (str): Path to the output BED file.
        max_distance (int): The maximum distance (bp) between features to merge.
        label (str): Label to assign to all merged output regions.
    """
    print(f"Reading from {input_bed}...", file=sys.stderr)
    print(f"Will write merged features to {output_bed}", file=sys.stderr)

    try:
        in_handle = open(input_bed, 'r')
        out_handle = open(output_bed, 'w')
    except FileNotFoundError:
        print(f"Error: The file '{input_bed}' was not found.", file=sys.stderr)
        sys.exit(1)

    current_chrom = None
    current_start = 0
    current_end = 0

    for line in in_handle:
        # Skip header or comment lines
        if line.startswith(('#', 'track', 'browser')):
            continue

        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue

        chrom, start, end = parts[0], int(parts[1]), int(parts[2])

        # If this is the very first feature, initialize the merged interval
        if current_chrom is None:
            current_chrom = chrom
            current_start = start
            current_end = end
            continue

        # Check if the new feature is on the same chromosome and within merge distance
        if chrom == current_chrom and (start - current_end) <= max_distance:
            current_end = max(current_end, end)
        else:
            out_handle.write(f"{current_chrom}\t{current_start}\t{current_end}\t{label}\n")
            current_chrom = chrom
            current_start = start
            current_end = end

    # Write the last merged feature
    if current_chrom is not None:
        out_handle.write(f"{current_chrom}\t{current_start}\t{current_end}\t{label}\n")

    in_handle.close()
    out_handle.close()
    print(f"Merging complete. Output saved to {output_bed}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Merge nearby features in a sorted BED file."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input sorted BED file."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output merged BED file."
    )
    parser.add_argument(
        "--maxgap", type=int, required=True,
        help="Maximum gap (bp) between features to merge."
    )
    parser.add_argument(
        "--label", required=True,
        help="Label to assign to all merged output regions."
    )
    args = parser.parse_args()

    if args.maxgap < 0:
        print("Error: --maxgap cannot be negative.", file=sys.stderr)
        sys.exit(1)

    merge_bed_features(args.input, args.output, args.maxgap, args.label)


if __name__ == "__main__":
    main()
