#!/usr/bin/env python3
"""
fill_gaps.py

Fill gaps in a sorted BED file with a 'nonrepeat' label based on
chromosome sizes from a .fai file.

chrM is treated as 'exclude' (entire chromosome).

When --kmer-size is specified, the effective end of each chromosome
is trimmed by k-1 bases.

When --gaps is specified (a BED file of N-gap regions), those regions
are labeled 'exclude' in the output, overriding whatever label would
otherwise be assigned.  This is used when assemblies contain modeled
but unsequenced regions (e.g., rDNA arrays represented as Ns).

Usage:
    python fill_gaps.py --fai genome.fai --input sorted.bed --output filled.bed \
        [--kmer-size 31] [--gaps n_regions.bed]
"""

import sys
import argparse
from collections import defaultdict

EXCLUDE_LABEL = "exclude"


def read_chrom_sizes(file_path):
    """
    Reads a two-column chromosome sizes file into a dictionary.
    Returns (chrom_sizes dict, sorted_chroms list in file order).
    """
    chrom_sizes = {}
    sorted_chroms = []
    print(f"Reading chromosome sizes from {file_path}...", file=sys.stderr)
    with open(file_path, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split()
            if len(parts) >= 2:
                if parts[0] not in sorted_chroms:
                    sorted_chroms.append(parts[0])
                chrom_sizes[parts[0]] = int(parts[1])
    print(f"Found {len(chrom_sizes)} chromosomes.", file=sys.stderr)
    return chrom_sizes, sorted_chroms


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


def fill_bed_gaps(chrom_sizes_path, input_bed_path, output_bed_path,
                  trim=0, gap_file=None, kmer_size=0):
    """
    Fills gaps in a BED file with a 'nonrepeat' label based on chromosome sizes.
    If trim > 0, the effective end of each chromosome is reduced by that many bases.
    If gap_file is provided, N-gap regions are labeled 'exclude'.
    """
    chrom_sizes, sorted_chroms = read_chrom_sizes(chrom_sizes_path)
    gaps = read_gaps(gap_file, kmer_size=kmer_size) if gap_file else {}

    # Read all BED entries into memory, grouped by chromosome
    print(f"Reading and grouping features from {input_bed_path}...", file=sys.stderr)
    bed_lines_by_chrom = defaultdict(list)
    with open(input_bed_path, 'r') as f_in:
        for line in f_in:
            if not line.strip() or line.startswith('#'):
                continue
            try:
                parts = line.strip().split('\t')
                chrom = parts[0]
                bed_lines_by_chrom[chrom].append(
                    (int(parts[1]), int(parts[2]), parts[3])
                )
            except (IndexError, ValueError):
                print(f"Warning: Skipping malformed line: {line.strip()}",
                      file=sys.stderr)

    print(f"Writing complete feature set to {output_bed_path}...", file=sys.stderr)
    with open(output_bed_path, 'w') as f_out:
        for chrom in sorted_chroms:
            raw_length = chrom_sizes[chrom]
            effective_length = raw_length - trim
            chrom_gaps = gaps.get(chrom, [])

            # Handle chrM as a special case
            if chrom == 'chrM':
                f_out.write(f"chrM\t0\t{effective_length}\t{EXCLUDE_LABEL}\n")
                continue

            last_pos = 0

            for start, stop, label in bed_lines_by_chrom[chrom]:
                # Clamp feature to effective chromosome length
                if start >= effective_length:
                    break
                stop = min(stop, effective_length)

                if start > last_pos:
                    write_with_gap_overlay(
                        f_out, chrom, last_pos, start, "nonrepeat", chrom_gaps
                    )

                write_with_gap_overlay(
                    f_out, chrom, start, stop, label, chrom_gaps
                )
                last_pos = stop

            if last_pos < effective_length:
                write_with_gap_overlay(
                    f_out, chrom, last_pos, effective_length, "nonrepeat",
                    chrom_gaps
                )

    print("Processing complete.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Fill gaps in a BED file with 'nonrepeat' label."
    )
    parser.add_argument("--fai", required=True,
                        help="Chromosome sizes file (.fai).")
    parser.add_argument("--input", required=True,
                        help="Input sorted BED file.")
    parser.add_argument("--output", required=True,
                        help="Output BED file with gaps filled.")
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

    fill_bed_gaps(args.fai, args.input, args.output, trim=trim,
                  gap_file=args.gaps, kmer_size=args.kmer_size)


if __name__ == '__main__':
    main()
