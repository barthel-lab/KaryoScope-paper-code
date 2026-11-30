#!/usr/bin/env python3
"""
Produce a chromosome-level BED file where each chromosome is a single
feature, along with a priority hierarchy file.

Input:
  - A samtools .fai index file for chromosome names and lengths.

Output:
  - A BED file with one entry per chromosome, where the feature name
    is the chromosome name itself (e.g., chr1, chrX).
  - A priority hierarchy file for use with HKS/KaryoScope that groups
    autosomes by centromere type and sex chromosomes separately.

NOTE: The following choices are baked into this script and may need
editing for different use cases:

  1. chrM is written as a single 'exclude' region.

  2. Chromosome sort order assumes human naming conventions
     (chr1-22, chrX, chrY, chrM). Other organisms may need a
     different natural_sort_key implementation.

  3. The autosome groupings (acrocentric, metacentric, submetacentric)
     follow the standard human karyotype classification.
"""

import sys
import argparse

EXCLUDE_LABEL = "exclude"


def natural_sort_key(chrom_name):
    """
    Generates a key for natural sorting of chromosome names like 'chr1', 'chr10', 'chrX'.
    """
    c = chrom_name.lstrip('chr')
    if c.isdigit():
        return (1, int(c))
    order = {'X': 100, 'Y': 101, 'M': 102}
    return (2, order.get(c.upper(), 999))


def read_fai(file_path):
    """
    Reads a samtools .fai index file and returns a dict of {chrom: length}.

    .fai format: name  length  offset  linebases  linewidth
    """
    chrom_sizes = {}
    print(f"Reading chromosome sizes from {file_path}...", file=sys.stderr)
    with open(file_path, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                chrom_sizes[parts[0]] = int(parts[1])
    print(f"Found {len(chrom_sizes)} chromosomes.", file=sys.stderr)
    return chrom_sizes


def write_chromosome_bed(fai_path, output_bed_path):
    """
    Writes a BED file with one entry per chromosome spanning its full length.
    """
    chrom_sizes = read_fai(fai_path)
    sorted_chroms = sorted(chrom_sizes.keys(), key=natural_sort_key)

    print(f"Writing chromosome BED to {output_bed_path}...", file=sys.stderr)
    with open(output_bed_path, 'w') as f_out:
        for chrom in sorted_chroms:
            length = chrom_sizes[chrom]
            if chrom == 'chrM':
                feature = EXCLUDE_LABEL
            else:
                feature = chrom
            f_out.write(f"{chrom}\t0\t{length}\t{feature}\n")

    print("Processing complete.", file=sys.stderr)


def write_priority_file(output_path):
    """
    Writes the priority hierarchy file for the chromosome feature set.

    Hierarchy:
      categorized
      ├── autosome (priority 1)
      │   ├── acrocentric (priority 1)
      │   │   ├── chr13, chr14, chr15, chr21, chr22
      │   ├── metacentric (priority 1)
      │   │   ├── chr1, chr3, chr16, chr19, chr20
      │   └── submetacentric (priority 1)
      │       ├── chr2, chr4, chr5, chr6, chr7, chr8, chr9, chr10,
      │       │   chr11, chr12, chr17, chr18
      └── sex (priority 1)
          ├── chrX, chrY
    """
    acrocentric_chroms = ["chr13", "chr14", "chr15", "chr21", "chr22"]
    metacentric_chroms = ["chr1", "chr3", "chr16", "chr19", "chr20"]
    submetacentric_chroms = [
        "chr2", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9",
        "chr10", "chr11", "chr12", "chr17", "chr18"
    ]
    sex_chroms = ["chrX", "chrY"]

    print(f"Writing priority hierarchy to {output_path}...", file=sys.stderr)
    with open(output_path, "w") as f:
        f.write("autosome\t1\tcategorized\n")
        f.write("acrocentric\t1\tautosome\n")
        for chrom in acrocentric_chroms:
            f.write(f"{chrom}\t1\tacrocentric\n")
        f.write("metacentric\t1\tautosome\n")
        for chrom in metacentric_chroms:
            f.write(f"{chrom}\t1\tmetacentric\n")
        f.write("submetacentric\t1\tautosome\n")
        for chrom in submetacentric_chroms:
            f.write(f"{chrom}\t1\tsubmetacentric\n")
        f.write("sex\t1\tcategorized\n")
        for chrom in sex_chroms:
            f.write(f"{chrom}\t1\tsex\n")


def main():
    parser = argparse.ArgumentParser(
        description="Produce a chromosome-level BED and priority hierarchy file."
    )
    parser.add_argument(
        "--lengths", required=True,
        help="Samtools .fai index file (e.g., genome.fasta.gz.fai)."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output BED file with one entry per chromosome."
    )
    parser.add_argument(
        "--priority", required=True,
        help="Output priority hierarchy file for HKS/KaryoScope."
    )
    args = parser.parse_args()

    write_chromosome_bed(args.lengths, args.output)
    write_priority_file(args.priority)


if __name__ == "__main__":
    main()
