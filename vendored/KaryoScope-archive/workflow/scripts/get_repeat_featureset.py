#!/usr/bin/env python3
"""
Fill gaps in a repeat-annotated BED file with 'nonrepeat' regions,
producing a complete tiling of each chromosome.

Input:
  - A BED file of repeat annotations (4th column = label).
  - A samtools .fai index file for chromosome names and lengths.

Output:
  - A BED file where every base pair is covered by exactly one feature,
    with gaps between repeats filled by 'nonrepeat'.
  - A priority hierarchy file for use with HKS/KaryoScope.

NOTE: The following choices are baked into this script and may need
editing for different use cases:

  1. chrM is written as a single 'exclude' region spanning the full
     chromosome. If you want chrM repeats annotated normally, remove
     or modify the chrM special case below (search for 'chrM').

  2. The gap-fill label is 'nonrepeat'. Change GAP_LABEL if desired.

  3. Chromosome sort order assumes human naming conventions
     (chr1-22, chrX, chrY, chrM). Other organisms may need a
     different natural_sort_key implementation.
"""

import sys
import argparse
from collections import defaultdict

GAP_LABEL = "nonrepeat"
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


def fill_bed_gaps(fai_path, input_bed_path, output_bed_path):
    """
    Fills gaps in a BED file with 'nonrepeat' regions based on chromosome
    sizes from a .fai index.
    """
    chrom_sizes = read_fai(fai_path)

    # Read all BED entries into memory, grouped by chromosome
    print(f"Reading and grouping features from {input_bed_path}...", file=sys.stderr)
    bed_lines_by_chrom = defaultdict(list)
    with open(input_bed_path, 'r') as f_in:
        for line in f_in:
            if not line.strip() or line.startswith('#'):
                continue
            try:
                chrom = line.split('\t')[0]
                bed_lines_by_chrom[chrom].append(line)
            except IndexError:
                print(f"Warning: Skipping malformed line: {line.strip()}", file=sys.stderr)

    # Get a sorted list of all chromosomes to process
    sorted_chroms = sorted(chrom_sizes.keys(), key=natural_sort_key)

    print(f"Writing complete feature set to {output_bed_path}...", file=sys.stderr)
    with open(output_bed_path, 'w') as f_out:
        for chrom in sorted_chroms:
            chrom_len = chrom_sizes[chrom]

            # NOTE: chrM is excluded as a single region. Remove this block
            # if you want chrM repeats annotated normally.
            if chrom == 'chrM':
                f_out.write(f"chrM\t0\t{chrom_len}\t{EXCLUDE_LABEL}\n")
                continue

            last_pos = 0

            # Process each feature on the current chromosome
            for line in bed_lines_by_chrom[chrom]:
                try:
                    parts = line.strip().split('\t')
                    start, end = int(parts[1]), int(parts[2])
                except (ValueError, IndexError):
                    continue

                # If there's a gap, fill it with 'nonrepeat'
                if start > last_pos:
                    f_out.write(f"{chrom}\t{last_pos}\t{start}\t{GAP_LABEL}\n")

                # Write the original feature
                f_out.write(line)

                # Update our position
                last_pos = end

            # After the last feature, fill the final gap to the end of the chromosome
            if last_pos < chrom_len:
                f_out.write(f"{chrom}\t{last_pos}\t{chrom_len}\t{GAP_LABEL}\n")

    print("Processing complete.", file=sys.stderr)


def write_priority_file(output_path):
    """
    Writes the priority hierarchy file for the repeat feature set.

    Hierarchy:
      categorized
      ├── repeat (priority 1)
      │   ├── Interspersed_Repeat (priority 1)
      │   │   ├── RNA → rRNA, scRNA, snRNA, srpRNA, tRNA
      │   │   ├── Transposable_Element
      │   │   │   ├── Class_I_Retrotransposition → LINE, LINE-dep. Retroposon (→ Retroposon, SINE), LTR
      │   │   │   └── Class_II_DNA_Transposition → DNA, RC
      │   │   └── Unknown
      │   ├── Satellite (priority 2)
      │   └── Noninterspersed (priority 3) → Low_complexity, Simple_repeat
      └── nonrepeat (priority 2)
    """
    RNA_features = ["rRNA", "scRNA", "snRNA", "srpRNA", "tRNA"]
    Class_I_Retrotransposition_features = ["LINE", "LINE-dependent_Retroposon"]
    LINE_dependent_Retroposon_features = ["Retroposon", "SINE"]
    Class_II_DNA_Transposition_features = ["DNA", "RC"]
    Noninterspersed_features = ["Low_complexity", "Simple_repeat"]

    print(f"Writing priority hierarchy to {output_path}...", file=sys.stderr)
    with open(output_path, "w") as f:
        f.write("repeat\t1\tcategorized\n")
        # Interspersed Repeat branch (priority 1 under repeat)
        f.write("Interspersed_Repeat\t1\trepeat\n")
        f.write("RNA\t1\tInterspersed_Repeat\n")
        for feature in RNA_features:
            f.write(f"{feature}\t1\tRNA\n")
        f.write("Transposable_Element\t1\tInterspersed_Repeat\n")
        f.write("Class_I_Retrotransposition\t1\tTransposable_Element\n")
        for feature in Class_I_Retrotransposition_features:
            f.write(f"{feature}\t1\tClass_I_Retrotransposition\n")
        for feature in LINE_dependent_Retroposon_features:
            f.write(f"{feature}\t1\tLINE-dependent_Retroposon\n")
        f.write("LTR\t1\tClass_I_Retrotransposition\n")
        f.write("Class_II_DNA_Transposition\t1\tTransposable_Element\n")
        for feature in Class_II_DNA_Transposition_features:
            f.write(f"{feature}\t1\tClass_II_DNA_Transposition\n")
        f.write("Unknown\t1\tInterspersed_Repeat\n")
        # Satellite (priority 2 under repeat — leaf node)
        f.write("Satellite\t2\trepeat\n")
        # Noninterspersed branch (priority 3 under repeat)
        f.write("Noninterspersed\t3\trepeat\n")
        for feature in Noninterspersed_features:
            f.write(f"{feature}\t1\tNoninterspersed\n")
        # Nonrepeat
        f.write("nonrepeat\t2\tcategorized\n")


def main():
    parser = argparse.ArgumentParser(
        description="Fill gaps in a repeat BED file with 'nonrepeat' regions."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input BED file of repeat annotations (4th column = label)."
    )
    parser.add_argument(
        "--lengths", required=True,
        help="Samtools .fai index file (e.g., genome.fasta.gz.fai)."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output BED file with complete chromosome tiling."
    )
    parser.add_argument(
        "--priority", required=True,
        help="Output priority hierarchy file for HKS/KaryoScope."
    )
    args = parser.parse_args()

    fill_bed_gaps(args.lengths, args.input, args.output)
    write_priority_file(args.priority)


if __name__ == "__main__":
    main()
