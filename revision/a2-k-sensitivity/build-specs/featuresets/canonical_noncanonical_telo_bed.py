#!/usr/bin/env python3
"""
Classify telomeric sequence positions as canonical or non-canonical
telomere based on k-mer content.

Input:
  - A FASTA file where sequence names are in '{chrom}:{start}-{end}'
    format (e.g., as produced by `bedtools getfasta`).

Output:
  - A BED file where each base pair within the input regions is
    labelled as either 'canonical_telomere' or 'noncanonical_telomere'.
    Adjacent positions with the same label are merged.

Algorithm:
  For each position, a k-mer of length k (default 31) starting at
  that position is checked against the set of all 12 canonical
  telomere k-mers (6 rotations of TTAGGG and 6 of its reverse
  complement CCCTAA). If the k-mer matches, the position is labelled
  'canonical_telomere'; otherwise 'noncanonical_telomere'. Positions
  near the end of a sequence where a full k-mer cannot be formed are
  labelled 'noncanonical_telomere'.

NOTE:
  1. The canonical telomere repeat unit is TTAGGG (human). Other
     organisms may use a different repeat unit.
  2. k=31 is used by default to match HKS k-mer size.
"""

import argparse
import sys
import re


def generate_canonical_telomeres(repeat_unit="TTAGGG", k=31):
    """
    Generates the set of 12 canonical telomere sequences of length k.
    This generates a long repeat string and extracts all possible
    k-mer frames for both forward and reverse complement strands.
    """
    complement_map = str.maketrans("ATCG", "TAGC")

    # Create a forward repeat string long enough to slice any k-mer frame
    forward_repeat_long = (repeat_unit * ((k + len(repeat_unit) - 1) // len(repeat_unit) + 1))

    # Create the reverse complement unit and the long version
    reverse_complement_unit = repeat_unit.translate(complement_map)[::-1]
    reverse_repeat_long = (reverse_complement_unit * ((k + len(reverse_complement_unit) - 1) // len(reverse_complement_unit) + 1))

    canonical_set = set()

    # Extract all k-mer frames for both strands
    for i in range(len(repeat_unit)):
        perm_forward = forward_repeat_long[i:i+k]
        canonical_set.add(perm_forward.upper())

        perm_reverse = reverse_repeat_long[i:i+k]
        canonical_set.add(perm_reverse.upper())

    return canonical_set


def parse_fasta(file_handle):
    """
    A simple FASTA parser that yields sequence headers and sequences.

    Yields:
        tuple: (header, sequence) pairs.
    """
    header = None
    sequence_parts = []
    for line in file_handle:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if header:
                yield header, ''.join(sequence_parts)
            header = line[1:]
            sequence_parts = []
        else:
            sequence_parts.append(line)
    if header:
        yield header, ''.join(sequence_parts)


def process_sequences(fasta_path, bed_path, k=31):
    """
    Reads a FASTA file, classifies k-mers as canonical or non-canonical
    telomere, merges consecutive regions with the same label, and writes
    a BED file.
    """
    print(f"Generating canonical {k}-mers for telomere repeats...", file=sys.stderr)
    canonical_telomeres = generate_canonical_telomeres(k=k)
    print(f"Found {len(canonical_telomeres)} unique canonical telomere sequences.",
          file=sys.stderr)

    header_pattern = re.compile(r'(.+):(\d+)-(\d+)')

    try:
        with open(fasta_path, 'r') as fasta_file, open(bed_path, 'w') as bed_file:
            print(f"Processing sequences from {fasta_path}...", file=sys.stderr)

            for header, sequence in parse_fasta(fasta_file):
                match = header_pattern.match(header)
                if not match:
                    print(f"Warning: Skipping sequence with malformed header: {header}",
                          file=sys.stderr)
                    continue

                chrom = match.group(1)
                region_start = int(match.group(2))
                region_end = int(match.group(3))

                seq_len = len(sequence)
                if seq_len == 0:
                    continue

                sequence_upper = sequence.upper()

                # State variables for merging consecutive regions
                current_label = None
                current_start = -1

                def write_region(end_pos):
                    if current_label is not None:
                        bed_file.write(f"{chrom}\t{current_start}\t{end_pos}\t{current_label}\n")

                # Iterate through the sequence to classify each position
                for i in range(seq_len):
                    pos_start = region_start + i
                    label = "noncanonical_telomere"

                    # We can only form a k-mer if there are enough bases left
                    if i <= seq_len - k:
                        kmer = sequence_upper[i:i+k]
                        if kmer in canonical_telomeres:
                            label = "canonical_telomere"

                    # Initialize on the first base of the sequence
                    if current_label is None:
                        current_label = label
                        current_start = pos_start
                    # If the label changes, write the previous region and start a new one
                    elif label != current_label:
                        write_region(pos_start)
                        current_label = label
                        current_start = pos_start

                # After the loop, write the final region for the sequence
                write_region(region_end)

            print(f"Processing complete. Output written to {bed_path}", file=sys.stderr)

    except FileNotFoundError:
        print(f"Error: Input file not found at {fasta_path}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"An unexpected error occurred: {e}", file=sys.stderr)
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description="Classify telomeric positions as canonical or "
                    "non-canonical based on k-mer content."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input FASTA file. Sequence names must be in "
             "'{chrom}:{start}-{end}' format (e.g., from bedtools getfasta)."
    )
    parser.add_argument(
        "--output", required=True,
        help="Output BED file with canonical/noncanonical telomere labels."
    )
    parser.add_argument(
        "-k", type=int, default=31,
        help="k-mer size for classification (default: 31)."
    )
    args = parser.parse_args()

    process_sequences(args.input, args.output, k=args.k)


if __name__ == "__main__":
    main()
