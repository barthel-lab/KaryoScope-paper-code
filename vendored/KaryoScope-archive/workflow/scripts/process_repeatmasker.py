#!/usr/bin/env python3
"""
Process RepeatMasker output into a simplified BED file with grouped
repeat family annotations in the 4th column.

Expects the 14-column UCSC bigBed/BED format where column 4 encodes
the repeat as  name#class/subfamily  (e.g., "TAR1#Satellite/subtelo",
"L1M5#LINE/L1").  The class (the part between '#' and '/') is
extracted and mapped to a KaryoScope group name.

DNA? is merged into DNA.  All other classes map directly to their
class name.
"""

import sys
import argparse


# RepeatMasker class → group name.  DNA? is merged into DNA.
CLASS_TO_GROUP = {
    "DNA":             "DNA",
    "DNA?":            "DNA",
    "LINE":            "LINE",
    "Low_complexity":  "Low_complexity",
    "LTR":             "LTR",
    "RC":              "RC",
    "Retroposon":      "Retroposon",
    "rRNA":            "rRNA",
    "Satellite":       "Satellite",
    "scRNA":           "scRNA",
    "Simple_repeat":   "Simple_repeat",
    "SINE":            "SINE",
    "snRNA":           "snRNA",
    "srpRNA":          "srpRNA",
    "tRNA":            "tRNA",
    "Unknown":         "Unknown",
}


def extract_class(name_field):
    """
    Extract the repeat class from a column-4 value like 'TAR1#Satellite/subtelo'.

    Returns the class part (e.g., 'Satellite').  If no '#' is present,
    returns the whole field (for robustness).
    """
    if "#" in name_field:
        after_hash = name_field.split("#", 1)[1]   # 'Satellite/subtelo'
        return after_hash.split("/", 1)[0]          # 'Satellite'
    return name_field


def main():
    parser = argparse.ArgumentParser(
        description="Process RepeatMasker output into grouped repeat BED."
    )
    parser.add_argument("--input", required=True, help="Input RepeatMasker BED file (14-column UCSC format).")
    parser.add_argument("--output", required=True, help="Output BED file.")
    args = parser.parse_args()

    with open(args.input, "r") as input_file, open(args.output, "w") as output_file:
        for line in input_file:
            parts = line.strip().split("\t")
            chrom, start, stop = parts[0], parts[1], parts[2]
            rm_class = extract_class(parts[3])

            group = CLASS_TO_GROUP.get(rm_class)
            if group is None:
                print(f"Warning: Unrecognized class '{rm_class}'",
                      file=sys.stderr)
                continue

            output_file.write(f"{chrom}\t{start}\t{stop}\t{group}\n")


if __name__ == "__main__":
    main()
