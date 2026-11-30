# Vendored from barthel-lab/KaryoScope-archive, commit 5752434 (public), path
# workflow/scripts/get_centromeres.py. Author: Rhyker Ranallo-Benavidez. Unmodified below this header.
# This is the version that wrote the per-sample centromere intervals behind Fig. 5 (2026-02-11):
# it treats the v1 label arm_multigroup1 as arm. Later versions (f15c29b, 6d94b36) were changed for
# the v2 database, whose labels have no _multigroup1 suffix: they test for the label "arm" in its
# place, so on v1 annotations arm_multigroup1 falls through to centromeric and the v1 intervals are
# not reproduced.
#
import argparse
import sys
import gzip
from collections import defaultdict

def get_simple_region(feature_name):
    """Deduces the simple region (p_arm, q_arm, etc.) from a feature name."""
    name = feature_name.lower()
    if "p_arm" in name:
        return "p_arm"
    elif "q_arm" in name or "arm_multigroup1" in name:
        return "q_arm"
    elif "tel" in name:
        return "telomere"
    elif "novel" in name:
        return "novel"
    else:  # All other features are treated as centromeric
        return "centromere"

def parse_args():
    parser = argparse.ArgumentParser(description="Extract centromere coordinates from feature BED file.")
    parser.add_argument("--input_coarse", required=True, help="Input BED file with features (1Mbp). Supports .gz.")
    parser.add_argument("--input_fine", required=False, help="Input BED file with features (100kbp) for refinement. Supports .gz.")
    parser.add_argument("--output", required=True, help="Output BED file for centromere")
    return parser.parse_args()

def open_file(filename, mode='r'):
    """Helper to open files transparently with gzip support."""
    if filename.endswith('.gz'):
        return gzip.open(filename, mode + 't') # 'rt' for reading text
    return open(filename, mode)

def main():
    args = parse_args()
    
    # Format: {chrom: {'min': inf, 'max': 0}}
    centromere_ranges = defaultdict(lambda: {'min': float('inf'), 'max': 0})
    chrom_order = [] # To preserve order of appearance
    
    # 1. Process Coarse File (1Mbp)
    with open_file(args.input_coarse) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 4: continue
            
            try:
                chrom = parts[0]
                start = int(parts[1])
                stop = int(parts[2])
                feature_name = parts[3]
            except ValueError:
                continue # Skip headers
            
            if get_simple_region(feature_name) == "centromere":
                if chrom not in centromere_ranges:
                    chrom_order.append(chrom)
                centromere_ranges[chrom]['min'] = min(centromere_ranges[chrom]['min'], start)
                centromere_ranges[chrom]['max'] = max(centromere_ranges[chrom]['max'], stop)

    # 2. Process Fine File (100kbp Refinement)
    if args.input_fine:
        refined_ranges = defaultdict(lambda: {'min': float('inf'), 'max': 0})
        
        # Build search windows based on coarse findings (+/- 1Mb buffer)
        search_windows = {}
        for chrom, ranges in centromere_ranges.items():
            window_start = max(0, ranges['min'] - 1000000)
            window_end = ranges['max'] + 1000000
            search_windows[chrom] = (window_start, window_end)
            
        with open_file(args.input_fine) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 4: continue
                
                try:
                    chrom = parts[0]
                    start = int(parts[1])
                    stop = int(parts[2])
                    feature_name = parts[3]
                except ValueError:
                    continue
                
                if chrom in search_windows:
                    win_start, win_end = search_windows[chrom]
                    # Check if feature falls within the search window
                    if start >= win_start and stop <= win_end:
                         if get_simple_region(feature_name) == "centromere":
                            refined_ranges[chrom]['min'] = min(refined_ranges[chrom]['min'], start)
                            refined_ranges[chrom]['max'] = max(refined_ranges[chrom]['max'], stop)
                            
        # Update main ranges with refined data where found
        for chrom, refined in refined_ranges.items():
            if refined['max'] > 0:
                centromere_ranges[chrom] = refined

    # 3. Output Results
    with open(args.output, 'w') as out:
        for chrom in chrom_order:
            if centromere_ranges[chrom]['max'] > 0:
                min_start = centromere_ranges[chrom]['min']
                max_end = centromere_ranges[chrom]['max']
                out.write(f"{chrom}\t{min_start}\t{max_end}\n")

if __name__ == "__main__":
    main()
