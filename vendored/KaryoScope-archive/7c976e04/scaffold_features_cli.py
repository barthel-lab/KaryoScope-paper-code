# Vendored from the KaryoScope-archive pipeline, commit 7c976e04 (public in
# barthel-lab/KaryoScope-museum), path workflow/scripts/scaffold_features_cli.py.
# Author: Rhyker Ranallo-Benavidez. Unmodified below this header.
# Fig. 1c: renames and orients the per-haplotype BEDs by scaffold_stats.py's table (hg002/README.md).
import argparse
import sys
import gzip
from collections import defaultdict

def parse_args():
    parser = argparse.ArgumentParser(description="Scaffold BED features based on stats file.")
    parser.add_argument("--stats", required=True, help="Input scaffold stats file")
    parser.add_argument("--bed", required=True, nargs='+', help="Input BED features file(s)")
    parser.add_argument("--output", required=True, help="Output scaffolded BED file")
    return parser.parse_args()

def load_stats(stats_file):
    """
    Loads scaffold order and flip status from stats file.
    Returns a list of (scaffold_name, is_flipped) tuples in order.
    """
    scaffold_order = []
    with open(stats_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if not parts: continue
            full_scaffold_name = parts[0]
            
            is_flipped = False
            
            # Check for _rc suffix
            if full_scaffold_name.endswith("_rc"):
                is_flipped = True
                stripped_name = full_scaffold_name[:-3]
            else:
                stripped_name = full_scaffold_name
                
            parts_split = stripped_name.split("_")
            if len(parts_split) > 2:
                 original_name = "_".join(parts_split[2:])
            else:
                 original_name = stripped_name
                 
            scaffold_order.append((original_name, is_flipped, full_scaffold_name))
            
    return scaffold_order

def main():
    args = parse_args()
    
    # 1. Load Stats
    # List of (full_name_without_rc, is_flipped, original_full_name)
    stats_order = load_stats(args.stats)
    
    features_by_scaffold = defaultdict(list)
    scaffold_lengths = defaultdict(int)
    
    # 2. Load BED(s) and infer lengths
    for bed_file in args.bed:
        if bed_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        with open_func(bed_file, mode) as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) < 3: continue
                
                scaffold = parts[0]
                start = int(parts[1])
                stop = int(parts[2])
                # Keep the rest of the line content to write back
                rest = parts[3:]
                
                features_by_scaffold[scaffold].append((start, stop, rest))
                scaffold_lengths[scaffold] = max(scaffold_lengths[scaffold], stop)
            
    with open(args.output, 'w') as out:
        for stats_name, is_flipped, full_name in stats_order:
            # We need to find which input scaffold corresponds to this stats_name.
            
            matched_scaffold = None
            if stats_name in features_by_scaffold:
                matched_scaffold = stats_name
            
            if matched_scaffold:
                features = features_by_scaffold[matched_scaffold]
                length = scaffold_lengths[matched_scaffold]
                
                if is_flipped:
                    # Flip features
                    # new_start = length - stop
                    # new_stop = length - start
                    # And reverse the order of features
                    
                    flipped_features = []
                    for start, stop, rest in reversed(features):
                        new_start = length - stop
                        new_stop = length - start
                        flipped_features.append((new_start, new_stop, rest))
                    
                    features_to_write = flipped_features
                else:
                    features_to_write = features
                
                for start, stop, rest in features_to_write:
                    out.write(f"{full_name}\t{start}\t{stop}\t{'\t'.join(rest)}\n")
            else:
                pass

if __name__ == "__main__":
    main()
