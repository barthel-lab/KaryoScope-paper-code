# Vendored from the KaryoScope-archive pipeline, commit 7c976e04 (public in
# barthel-lab/KaryoScope-museum), path workflow/scripts/bin_features.py.
# Author: Rhyker Ranallo-Benavidez. Unmodified below this header.
# Fig. 1c binning (HG002, hg002/README.md). Not the 4434885 copy in ../bin_features.py:
# this version has --hierarchy/--feature-set and calls a bin novel only above 50 % novel.
import sys
import argparse
import gzip  # Added to support .gz input
from collections import defaultdict

def get_args():
    parser = argparse.ArgumentParser(
        description="Bin a sorted BED file and assign the feature with max overlap to each bin."
    )
    parser.add_argument(
        "-b", "--binsize", 
        type=int, 
        required=True, 
        help="Size of the bins in base pairs."
    )
    parser.add_argument(
        "-i", "--input", 
        default="-", 
        help="Input BED file. Use '-' for stdin (default). Supports .gz extensions."
    )
    parser.add_argument(
        "-o", "--output", 
        default=None, 
        help="Output BED file. Defaults to stdout."
    )
    parser.add_argument(
        "--specific", 
        action="store_true", 
        help="(DEPRECATED) Prioritize features ending in '_specific'. Use --hierarchy/--feature-set instead."
    )
    parser.add_argument(
        "--hierarchy",
        default=None,
        help="Path to hierarchy TSV file (columns: feature_set, child, parent). "
             "Used with --feature-set to identify leaf features."
    )
    parser.add_argument(
        "--feature-set",
        default=None,
        help="Feature set name to select rows from the hierarchy file."
    )
    return parser.parse_args()

def parse_leaf_set(hierarchy_path, feature_set):
    """
    Parse the hierarchy file and return the set of leaf features for the
    given feature_set. A leaf is any child that never appears as a parent.
    """
    children = set()
    parents = set()

    opener = gzip.open if hierarchy_path.endswith('.gz') else open
    with opener(hierarchy_path, 'rt') as fh:
        header = fh.readline()  # skip header
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3:
                continue
            fs, child, parent = parts[0], parts[1], parts[2]
            if fs != feature_set:
                continue
            children.add(child)
            parents.add(parent)

    leaves = children - parents
    if not leaves:
        print(
            f"WARNING: no leaf features found for feature_set '{feature_set}' "
            f"in {hierarchy_path}",
            file=sys.stderr
        )
    return leaves

class BedMerger:
    def __init__(self, out_stream):
        self.out_stream = out_stream
        self.last_chrom = None
        self.last_start = -1
        self.last_end = -1
        self.last_feature = None

    def add(self, chrom, start, end, feature):
        # Check if we can merge with the previous bin
        if (chrom == self.last_chrom and 
            start == self.last_end and 
            feature == self.last_feature):
            # Extend the end coordinate
            self.last_end = end
        else:
            # Flush the previous buffer if it exists
            self.flush_buffer()
            # Start a new buffer
            self.last_chrom = chrom
            self.last_start = start
            self.last_end = end
            self.last_feature = feature

    def flush_buffer(self):
        if self.last_chrom is not None:
            self.out_stream.write(f"{self.last_chrom}\t{self.last_start}\t{self.last_end}\t{self.last_feature}\n")
            self.last_chrom = None

def get_best_feature(counts, leaf_set, bin_size):
    """
    Pick the best feature for a bin.

    Novel only wins if it covers >50% of the bin. Otherwise,
    the best non-novel feature wins. This ensures that
    bins with fragmented labeled features aren't incorrectly called novel.

    When leaf_set is not None, leaf features are prioritized: if any leaf
    feature has overlap in the bin, only leaf features compete. Falls back
    to all features if no leaf feature is present.
    """
    DEPRIORITIZED = {'novel'}

    def _pick_winner(candidates):
        """Pick best feature from a dict of {feature: overlap}, applying novel threshold."""
        winner = max(candidates, key=lambda f: (candidates[f], f not in DEPRIORITIZED))

        if winner in DEPRIORITIZED:
            # Only keep novel if it's genuinely the majority
            if candidates[winner] > bin_size / 2:
                return winner
            # Otherwise fall back to best non-deprioritized feature
            non_depr = {f: v for f, v in candidates.items() if f not in DEPRIORITIZED}
            if non_depr:
                return max(non_depr, key=non_depr.get)
            # All features are novel — no choice
            return winner

        return winner

    if leaf_set is None:
        return _pick_winner(counts)

    # Try leaf features first
    leaves = {k: v for k, v in counts.items() if k in leaf_set}
    if leaves:
        return _pick_winner(leaves)

    # Fallback: all features
    return _pick_winner(counts)

def flush_bins(active_bins, current_chrom, limit_idx, bin_size, merger, max_end_coord, leaf_set):
    """
    Outputs and deletes bins from the dictionary that are strictly 
    before the limit_idx.
    """
    sorted_keys = sorted([k for k in active_bins.keys() if k < limit_idx])
    
    for bin_idx in sorted_keys:
        counts = active_bins[bin_idx]
        
        best_feature = get_best_feature(counts, leaf_set, bin_size)
        
        start = bin_idx * bin_size
        end = start + bin_size
        
        # Truncate the bin if it extends beyond the maximum coordinate seen so far.
        final_end = min(end, max_end_coord)
        
        if final_end > start:
            merger.add(current_chrom, start, final_end, best_feature)
        
        del active_bins[bin_idx]

def flush_all(active_bins, current_chrom, bin_size, merger, max_end_coord, leaf_set):
    """
    Flushes everything remaining in the buffer (used at end of chrom or file).
    """
    if not active_bins:
        return

    for bin_idx in sorted(active_bins.keys()):
        counts = active_bins[bin_idx]
        best_feature = get_best_feature(counts, leaf_set, bin_size)
        
        start = bin_idx * bin_size
        end = start + bin_size
        
        final_end = min(end, max_end_coord)
        
        if final_end > start:
            merger.add(current_chrom, start, final_end, best_feature)
    
    active_bins.clear()

def main():
    args = get_args()
    bin_size = args.binsize
    
    # Determine leaf set for prioritization
    if args.hierarchy and args.feature_set:
        leaf_set = parse_leaf_set(args.hierarchy, args.feature_set)
    elif args.specific:
        # Legacy mode: treat _specific suffix as leaf indicator
        leaf_set = None  # handled below via special flag
        _legacy_specific = True
    else:
        leaf_set = None
        _legacy_specific = False

    # For legacy --specific mode, we wrap leaf detection in a sentinel
    # so the rest of the code stays clean. We do a post-hoc approach:
    # set leaf_set to a special object that does suffix matching.
    if args.specific and not (args.hierarchy and args.feature_set):
        class SuffixSet:
            """A set-like object that matches any string ending in '_specific'."""
            def __contains__(self, item):
                return item.endswith("_specific")
        leaf_set = SuffixSet()
    
    # Handle Input Stream
    if args.input == '-':
        in_stream = sys.stdin
    elif args.input.endswith('.gz'):
        in_stream = gzip.open(args.input, 'rt')
    else:
        in_stream = open(args.input, 'r')

    # Handle Output Stream
    if args.output is None or args.output == '-':
        out_stream = sys.stdout
    else:
        out_stream = open(args.output, 'w')
    
    merger = BedMerger(out_stream)
    
    active_bins = defaultdict(lambda: defaultdict(int))
    
    current_chrom = None
    current_max_end = 0
    
    for line in in_stream:
        parts = line.rstrip().split('\t')
        
        if not parts: 
            continue
            
        chrom = parts[0]
        try:
            start = int(parts[1])
            end = int(parts[2])
            feature = parts[3]
        except (IndexError, ValueError):
            continue
            
        if chrom != current_chrom:
            if current_chrom is not None:
                flush_all(active_bins, current_chrom, bin_size, merger, current_max_end, leaf_set)
                merger.flush_buffer()
            current_chrom = chrom
            current_max_end = 0
            
        current_max_end = max(current_max_end, end)
        
        start_bin_idx = start // bin_size
        end_bin_idx = (end - 1) // bin_size
        
        if active_bins:
            flush_bins(active_bins, current_chrom, start_bin_idx, bin_size, merger, current_max_end, leaf_set)
        
        for b_idx in range(start_bin_idx, end_bin_idx + 1):
            bin_start_coord = b_idx * bin_size
            bin_end_coord = bin_start_coord + bin_size
            
            overlap_start = max(start, bin_start_coord)
            overlap_end = min(end, bin_end_coord)
            overlap_len = overlap_end - overlap_start
            
            if overlap_len > 0:
                active_bins[b_idx][feature] += overlap_len

    if current_chrom is not None and active_bins:
        flush_all(active_bins, current_chrom, bin_size, merger, current_max_end, leaf_set)
    merger.flush_buffer()

    if in_stream is not sys.stdin:
        in_stream.close()
    if out_stream is not sys.stdout:
        out_stream.close()

if __name__ == "__main__":
    main()
