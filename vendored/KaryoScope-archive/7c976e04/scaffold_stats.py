# Vendored from the KaryoScope-archive pipeline, commit 7c976e04 (public in
# barthel-lab/KaryoScope-museum), path workflow/scripts/scaffold_stats.py.
# Author: Rhyker Ranallo-Benavidez. Unmodified below this header.
# Fig. 1c: chromosome assignment and orientation of the HG002 contigs (hg002/README.md).
import argparse
import re
import sys
from collections import defaultdict
import itertools
import os
import math

def parse_args():
    parser = argparse.ArgumentParser(description="Assembly scaffold stats CLI")
    parser.add_argument("--chromosome_bed", nargs='+', required=True, help="List of BED files with chromosome features (one per haplotype)")
    parser.add_argument("--region_bed", nargs='+', required=True, help="List of BED files with region features (one per haplotype)")
    parser.add_argument("--telo", nargs='+', required=True, help="List of telomere files from seqtk telo (one per haplotype)")
    parser.add_argument("--priority", required=False, help="Path to priority definition file (used to define acrocentric chromosomes)")
    parser.add_argument("--output", required=True, help="Output path for stats")
    parser.add_argument("--min_scaffold_length", type=int, default=5000000, help="Minimum scaffold length")
    parser.add_argument("--verbose", action="store_true", help="Enable verbose debug output for scaffolding logic")
    return parser.parse_args()

def get_hap_from_filename(filename, index):
    """Extracts haplotype from filename using regex, or falls back to index."""
    match = re.search(r'\.(hap\d+|unassigned)\.', os.path.basename(filename))
    if match:
        return match.group(1)
    
    # Fallback logic
    fallback_hap = f"hap{index + 1}"
    print(f"Warning: Could not infer haplotype from filename '{filename}'. Falling back to '{fallback_hap}'.", file=sys.stderr)
    return fallback_hap

def get_simple_region(feature_name):
    """Deduces the simple region (p_arm, q_arm, etc.) from a feature name."""
    name = feature_name.lower()
    if "p_arm" in name:
        return "p_arm"
    elif "q_arm" in name:
        return "q_arm"
    elif name == "arm":
        return "arm"  # ambiguous internal node — don't count as p or q
    elif "tel" in name:
        return "telomere"
    elif name == "novel":
        return "novel"
    else:  # All other features are treated as centromeric
        return "centromere"

import gzip

def load_bed_features(bed_files):
    """
    Loads features from a list of BED files.
    Assumes input files are already sorted and merged.
    Returns a dict: scaffold -> list of (start, stop, feature_name)
    """
    scaffold_features = defaultdict(list)
    scaffold_lengths = defaultdict(int)
    
    for i, bed_file in enumerate(bed_files):
        filename_hap = get_hap_from_filename(bed_file, i)
        
        # Handle gzip
        if bed_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        with open_func(bed_file, mode) as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) < 4: continue
                scaffold = parts[0]
                start = int(parts[1])
                stop = int(parts[2])
                feature_name = parts[3]
                
                # Check for haplotype in 5th column
                if len(parts) >= 5:
                    hap = parts[4]
                else:
                    hap = filename_hap
                
                hap_scaffold = f"{hap}_{scaffold}"
                scaffold_features[hap_scaffold].append((start, stop, feature_name))
                scaffold_lengths[hap_scaffold] = max(scaffold_lengths[hap_scaffold], stop)
                
    return scaffold_features, scaffold_lengths

def is_leaf_chromosome(feature_name):
    """
    Returns True if the feature is a leaf-level chromosome name (e.g. chr1, chrX).
    Internal nodes like 'metacentric', 'autosome', 'sex', etc. do not start with 'chr'.
    """
    return feature_name.startswith("chr")

def main():
    args = parse_args()

    # 1. Load Priority (Acrocentric check)
    ACROS = set()
    if args.priority:
        with open(args.priority, "r") as priority_file:
            priority_file.readline() # header
            for line in priority_file:
                parts = line.strip().split()
                if len(parts) >= 4:
                    partition, child, priority, parent = parts[:4]
                    if partition == "chromosome" and parent == "acrocentric":
                        ACROS.add(child)
    else:
        # Default to human acrocentric chromosomes
        print("Warning: No priority file provided. Assuming human acrocentric chromosomes (chr13, chr14, chr15, chr21, chr22).", file=sys.stderr)
        ACROS = {"chr13", "chr14", "chr15", "chr21", "chr22"}

    # 2. Load Telo Files
    tels_at_start, tels_at_stop = set(), set()
    for i, telo_file in enumerate(args.telo):
        hap = get_hap_from_filename(telo_file, i)
        with open(telo_file, 'r') as f:
            for line in f:
                parts = line.strip().split()
                if not parts: continue
                scaffold, start = parts[0], int(parts[1])
                hap_scaffold = f"{hap}_{scaffold}"
                if start == 0:
                    tels_at_start.add(hap_scaffold)
                else:
                    tels_at_stop.add(hap_scaffold)

    # 3. Load Chromosome Features (already merged adjacent identical features)
    chrom_binned, chrom_lengths = load_bed_features(args.chromosome_bed)

    # 4. Load Region Features (already merged adjacent identical features)
    region_binned, region_lengths = load_bed_features(args.region_bed)

    # Merge lengths (take max if they differ, though they should be same scaffold)
    scaffold_to_length = chrom_lengths.copy()
    for s, l in region_lengths.items():
        scaffold_to_length[s] = max(scaffold_to_length.get(s, 0), l)

    # Determine scaffolds to keep
    scaffolds_to_keep = {scaf for scaf, length in scaffold_to_length.items() 
                         if length >= args.min_scaffold_length or scaf in tels_at_start or scaf in tels_at_stop}

    # Infer Main Chromosome and Haplotypes
    scaffold_to_main_chromosome = {}
    HAPLOTYPES = set()

    for hap_scaffold in scaffolds_to_keep:
        hap, _ = hap_scaffold.split('_', 1)
        HAPLOTYPES.add(hap)
        
        # Infer main chromosome from binned data (majority of bins weighted by length)
        # Only consider leaf chromosome features (those starting with "chr")
        counts = defaultdict(int)
        for start, stop, chrom in chrom_binned.get(hap_scaffold, []):
            if is_leaf_chromosome(chrom):
              counts[chrom] += (stop - start) # Weight by length
        
        if counts:
            main_chrom = max(counts, key=counts.get)
            scaffold_to_main_chromosome[hap_scaffold] = main_chrom

    # Group scaffolds
    hap_chrom_to_scaffolds = defaultdict(lambda: defaultdict(list))
    for hap_scaffold in scaffolds_to_keep:
        chromosome = scaffold_to_main_chromosome.get(hap_scaffold)
        if not chromosome: continue
        hap, _ = hap_scaffold.split('_', 1)
        hap_chrom_to_scaffolds[hap][chromosome].append(hap_scaffold)

    # --- Core Logic Functions ---

    def find_largest_contiguous_region(hap_scaffold):
        main_chromosome = scaffold_to_main_chromosome.get(hap_scaffold)
        # Use binned chromosome data for contiguity check
        all_features = chrom_binned.get(hap_scaffold, [])
        
        if not main_chromosome or not all_features:
            return all_features, 0, scaffold_to_length.get(hap_scaffold, 0)

        max_len = 0
        best_block_features = []
        best_block_start, best_block_end = 0, 0

        current_len = 0
        current_block_features = []
        current_block_start = -1
        last_pos = -1

        for start, stop, feature_name in all_features:
            is_contiguous = (start == last_pos) or (last_pos == -1)

            # A feature is compatible with the contiguous block if it is:
            # - the main chromosome itself
            # - an internal node (not a leaf chromosome, i.e. doesn't start with "chr")
            # - novel or categorized (root/unknown)
            is_compatible = (
                feature_name == main_chromosome or
                not is_leaf_chromosome(feature_name) or
                feature_name == "novel" or
                feature_name == "categorized"
            )

            if is_compatible and is_contiguous:
                if not current_block_features:
                    current_block_start = start
                current_block_features.append((start, stop, feature_name))
                current_len += (stop - start)
            else:
                if current_len > max_len:
                    max_len = current_len
                    best_block_features = current_block_features
                    best_block_start = current_block_start
                    best_block_end = last_pos
                
                if is_compatible:
                    current_block_features = [(start, stop, feature_name)]
                    current_len = stop - start
                    current_block_start = start
                else:
                    current_block_features = []
                    current_len = 0
                    current_block_start = -1
            last_pos = stop

        if current_len > max_len:
            max_len = current_len
            best_block_features = current_block_features
            best_block_start = current_block_start
            best_block_end = last_pos

        if not best_block_features:
             return all_features, 0, scaffold_to_length.get(hap_scaffold, 0)
             
        return best_block_features, best_block_start, best_block_end

    def get_region_content(hap_scaffold):
        totals = defaultdict(int)
        # Use region binned data, but restricted to the largest contiguous chromosome block
        _, region_start, region_end = find_largest_contiguous_region(hap_scaffold)
        
        for start, stop, feature_name in region_binned.get(hap_scaffold, []):
            overlap_start = max(start, region_start)
            overlap_end = min(stop, region_end)
            if overlap_end > overlap_start:
                simple_region = get_simple_region(feature_name)
                totals[simple_region] += (overlap_end - overlap_start)
                
        return totals["p_arm"], totals["centromere"], totals["q_arm"]

    def calculate_scaffold_half_region_feature_totals(hap_scaffold):
        half_totals = {"p_arm": [0, 0], "q_arm": [0, 0], "centromere": [0, 0], "telomere": [0, 0], "novel": [0, 0]}
        _, region_start, region_end = find_largest_contiguous_region(hap_scaffold)
        breakpoint = region_start + (region_end - region_start) / 2
        
        for start, stop, feature_name in region_binned.get(hap_scaffold, []):
            overlap_start = max(start, region_start)
            overlap_end = min(stop, region_end)
            
            if overlap_end > overlap_start:
                simple_region = get_simple_region(feature_name)
                
                first_half_len = max(min(breakpoint, overlap_end) - overlap_start, 0)
                second_half_len = max(overlap_end - max(breakpoint, overlap_start), 0)
                
                half_totals[simple_region][0] += first_half_len
                half_totals[simple_region][1] += second_half_len
                
        return half_totals
        
    def get_scaffold_simple_region_majority(hap_scaffold):
        """Determine the majority simple region for the whole scaffold (or contiguous part)."""
        counts = defaultdict(int)
        _, region_start, region_end = find_largest_contiguous_region(hap_scaffold)
        
        for start, stop, feature_name in region_binned.get(hap_scaffold, []):
             overlap_start = max(start, region_start)
             overlap_end = min(stop, region_end)
             if overlap_end > overlap_start:
                 counts[get_simple_region(feature_name)] += (overlap_end - overlap_start)
        
        if counts:
            return max(counts, key=counts.get)
        return ""

    def calculate_need_to_flip(hap_scaffold, region_half_totals):
        chromosome = scaffold_to_main_chromosome.get(hap_scaffold, "")
        is_acrocentric = chromosome in ACROS
        simple_region = get_scaffold_simple_region_majority(hap_scaffold)
        
        # Get global telomere status
        has_start_tel_global = hap_scaffold in tels_at_start
        has_stop_tel_global = hap_scaffold in tels_at_stop
        
        # Determine contiguous region bounds for "continuous" logic
        _, region_start, region_end = find_largest_contiguous_region(hap_scaffold)
        scaffold_len = scaffold_to_length.get(hap_scaffold, 0)
        
        # New Logic: continuous_region flags are only true if they have the global telomere 
        # AND the region starts at 0 or ends at the scaffold length
        continuous_region_has_start_tel = has_start_tel_global and (region_start == 0)
        continuous_region_has_stop_tel = has_stop_tel_global and (region_end == scaffold_len)

        p_total, cen_total, q_total = sum(region_half_totals["p_arm"]), sum(region_half_totals["centromere"]), sum(region_half_totals["q_arm"])
        first_half_p, second_half_p = region_half_totals["p_arm"]
        first_half_q, second_half_q = region_half_totals["q_arm"]
        first_half_cen, second_half_cen = region_half_totals["centromere"]
        
        is_p_like = (p_total >= 1000000) or (simple_region == "p_arm")
        is_q_like = (q_total >= 1000000) or (simple_region == "q_arm")
        is_c_like = (cen_total >= 1000000) or (simple_region == "centromere")
        
        is_p_or_c_not_q_like = (is_p_like or is_c_like) and (not is_q_like)
        is_q_not_c_not_p_like = is_q_like and (not is_c_like) and (not is_p_like)
        is_q_and_c_not_p_like = is_q_like and is_c_like and (not is_p_like)
        is_p_and_q_like = is_p_like and is_q_like
        is_pure_telomere = (not is_p_like) and (not is_q_like) and (not is_c_like)

        # --- Debug Logging ---
        if args.verbose:
            print(f"[DEBUG] Scaffold: {hap_scaffold}", file=sys.stderr)
            print(f"  Totals: P={p_total} C={cen_total} Q={q_total}", file=sys.stderr)
            print(f"  Halves: P=({first_half_p}, {second_half_p}) Q=({first_half_q}, {second_half_q})", file=sys.stderr)
            print(f"  Flags (Global): StartTel={has_start_tel_global} StopTel={has_stop_tel_global}", file=sys.stderr)
            print(f"  Flags (Contiguous): StartTel={continuous_region_has_start_tel} StopTel={continuous_region_has_stop_tel} (Region: {region_start}-{region_end}, Len: {scaffold_len})", file=sys.stderr)
            print(f"  Acro={is_acrocentric}", file=sys.stderr)
            print(f"  Classification: p_like={is_p_like} q_like={is_q_like} c_like={is_c_like}", file=sys.stderr)

        if continuous_region_has_start_tel and continuous_region_has_stop_tel:
            # Compare positional centroids of P and Q features.
            # If both arms are present, flip only when p centroid is after q centroid
            # (i.e. the arms are reversed). This is more robust than the half-based
            # check for chromosomes with large heterochromatic blocks (e.g. chrY).
            p_weighted_pos = 0
            q_weighted_pos = 0
            _, cr_start, cr_end = find_largest_contiguous_region(hap_scaffold)
            for start, stop, feature_name in region_binned.get(hap_scaffold, []):
                overlap_start = max(start, cr_start)
                overlap_end = min(stop, cr_end)
                if overlap_end <= overlap_start:
                    continue
                midpoint = (overlap_start + overlap_end) / 2
                length = overlap_end - overlap_start
                sr = get_simple_region(feature_name)
                if sr == "p_arm":
                    p_weighted_pos += midpoint * length
                elif sr == "q_arm":
                    q_weighted_pos += midpoint * length
            
            if p_total > 0: p_weighted_pos /= p_total
            if q_total > 0: q_weighted_pos /= q_total
            
            if p_total > 0 and q_total > 0:
                if p_weighted_pos > q_weighted_pos:
                    if args.verbose: print(f"  Decision: FLIP (Contiguous Start+Stop Tels, P centroid {p_weighted_pos:.0f} > Q centroid {q_weighted_pos:.0f})", file=sys.stderr)
                    return True
            elif first_half_q > second_half_q:
                # Fallback if only one arm type present
                if args.verbose: print("  Decision: FLIP (Contiguous Start+Stop Tels, single arm fallback, 1st half Q > 2nd half Q)", file=sys.stderr)
                return True
        elif continuous_region_has_start_tel or continuous_region_has_stop_tel:
            if is_pure_telomere and is_acrocentric and continuous_region_has_stop_tel:
                if args.verbose: print("  Decision: FLIP (Pure Tel + Acrocentric + Contiguous Stop Tel)", file=sys.stderr)
                return True
            elif is_p_or_c_not_q_like and continuous_region_has_stop_tel:
                if args.verbose: print("  Decision: FLIP (P/C-like (not Q) + Contiguous Stop Tel)", file=sys.stderr)
                return True
            elif is_q_not_c_not_p_like and continuous_region_has_start_tel:
                if args.verbose: print("  Decision: FLIP (Q-like (not P/C) + Contiguous Start Tel)", file=sys.stderr)
                return True
            elif is_q_and_c_not_p_like and (first_half_q > second_half_q):
                if args.verbose: print("  Decision: FLIP (Q+C-like (not P) + 1st half Q > 2nd half Q)", file=sys.stderr)
                return True
            elif is_p_and_q_like:
                p_score = first_half_p - second_half_p
                q_score = second_half_q - first_half_q
                if (p_score + q_score) < 0:
                    if args.verbose: print(f"  Decision: FLIP (P+Q-like, Combined Score {p_score+q_score} < 0)", file=sys.stderr)
                    return True
        else:
            # Use combined score logic to weigh P and Q evidence for standard orientation
            p_score = first_half_p - second_half_p
            q_score = second_half_q - first_half_q
            combined_score = p_score + q_score
            if combined_score < 0:
                if args.verbose: print("  Decision: FLIP (Standard Orientation: Combined Score {combined_score} < 0 [P_score={p_score}, Q_score={q_score}])", file=sys.stderr)
                return True
        
        if args.verbose: print("  Decision: NO FLIP", file=sys.stderr)
        return False

    def orient_scaffold(hap_scaffold):
        if args.verbose:
            _, r_start, r_end = find_largest_contiguous_region(hap_scaffold)
            print(f"[DEBUG] {hap_scaffold} Largest Contiguous Region used: {r_start}-{r_end}", file=sys.stderr)

        region_half_totals = calculate_scaffold_half_region_feature_totals(hap_scaffold)
        need_to_flip = calculate_need_to_flip(hap_scaffold, region_half_totals)
        
        data = region_binned.get(hap_scaffold, [])
        if need_to_flip:
            if not (hap_scaffold in tels_at_start and hap_scaffold in tels_at_stop):
                if hap_scaffold in tels_at_start: tels_at_start.remove(hap_scaffold); tels_at_stop.add(hap_scaffold)
                elif hap_scaffold in tels_at_stop: tels_at_stop.remove(hap_scaffold); tels_at_start.add(hap_scaffold)
            
            # Flip the binned data
            scaffold_length = scaffold_to_length[hap_scaffold]
            flipped_data = []
            for start, stop, feature_name in reversed(data):
                flipped_start, flipped_stop = scaffold_length - stop, scaffold_length - start
                flipped_data.append((flipped_start, flipped_stop, feature_name))
            data = flipped_data
            
        return data, need_to_flip

    def order_scaffolds(hap_scaffolds, oriented_cache):
        scaffold_tuples = []
        for hap_scaffold in hap_scaffolds:
            # get_region_content already restricts sums to the contiguous region
            p_total, cen_total, q_total = get_region_content(hap_scaffold)
            
            _, was_flipped = oriented_cache[hap_scaffold]
            _, region_start, region_end = find_largest_contiguous_region(hap_scaffold)
            scaffold_len = scaffold_to_length[hap_scaffold]
            
            # Determine effective start/stop telomeres based on contiguous region
            # We must map the oriented telomeres back to the original coordinates 
            # to check if the contiguous region touches them.
            
            has_start_tel = False
            # tels_at_start is the UPDATED (oriented) set
            if hap_scaffold in tels_at_start:
                if was_flipped:
                    # Oriented start corresponds to original end
                    if region_end == scaffold_len: has_start_tel = True
                else:
                    # Oriented start corresponds to original start
                    if region_start == 0: has_start_tel = True

            has_stop_tel = False
            # tels_at_stop is the UPDATED (oriented) set
            if hap_scaffold in tels_at_stop:
                if was_flipped:
                    # Oriented stop corresponds to original start
                    if region_start == 0: has_stop_tel = True
                else:
                    # Oriented stop corresponds to original end
                    if region_end == scaffold_len: has_stop_tel = True

            if args.verbose:
                 print(f"[DEBUG SORT] {hap_scaffold}: StartTel={has_start_tel} StopTel={has_stop_tel} P={p_total} C={cen_total} Q={q_total}", file=sys.stderr)

            category_index = -1
            if has_start_tel: category_index = 0
            elif has_stop_tel: category_index = 7
            else:
                if p_total > q_total:
                    if cen_total == 0: category_index = 1
                    else: category_index = 2
                elif p_total < q_total:
                    if cen_total == 0: category_index = 6
                    else:
                        if p_total > 0: category_index = 4
                        else: category_index = 5
                else: category_index = 3
            scaffold_tuples.append((category_index, scaffold_to_length[hap_scaffold], hap_scaffold))
        
        scaffold_tuples.sort(key=lambda x: (x[0], -x[1]))
        return [scaffold for _, _, scaffold in scaffold_tuples]

    def chromosome_sort_key(chrom):
        suffix = chrom.removeprefix("chr")
        if suffix.isdigit():
            return (0, int(suffix))
        return (1, suffix)

    # Infer CHROMOSOMES from loaded data — only leaf chromosome features
    CHROMOSOMES = sorted(
        list({f_name for features in chrom_binned.values() for _, _, f_name in features if is_leaf_chromosome(f_name)}),
        key=chromosome_sort_key
    )

    # --- Output Writing ---
    with open(args.output, "w") as output_stats_file:
        
        for chromosome in CHROMOSOMES:
            for hap in sorted(list(HAPLOTYPES), key=lambda hap_string: (1, 0) if hap_string == 'unassigned' else (0, int(hap_string[3:]))):
                scaffolds_to_process = [s for s in hap_chrom_to_scaffolds[hap].get(chromosome, []) if s in scaffolds_to_keep]
                
                oriented_data_cache = {}
                for hap_scaffold in scaffolds_to_process:
                    data, was_flipped = orient_scaffold(hap_scaffold)
                    oriented_data_cache[hap_scaffold] = (data, was_flipped)

                # Pass cache to order_scaffolds
                ordered_scaffolds = order_scaffolds(scaffolds_to_process, oriented_data_cache)
                
                for hap_scaffold in ordered_scaffolds:
                    data, was_flipped = oriented_data_cache[hap_scaffold]
                    _, original_scaffold_name = hap_scaffold.split('_', 1)
                    
                    full_scaffold_name = f"{chromosome}_{hap}_{original_scaffold_name}"
                    if was_flipped: full_scaffold_name += "_rc"
                    
                    stats = ""
                    if hap_scaffold in tels_at_start: stats += "T"
                    
                    for start, stop, feature_name in data:
                        simple_region = get_simple_region(feature_name)
                        if simple_region == "p_arm": stats += "P"
                        elif simple_region == "centromere": stats += "C"
                        elif simple_region == "q_arm": stats += "Q"
                    
                    if stats == "" or stats == "T": stats += "-"
                    if hap_scaffold in tels_at_stop: stats += "T"
                    stats = ''.join(char for char, _ in itertools.groupby(stats))
                    output_stats_file.write(f"{full_scaffold_name}\t{stats}\n")

if __name__ == "__main__":
    main()
