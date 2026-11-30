# Vendored from barthel-lab/KaryoScope-archive, commit ea5c2fe (public), path
# workflow/scripts/pangenome_T2T_chromosome_centromere2.py (rule pangenome_T2T_chromosomes_centromere,
# workflow/rules/KaryoScope.smk). Author: Rhyker Ranallo-Benavidez. Unmodified below this header.
# Called through centromere/inputs/make_inputs.py, which supplies the snakemake object. The 2026-02-11
# commit (18dccc6) opens the 100 kb BEDs with open(), which fails on the gzipped inputs; ea5c2fe only
# adds gzip reading and gives the same 24 files.
#
import sys
from collections import defaultdict
import gzip

def open_bed(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')
# --- Script to visualize T2T contigs for each chromosome ---
# This script is designed to be called from a Snakemake rule.
# It performs the following steps:
# 1. Parses scaffold statistics to identify T2T contigs (assumed to start with "CM")
#    and maps each contig to its chromosome.
# 2. Loads centromeric regions from the *binsize1000000.centromeres.scaffolded.bed files.
# 3. Reads through the *binsize100000.featureIDs.binsize100000.scaffolded.bed files.
# 4. Finds all bins that are T2T AND overlap a centromere region.
# 5. For each contig, finds the min/max start coordinates of "true" centromere elements.
# 6. Writes out only the bins (from step 4) that fall within this min/max coordinate range.
#
# --- Snakemake Input Assumption ---
# This script assumes snakemake.input is ordered as follows:
# 1. [0 ... n-1]: The scaffold_stats.tsv files (n = len(samples))
# 2. [n ... 2n-1]: The *binsize100000.scaffolded.bed files
# 3. [2n ... 3n-1]: The *binsize1000000.centromeres.scaffolded.bed files
# ----------------------------------

# Get parameters from the Snakemake rule
samples = snakemake.params.samples
chromosomes = snakemake.params.chromosomes

# --- 1. Set up and open output files ---
# Create a dictionary to map each chromosome to an open file handle for writing.
# This avoids opening and closing files repeatedly.
chromosome_to_output = {}
print("Opening output files...")

# We assume that snakemake.output is in the same order as snakemake.params.chromosomes
if len(chromosomes) != len(snakemake.output):
    print(f"Error: Number of chromosomes ({len(chromosomes)}) does not match number of output files ({len(snakemake.output)})")
    sys.exit(1)

for chromosome, output_path in zip(chromosomes, snakemake.output):
    chromosome_to_output[chromosome] = open(output_path, "w")

# --- Helper Function (from scaffold_features.py) ---
def get_simple_region(feature_name):
    """Deduces the simple region (p_arm, q_arm, etc.) from a feature name."""
    name = feature_name.lower()
    if "p_arm" in name:
        return "p_arm"
    elif "q_arm" in name or "arm_multigroup1" in name:
        return "q_arm"
    elif "tel" in name:
        return "telomere"
    else:  # All other features are treated as centromeric
        return "centromere"

# --- 2. Identify T2T contigs and map them to chromosomes ---
# This dictionary will store which chromosome each T2T contig belongs to.
contig_to_chromosome = {}
print(f"Processing {len(samples)} samples to identify T2T contigs...")

# The first len(samples) files in snakemake.input are the scaffold_stats.tsv files
for i in range(len(samples)):
    stats_file = snakemake.input[i]
    with open(stats_file, "r") as input_file:
        for line in input_file:
            try:
                chr_hap_contig, _ = line.strip().split()
                chromosome, _, complex_contig = chr_hap_contig.split("_")
                _, _, contig = complex_contig.split("#")

                # If the contig is labeled as a T2T contig (prefixed with "CM")
                if contig.startswith("CM"):
                    contig_to_chromosome[contig] = chromosome
            except ValueError:
                # Skip any malformed lines in the input file
                continue

print(f"Identified {len(contig_to_chromosome)} unique T2T contigs.")

# --- 2.5. Load centromere regions ---
# This dictionary will store the aggregated (min_start, max_stop) for each
# complex_contig found in the centromere files.
centromere_coords = {}
print("Loading centromere regions...")

# The third set of len(samples) files are the centromere.bed files
for i in range(len(samples)):
    # Assumes input index [i + 2 * len(samples)]
    centromere_file = snakemake.input[i + 2 * len(samples)]
    with open_bed(centromere_file) as input_file:
        for line in input_file:
            if line.startswith("#"):
                continue
            try:
                # Expects: complex_contig, start, stop
                parts = line.strip().split()
                if len(parts) < 3:
                    continue
                complex_contig, start, stop = parts[0], int(parts[1]), int(parts[2])

                # Aggregate regions, finding the min start and max stop
                if complex_contig in centromere_coords:
                    current_min_start, current_max_stop = centromere_coords[complex_contig]
                    new_start = min(current_min_start, start)
                    new_stop = max(current_max_stop, stop)
                    centromere_coords[complex_contig] = (new_start, new_stop)
                else:
                    # This is the first time we're seeing this contig
                    centromere_coords[complex_contig] = (start, stop)
            except (ValueError, IndexError):
                # Skip any malformed lines
                continue

print(f"Loaded {len(centromere_coords)} aggregated centromeric regions.")

# --- 3. First Pass: Filter BED files and find centromere element boundaries ---
print("Filtering BED files (Pass 1) to find centromere boundaries...")

# This dict will store all candidate lines, grouped by complex_contig
# Value is a list of dicts: [{'line': str, 'start': int, 'is_cen_element': bool}]
candidate_lines_by_contig = defaultdict(list)

# The second set of len(samples) files are the featureIDs.bed files
for i in range(len(samples)):
    # Assumes input index [i + len(samples)]
    bed_file = snakemake.input[i + len(samples)]
    with open_bed(bed_file) as input_file:
        for line in input_file:
            try:
                # Parse the BED line
                parts = line.strip().split()
                if len(parts) < 4: # Need at least 4 columns for featureID
                    continue
                complex_contig = parts[0]
                line_start = int(parts[1])
                line_stop = int(parts[2])
                feature_name = parts[3] # Now directly the feature name, not ID

                # Extract the base contig name (e.g., "CM...")
                _, _, contig = complex_contig.split("#")

                # --- FILTER 1: Check if this contig is one of the T2T contigs ---
                if contig in contig_to_chromosome:

                    # --- FILTER 2: Check if this contig has a centromere AND overlaps ---
                    if complex_contig in centromere_coords:
                        cen_start, cen_stop = centromere_coords[complex_contig]

                        # Check for overlap: max(start1, start2) < min(stop1, stop2)
                        overlaps = max(line_start, cen_start) < min(line_stop, cen_stop)

                        if overlaps:
                            # Both filters passed! Store this line as a candidate.
                            simple_region = get_simple_region(feature_name)
                            is_cen_element = (simple_region == 'centromere')
                            seq_name = complex_contig.split("_")[2]
                            line = "\t".join([seq_name, str(line_start), str(line_stop), feature_name])+"\n"
                            
                            candidate_lines_by_contig[seq_name].append({
                                'line': line,
                                'start': line_start,
                                'is_cen_element': is_cen_element
                            })

            except (ValueError, IndexError):
                # Skip any malformed lines
                continue

print(f"Found candidate lines for {len(candidate_lines_by_contig)} contigs.")

# --- 3.5. Second Pass: Write out lines within centromere element boundaries ---
print("Writing filtered lines (Pass 2)...")

for seq_name, lines in sorted(candidate_lines_by_contig.items()):
    
    # Find all "true" centromere element lines for this contig
    cen_element_lines = [l for l in lines if l['is_cen_element']]
    
    # If there are no true centromere elements, we write nothing for this contig
    if not cen_element_lines:
        continue
        
    # Find the start coordinate of the first and last centromere element
    min_cen_start = min(l['start'] for l in cen_element_lines)
    max_cen_start = max(l['start'] for l in cen_element_lines)
    
    # Get the base contig and chromosome for writing
    try:
        _, _, contig = seq_name.split("#")
        chromosome = contig_to_chromosome[contig]
    except (ValueError, KeyError):
        continue # Should be impossible if it got this far, but good to check
        
    # Now, iterate through ALL candidate lines (not just cen_element_lines)
    # and write the ones that fall within the new boundaries
    if chromosome in chromosome_to_output:
        for line_data in lines:
            if min_cen_start <= line_data['start'] <= max_cen_start:
                chromosome_to_output[chromosome].write(line_data['line'])

# --- 4. Close all the output files ---
print("Closing all output files.")
for output_file in chromosome_to_output.values():
    output_file.close()

print("Script finished successfully.")
