import sys
import gzip
import argparse
import re

def get_file_handle(filepath):
    """
    Opens the file with gzip if it ends in .gz, otherwise standard open.
    """
    if filepath.endswith('.gz'):
        return gzip.open(filepath, 'rt') # 'rt' mode for reading text
    else:
        return open(filepath, 'r')

def find_n_regions(fasta_file):
    """
    Scans a fasta file for 'N' or 'n' characters and prints BED coordinates
    to stdout.
    """
    current_chrom = None
    global_pos = 0       # 0-based index relative to the start of the chromosome
    in_n_run = False     # State flag: are we currently inside a run of Ns?
    n_start_pos = 0      # Where did the current run of Ns start?
    
    try:
        with get_file_handle(fasta_file) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue # Skip empty lines

                if line.startswith(">"):
                    # --- NEW CHROMOSOME ENCOUNTERED ---
                    
                    # 1. Close any open N-run from the previous chromosome
                    if in_n_run:
                        # BED Format: chrom start end (0-based, half-open)
                        print(f"{current_chrom}\t{n_start_pos}\t{global_pos}")
                        in_n_run = False

                    # 2. Reset state for the new chromosome
                    # Parse chromosome name (take everything after '>' up to the first whitespace)
                    current_chrom = line[1:].split()[0]
                    global_pos = 0
                
                else:
                    # --- SEQUENCE DATA ---
                    
                    # We iterate character by character to ensure we handle N-runs
                    # that might span across line breaks (newlines).
                    # Note: For massive files, regex per line is faster, but character
                    # iteration is safer for cross-line merging without complex buffer logic.
                    
                    for char in line:
                        is_n = char == 'N' or char == 'n'
                        
                        if is_n:
                            if not in_n_run:
                                # Start of a new N run
                                in_n_run = True
                                n_start_pos = global_pos
                        else:
                            if in_n_run:
                                # End of an existing N run
                                print(f"{current_chrom}\t{n_start_pos}\t{global_pos}")
                                in_n_run = False
                        
                        # Advance position counter
                        global_pos += 1

            # --- END OF FILE ---
            # If the file ends while we are still inside an N-run, write it out.
            if in_n_run and current_chrom:
                print(f"{current_chrom}\t{n_start_pos}\t{global_pos}")

    except FileNotFoundError:
        sys.stderr.write(f"Error: File '{fasta_file}' not found.\n")
        sys.exit(1)
    except Exception as e:
        sys.stderr.write(f"Error processing file: {e}\n")
        sys.exit(1)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Extract coordinates of 'N' (unknown nucleotides) from a FASTA file into BED format."
    )
    parser.add_argument("fasta_file", help="Path to input FASTA file (can be .gz)")
    
    args = parser.parse_args()
    
    find_n_regions(args.fasta_file)
