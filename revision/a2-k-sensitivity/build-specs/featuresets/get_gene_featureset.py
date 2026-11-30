#!/usr/bin/env python3
"""
Classify every genomic position as exon, intron, or intergenic using a
GTF annotation file, producing a complete tiling of each chromosome.

Input:
  - A gzipped GTF file (e.g., NCBI RefSeq annotation for CHM13).
  - A samtools .fai index file for chromosome names and lengths.

Output:
  - A BED file where every base pair is covered by exactly one feature
    (exon, intron, or intergenic), with the classification hierarchy:
    exon > intron > intergenic (i.e., if a base overlaps any exon from
    any transcript, it is labelled 'exon').
  - A priority hierarchy file for use with HKS/KaryoScope.

Algorithm:
  A sweep-line approach is used. Exon and intron boundaries are
  collected from all transcripts, converted into start/end events,
  and swept left-to-right per chromosome. At each coordinate, active
  exon and intron counts determine the label. Adjacent regions with
  the same label are merged.

NOTE: The following choices are baked into this script and may need
editing for different use cases:

  1. chrM is written as a single 'exclude' region.

  2. A hard-coded mapping from NCBI accession numbers (NC_0609XX.1)
     to UCSC chromosome names (chr1-22, chrX, chrY, chrM) is used.
     This is specific to T2T-CHM13v2.0. Other assemblies will need
     a different mapping.

  3. Chromosome sort order assumes human naming conventions
     (chr1-22, chrX, chrY, chrM).

  4. GTF coordinates are 1-based inclusive; output BED coordinates
     are 0-based half-open.
"""

import sys
import gzip
import argparse
from collections import defaultdict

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


def parse_attributes(attribute_string):
    """
    Parses the 9th column of a GTF file into a dictionary.
    Example: 'gene_id "GENE1"; transcript_id "TRANSCRIPT1";'
          -> {'gene_id': 'GENE1', 'transcript_id': 'TRANSCRIPT1'}
    """
    attributes = {}
    for attribute in attribute_string.strip().split(';'):
        if not attribute:
            continue
        parts = attribute.strip().split(' ', 1)
        if len(parts) == 2:
            key, value = parts
            attributes[key] = value.strip('"')
    return attributes


def gtf_to_genome_regions_bed(gtf_file_path, fai_path, output_bed_path):
    """
    Processes a GTF file to classify every genomic position as exon, intron,
    or intergenic, based on all transcripts. The hierarchy for classification
    is: exon > intron > intergenic.
    """
    print("Starting analysis...", file=sys.stderr)

    # --- Chromosome Name Mapping (NCBI accessions -> UCSC names) ---
    # Specific to T2T-CHM13v2.0
    chrom_map = {
        'NC_060925.1': 'chr1',  'NC_060926.1': 'chr2',  'NC_060927.1': 'chr3',
        'NC_060928.1': 'chr4',  'NC_060929.1': 'chr5',  'NC_060930.1': 'chr6',
        'NC_060931.1': 'chr7',  'NC_060932.1': 'chr8',  'NC_060933.1': 'chr9',
        'NC_060934.1': 'chr10', 'NC_060935.1': 'chr11', 'NC_060936.1': 'chr12',
        'NC_060937.1': 'chr13', 'NC_060938.1': 'chr14', 'NC_060939.1': 'chr15',
        'NC_060940.1': 'chr16', 'NC_060941.1': 'chr17', 'NC_060942.1': 'chr18',
        'NC_060943.1': 'chr19', 'NC_060944.1': 'chr20', 'NC_060945.1': 'chr21',
        'NC_060946.1': 'chr22', 'NC_060947.1': 'chrX',  'NC_060948.1': 'chrY',
        'NC_012920.1': 'chrM'
    }

    # --- Step 1: Read chromosome sizes ---
    chrom_sizes = read_fai(fai_path)

    # --- Step 2: Parse GTF to collect exons and derive introns ---
    print("Pass 1 & 2: Parsing GTF, defining exon and intron boundaries...",
          file=sys.stderr)
    points_by_chrom = defaultdict(list)
    exons_by_transcript = defaultdict(list)
    chrom_by_transcript = {}

    with gzip.open(gtf_file_path, 'rt') as f_in:
        for line in f_in:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            if parts[2] == 'exon':
                attributes = parse_attributes(parts[8])
                transcript_id = attributes.get('transcript_id')
                if not transcript_id:
                    continue

                original_chrom = parts[0]
                chrom = chrom_map.get(original_chrom, original_chrom)

                start, end = int(parts[3]), int(parts[4])
                exons_by_transcript[transcript_id].append((start, end))
                if transcript_id not in chrom_by_transcript:
                    chrom_by_transcript[transcript_id] = chrom

    for transcript_id, exons in exons_by_transcript.items():
        chrom = chrom_by_transcript[transcript_id]
        if chrom not in chrom_sizes:
            continue

        for start, end in exons:
            points_by_chrom[chrom].append((start, 'exon_start'))
            points_by_chrom[chrom].append((end + 1, 'exon_end'))

        if len(exons) > 1:
            sorted_exons = sorted(exons)
            for i in range(len(sorted_exons) - 1):
                intron_start = sorted_exons[i][1] + 1
                intron_end = sorted_exons[i + 1][0] - 1
                if intron_start <= intron_end:
                    points_by_chrom[chrom].append((intron_start, 'intron_start'))
                    points_by_chrom[chrom].append((intron_end + 1, 'intron_end'))

    # --- Step 3: Group boundary points by coordinate ---
    print("Pass 3: Grouping boundary points by coordinate...", file=sys.stderr)
    points_grouped_by_chrom = defaultdict(lambda: defaultdict(list))
    for chrom, points in points_by_chrom.items():
        for coord, event_type in points:
            points_grouped_by_chrom[chrom][coord].append(event_type)

    # --- Step 4: Classify genomic regions using the sweep-line algorithm ---
    print("Pass 4: Classifying genomic regions...", file=sys.stderr)
    unmerged_regions = []
    sorted_chroms = sorted(chrom_sizes.keys(), key=natural_sort_key)

    for chrom in sorted_chroms:
        if chrom == 'chrM':
            unmerged_regions.append((chrom, 1, chrom_sizes[chrom], EXCLUDE_LABEL))
            continue

        points_grouped = points_grouped_by_chrom.get(chrom, {})
        if not points_grouped:
            unmerged_regions.append((chrom, 1, chrom_sizes[chrom], 'intergenic'))
            continue

        sorted_coords = sorted(points_grouped.keys())
        exon_count, intron_count = 0, 0
        last_coord = 1

        for coord in sorted_coords:
            if coord > last_coord:
                region_type = 'intergenic'
                if exon_count > 0:
                    region_type = 'exon'
                elif intron_count > 0:
                    region_type = 'intron'
                unmerged_regions.append((chrom, last_coord, coord - 1, region_type))

            for event_type in points_grouped[coord]:
                if 'exon_start' in event_type:
                    exon_count += 1
                elif 'exon_end' in event_type:
                    exon_count -= 1
                elif 'intron_start' in event_type:
                    intron_count += 1
                elif 'intron_end' in event_type:
                    intron_count -= 1

            last_coord = coord

        if last_coord <= chrom_sizes[chrom]:
            unmerged_regions.append((chrom, last_coord, chrom_sizes[chrom], 'intergenic'))

    # --- Step 5: Merge adjacent regions and write to BED ---
    print(f"Pass 5: Merging adjacent regions and writing to {output_bed_path}...",
          file=sys.stderr)
    with open(output_bed_path, 'w') as f_out:
        if not unmerged_regions:
            return

        current_chrom, current_start, current_end, current_type = unmerged_regions[0]
        for i in range(1, len(unmerged_regions)):
            next_chrom, next_start, next_end, next_type = unmerged_regions[i]
            if (next_chrom == current_chrom and
                    next_type == current_type and
                    next_start == current_end + 1):
                current_end = next_end
            else:
                # BED: start is 0-based, end is exclusive
                f_out.write(f"{current_chrom}\t{current_start - 1}\t{current_end}\t{current_type}\n")
                current_chrom, current_start, current_end, current_type = (
                    next_chrom, next_start, next_end, next_type
                )
        f_out.write(f"{current_chrom}\t{current_start - 1}\t{current_end}\t{current_type}\n")

    print("Processing complete.", file=sys.stderr)


def write_priority_file(output_path):
    """
    Writes the priority hierarchy file for the gene feature set.

    Hierarchy:
      categorized
      ├── exon (priority 1)
      ├── intron (priority 2)
      └── intergenic (priority 3)
    """
    print(f"Writing priority hierarchy to {output_path}...", file=sys.stderr)
    with open(output_path, "w") as f:
        f.write("exon\t1\tcategorized\n")
        f.write("intron\t2\tcategorized\n")
        f.write("intergenic\t3\tcategorized\n")


def main():
    parser = argparse.ArgumentParser(
        description="Classify genomic positions as exon, intron, or intergenic "
                    "from a GTF file."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input gzipped GTF file (e.g., NCBI RefSeq annotation)."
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

    gtf_to_genome_regions_bed(args.input, args.lengths, args.output)
    write_priority_file(args.priority)


if __name__ == "__main__":
    main()
