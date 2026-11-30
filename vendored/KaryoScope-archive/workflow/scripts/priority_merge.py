#!/usr/bin/env python3
"""
Flatten overlapping BED regions using a label priority system.

Given a sorted BED file with labels in the 4th column, this script
resolves overlapping regions by assigning the highest-priority label
(as defined by --order) to each base pair. Adjacent regions with the
same label are merged, optionally allowing small gaps (--max-gap).

Input BED must be sorted by chromosome and position (e.g., via
`bedtools sort -g genome.fai`).
"""

import sys
import argparse
from collections import defaultdict
import heapq


def get_most_important_label(labels, importance_order):
    """
    Finds the most important label from a set of labels based on a predefined order.
    """
    for important_label in importance_order:
        if important_label in labels:
            return important_label
    # Fallback to the first label alphabetically if no important one is found
    return sorted(list(labels))[0] if labels else ''


class BedProcessor:
    """
    A class to process a sorted BED file line-by-line, flattening overlapping
    regions and assigning the most important label to each resulting region.
    """
    def __init__(self, importance_order, output_important_path, max_gap=0):
        self.importance_order = importance_order
        self.output_important = open(output_important_path, 'w')
        self.max_gap = max_gap

        # State for current chromosome processing
        self.current_chrom = None
        self.active_intervals = []  # A min-heap of (end_pos, label)
        self.last_pos = 0
        self.pending_output = []  # Buffer for important labels to merge adjacent regions

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.output_important.close()

    def _flush_chromosome(self):
        """Processes any remaining intervals when switching chromosomes or at the end of the file."""
        if self.current_chrom is not None:
            # A large number is used to ensure all heap events are processed.
            self._process_position_events(float('inf'))

        self._flush_output()

        # Reset state for the next chromosome
        self.active_intervals = []
        self.last_pos = 0
        self.pending_output = []

    def _process_position_events(self, next_break_point):
        """
        Processes all interval ends that occur before the next_break_point.
        """
        while self.active_intervals and self.active_intervals[0][0] <= next_break_point:
            event_pos = self.active_intervals[0][0]

            # Process the segment from our last stop to this new event
            if event_pos > self.last_pos:
                active_labels = {label for end, label in self.active_intervals if end > self.last_pos}

                if active_labels:
                    important_label = get_most_important_label(active_labels, self.importance_order)
                    self.pending_output.append((self.last_pos, event_pos, important_label))

            self.last_pos = event_pos

            # Remove all intervals that end at the current event_pos
            while self.active_intervals and self.active_intervals[0][0] == event_pos:
                heapq.heappop(self.active_intervals)

        # Process the final gap up to the break point
        if next_break_point > self.last_pos:
            active_labels = {label for end, label in self.active_intervals if end > self.last_pos}

            if active_labels:
                important_label = get_most_important_label(active_labels, self.importance_order)
                self.pending_output.append((self.last_pos, next_break_point, important_label))

        self.last_pos = next_break_point

    def _flush_output(self):
        """Merges adjacent regions with the same label and writes them to the output file."""
        if not self.pending_output:
            return

        # The pending_output should already be sorted by start position
        current_start, current_end, current_label = self.pending_output[0]

        for start, end, label in self.pending_output[1:]:
            gap = start - current_end

            # Merge if the label is the same AND the gap is within the tolerance
            if label == current_label and gap <= self.max_gap:
                current_end = max(current_end, end)
            else:
                # Write the completed region and start a new one
                self.output_important.write(f"{self.current_chrom}\t{current_start}\t{current_end}\t{current_label}\n")
                current_start, current_end, current_label = start, end, label

        # Write the very last region
        self.output_important.write(f"{self.current_chrom}\t{current_start}\t{current_end}\t{current_label}\n")

    def process_line(self, line):
        """Processes a single line from the input BED file."""
        line = line.strip()
        if not line or line.startswith('#'):
            return

        try:
            parts = line.split('\t')
            chrom, start, end, label = parts[0], int(parts[1]), int(parts[2]), parts[3]
        except (ValueError, IndexError):
            print(f"Warning: Skipping malformed line: {line}", file=sys.stderr)
            return

        if chrom != self.current_chrom:
            if self.current_chrom is not None:
                self._flush_chromosome()
            self.current_chrom = chrom
            self.last_pos = 0

        # Process all segments up to the start of this new interval
        self._process_position_events(start)

        # Add the new interval to the active set (min-heap)
        heapq.heappush(self.active_intervals, (end, label))


def flatten_bed_regions_streaming(input_file, output_file_important, importance_order, max_gap=0):
    """
    Streams through a sorted BED file and produces a flattened output with the most important label for each region.
    """
    try:
        with BedProcessor(importance_order, output_file_important, max_gap) as processor:
            with open(input_file, 'r') as f:
                for line in f:
                    processor.process_line(line)

                # After the last line, flush the final chromosome's data
                processor._flush_chromosome()

        print(f"Processing complete. Output saved to '{output_file_important}'")

    except FileNotFoundError:
        print(f"Error: The file '{input_file}' was not found.", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred: {e}", file=sys.stderr)
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description="Flatten overlapping BED regions using a label priority system."
    )
    parser.add_argument(
        "--input", required=True,
        help="Input sorted BED file with labels in the 4th column."
    )
    parser.add_argument(
        "--order", required=True,
        help="Comma-separated label priority order (highest priority first). "
             "E.g.: rRNA,scRNA,snRNA,srpRNA,tRNA,Satellite,RC,Retroposon,DNA,LTR,SINE,LINE,Simple_repeat,Low_complexity,Unknown"
    )
    parser.add_argument(
        "--output", required=True,
        help="Output flattened BED file."
    )
    parser.add_argument(
        "--max-gap", type=int, default=0,
        help="Maximum gap (bp) between adjacent same-label regions to merge (default: 0)."
    )
    args = parser.parse_args()

    importance_order = [label.strip() for label in args.order.split(",")]

    flatten_bed_regions_streaming(
        args.input,
        args.output,
        importance_order,
        args.max_gap
    )


if __name__ == "__main__":
    main()
