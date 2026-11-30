#!/usr/bin/env Rscript
# Extract TTAGGG-containing simple repeats from a RepeatMasker BED file.
#
# Input:
#   A RepeatMasker BED file (e.g., the T2T CHM13 v2.0 RepeatMasker
#   4.1.2p1 annotation). Column 4 contains the repeat name (e.g.,
#   "(TTAGGG)n") and column 7 contains the repeat class (e.g.,
#   "Simple_repeat").
#
# Output:
#   A 3-column BED file (chrom, start, end) of Simple_repeat entries
#   whose name contains any rotation of the TTAGGG hexamer or its
#   reverse complement CCCTAA. Duplicates are removed and entries are
#   sorted by chromosome and position.
#
# NOTE:
#   1. Only "Simple_repeat" entries (column 7) are considered.
#   2. Chromosome sort order assumes human naming conventions
#      (chr1-22, chrX, chrY, chrM).
#   3. The output includes interstitial and telomeric TTAGGG repeats;
#      downstream filtering (e.g., bedtools intersect -v with the
#      telomere BED) is needed to isolate ITS regions.
#
# Usage:
#   Rscript TTAGGG_repeatmasker.R <input_repeatmasker.bed> <output.bed>

library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript TTAGGG_repeatmasker.R <input_repeatmasker.bed> <output.bed>")
}

input_file <- args[1]
output_file <- args[2]

repMsk <- read.delim(input_file, header = FALSE)
repMsk <- subset(repMsk, repMsk$V7 == "Simple_repeat")

telo_seq <- c("TTAGGG", "GTTAGG", "GGTTAG", "GGGTTA", "AGGGTT", "TAGGGT",
              "CCCTAA", "ACCCTA", "AACCCT", "TAACCC", "CTAACC", "CCTAAC")

hit_ls <- list()
for (nb in seq_along(telo_seq)) {
  hit_index <- grepl(telo_seq[nb], repMsk$V4)
  hit_ls[[nb]] <- repMsk[hit_index, ]
}

repMsk_telo <- do.call(rbind, hit_ls)
chrOrder <- paste0("chr", c(1:22, "X", "Y", "M"))
repMsk_telo$V1 <- factor(repMsk_telo$V1, chrOrder, ordered = TRUE)
repMsk_telo <- arrange(repMsk_telo, V1, V2, V3)
repMsk_telo <- repMsk_telo[!(duplicated(repMsk_telo[1:3])), ]

write.table(repMsk_telo[1:3], output_file,
            col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")

cat(sprintf("Wrote %d TTAGGG simple repeat regions to %s\n", nrow(repMsk_telo), output_file),
    file = stderr())
