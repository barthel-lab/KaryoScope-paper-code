# Display names for the R figure scripts (benchmarks/fig2, benchmarks/edfig5): the table that
# display_names.py writes with --tsv v2, committed as display_names.v2.tsv. Regenerate it after a
# change to display_names.py:
#
#     python common/display_names.py --tsv v2 > common/display_names.v2.tsv
#
# display_name_function(tsv) returns a function that maps labels to display names, as
# display_name(label, "v2") does: a label not in the table prints with its underscores as spaces,
# and is recorded in DISPLAY_NAMES_UNLISTED so the script can report it.

DISPLAY_NAMES_UNLISTED <- character()

display_name_function <- function(tsv) {
  t <- read.delim(tsv, colClasses = "character", quote = "", comment.char = "")
  stopifnot(identical(names(t), c("label", "display_name")), !anyDuplicated(t$label))
  names_of <- setNames(t$display_name, t$label)
  function(labels) {
    labels <- as.character(labels)
    out <- unname(names_of[labels])
    miss <- is.na(out) & !is.na(labels)
    DISPLAY_NAMES_UNLISTED <<- union(DISPLAY_NAMES_UNLISTED, labels[miss])
    out[miss] <- gsub("_", " ", labels[miss])
    out
  }
}
