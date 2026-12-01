#!/usr/bin/env Rscript
# ===========================================================================
# Figure 2 -- Benchmarking KaryoScope against RepeatMasker and CenSat
#
# Panel a: Per-class concordance with RepeatMasker (stacked bars)
# Panel b: RepeatMasker confusion matrix with hierarchy brackets
# Panel c: Per-satellite concordance with CenSat (stacked bars)
# Panel d: CenSat confusion matrix with hierarchy brackets
#
# Nature version of KaryoScope-archive workflow/scripts/figure2_benchmarking.R (rule
# figure2_benchmarking in benchmark.smk): 180 x 168 mm, Arial, published layout and lettering,
# Quartz PDF device. Writes the Fig. 2 PDF used for submission.
#
# Nature Biotechnology figure specs:
#   Single column: 88 mm  |  1.5 column: 120 mm  |  Full page: 180 mm
#   Font: 5-7 pt labels, max 8 pt; sans-serif preferred
#   Resolution: 300 DPI minimum (we use 600 for print)
#   Colour-blind friendly palette
# ===========================================================================

suppressPackageStartupMessages({
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(optparse)
})

# -- Command-line arguments ---------------------------------------------------

option_list <- list(
  make_option("--rm_hap1", type = "character",
              help = "RepeatMasker contrast TSV for haplotype 1"),
  make_option("--rm_hap2", type = "character",
              help = "RepeatMasker contrast TSV for haplotype 2"),
  make_option("--cs_hap1", type = "character",
              help = "CenSat contrast TSV for haplotype 1"),
  make_option("--cs_hap2", type = "character",
              help = "CenSat contrast TSV for haplotype 2"),
  make_option("--hierarchy", type = "character",
              help = "KaryoScope hierarchy file (feature_set, child, parent)"),
  make_option("--outdir", type = "character", default = "main",
              help = "Output directory for figures [default: %default]"),
  make_option("--paired", action = "store_true", default = FALSE,
              help = "Trial layout: one bar panel per truth set with two bars per label (upper haplotype 1, lower haplotype 2), no hierarchy brackets, and the panel arrangement of ED Fig. 5"),
  make_option("--display-names", action = "store_true", default = FALSE, dest = "display_names",
              help = paste("Print feature labels by their display names (common/display_names.py) and",
                           "set hierarchy-bracket labels that would overlap on separate lines"))
)

opt <- parse_args(OptionParser(option_list = option_list))

required <- c("rm_hap1", "rm_hap2", "cs_hap1", "cs_hap2", "hierarchy")
missing <- required[!required %in% names(opt) | sapply(opt[required], is.null)]
if (length(missing) > 0) {
  stop("Missing required arguments: --", paste(missing, collapse = ", --"))
}

RM_CONTRAST_HAP1 <- opt[["rm_hap1"]]
RM_CONTRAST_HAP2 <- opt[["rm_hap2"]]
CS_CONTRAST_HAP1 <- opt[["cs_hap1"]]
CS_CONTRAST_HAP2 <- opt[["cs_hap2"]]
HIERARCHY_FILE   <- opt[["hierarchy"]]
OUT_DIR          <- opt[["outdir"]]
DISPLAY_NAMES    <- isTRUE(opt[["display_names"]])

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --display-names: LAB maps each printed feature label to its display name (the table of
# common/display_names.py, as common/display_names.v2.tsv). Without it LAB is the identity and the
# label scales are left as they were.
LAB <- identity
if (DISPLAY_NAMES) {
  COMMON_DIR <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                                           value = TRUE)))), "..", "..", "common")
  source(file.path(COMMON_DIR, "display_names.R"))
  LAB <- display_name_function(file.path(COMMON_DIR, "display_names.v2.tsv"))
}


# -- Nature Biotech theme ----------------------------------------------------

theme_natbiotech <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      axis.text = element_text(size = rel(0.85), colour = "black"),
      axis.title = element_text(size = rel(1), face = "plain"),
      legend.title = element_text(size = rel(0.9), face = "bold"),
      legend.text = element_text(size = rel(0.85)),
      legend.key.size = unit(3, "mm"),
      legend.background = element_blank(),
      legend.position = "right",
      strip.background = element_blank(),
      strip.text = element_text(size = rel(1), face = "bold"),
      panel.grid = element_blank(),
      panel.spacing = unit(1, "mm"),
      plot.title = element_text(size = rel(1), face = "bold", hjust = 0),
      plot.tag = element_text(size = rel(8 / 7), face = "bold"),
      plot.margin = margin(2, 4, 2, 2, unit = "mm")
    )
}


# -- Colour palettes (colour-blind friendly) ---------------------------------

rm_compat_colours <- c(
  "Equivalent"  = "#4DAF4A",
  "Compatible"  = "#A6D854",
  "Novel"       = "#984EA3",
  "Mismatch"    = "#E41A1C"
)

censat_compat_colours <- c(
  "Equivalent"         = "#4DAF4A",
  "Compatible"         = "#A6D854",
  "Novel"              = "#984EA3",
  "Wrong centromeric"  = "#FF7F00",
  "Wrong arm"          = "#FFFF33",
  "Arm as centromeric" = "#E41A1C",
  "Centromeric as arm" = "#377EB8",
  "Other mismatch"     = "#999999"
)


# -- Parse hierarchy file ----------------------------------------------------

parse_hierarchy <- function(filepath) {
  df <- read_tsv(filepath, col_types = "ccc", show_col_types = FALSE)
  result <- list()
  for (fs in unique(df$feature_set)) {
    sub <- df %>% filter(feature_set == fs)
    pm <- setNames(sub$parent, sub$child)
    result[[fs]] <- pm
  }
  result
}


# -- Helper functions --------------------------------------------------------

read_contrast <- function(filepath, haplotype) {
  read_tsv(filepath, col_types = "cccdc", show_col_types = FALSE) %>%
    rename(bp = length) %>%
    mutate(haplotype = haplotype)
}

classify_rm_compat <- function(compatibility) {
  case_when(
    compatibility == "equivalent" ~ "Equivalent",
    compatibility == "compatible" ~ "Compatible",
    compatibility == "novel"      ~ "Novel",
    TRUE                          ~ "Mismatch"
  )
}

classify_cs_compat <- function(compatibility) {
  case_when(
    compatibility == "equivalent"         ~ "Equivalent",
    compatibility == "compatible"         ~ "Compatible",
    compatibility == "novel"              ~ "Novel",
    compatibility == "wrong_centromeric"  ~ "Wrong centromeric",
    compatibility == "wrong_arm"          ~ "Wrong arm",
    compatibility == "arm_as_centromeric" ~ "Arm as centromeric",
    compatibility == "centromeric_as_arm" ~ "Centromeric as arm",
    TRUE                                  ~ "Other mismatch"
  )
}


# -- Label orders (hierarchy DFS traversal) ----------------------------------

# Prediction axis: full DFS including internal nodes
RM_PREDICTION_ORDER <- c(
  "repeat", "Interspersed_Repeat",
  "RNA", "rRNA", "scRNA", "snRNA", "srpRNA", "tRNA",
  "Transposable_Element", "Class_I_Retrotransposition",
  "LINE", "LINE-dependent_Retroposon", "Retroposon", "SINE", "LTR",
  "Class_II_DNA_Transposition", "DNA", "RC",
  "Unknown",
  "tandem_repeat",
  "nonrepeat",
  "novel"
)

# Truth axis: leaf nodes only, DFS order (the bars of panel a and the rows of panel b)
RM_TRUTH_ORDER <- c(
  "rRNA", "scRNA", "snRNA", "srpRNA", "tRNA",
  "LINE", "Retroposon", "SINE", "LTR",
  "DNA", "RC",
  "Unknown",
  "tandem_repeat",
  "nonrepeat"
)

# CenSat: leaf nodes
CENSAT_LEAF_ORDER <- c(
  "active_hor", "dhor", "hor", "mixedAlpha",
  "mon",
  "bSat", "cenSat", "ct", "gSat",
  "HSat1A", "HSat1B", "HSat2", "HSat3",
  "rDNA",
  "p_arm", "q_arm"
)

# CenSat: full DFS including internal nodes (for prediction axis)
CENSAT_PREDICTION_ORDER <- c(
  "centromeric", "aSat", "alpha_hor",
  "active_hor", "dhor", "hor", "mixedAlpha",
  "mon",
  "bSat", "cenSat", "ct", "gSat",
  "HSat", "HSat1", "HSat1A", "HSat1B", "HSat2", "HSat3",
  "rDNA",
  "arm", "p_arm", "q_arm",
  "novel"
)


# -- Bracket annotation builder ----------------------------------------------

compute_brackets <- function(visible_labels, parent_map, min_span = 2) {
  label_pos <- setNames(seq_along(visible_labels), visible_labels)

  get_depth <- function(node) {
    d <- 0
    current <- node
    while (current %in% names(parent_map) && parent_map[[current]] != "categorized") {
      current <- parent_map[[current]]
      d <- d + 1
    }
    d + 1
  }

  is_descendant_or_self <- function(node, ancestor) {
    if (node == ancestor) return(TRUE)
    current <- node
    while (current %in% names(parent_map)) {
      current <- parent_map[[current]]
      if (current == ancestor) return(TRUE)
    }
    FALSE
  }

  internal_nodes <- unique(unname(parent_map))
  internal_nodes <- setdiff(internal_nodes, "categorized")

  brackets <- list()
  for (inode in internal_nodes) {
    desc <- visible_labels[sapply(visible_labels, function(l) {
      is_descendant_or_self(l, inode)
    })]
    if (length(desc) < min_span) next
    positions <- label_pos[desc]
    depth <- get_depth(inode)
    brackets <- append(brackets, list(tibble(
      node = inode, xmin = min(positions), xmax = max(positions), depth = depth
    )))
  }

  if (length(brackets) == 0) {
    return(tibble(node = character(), xmin = numeric(), xmax = numeric(),
                  depth = integer(), y = numeric()))
  }

  bind_rows(brackets) %>%
    mutate(y = max(depth) - depth + 1)
}

# Place bracket labels. A label is centred under its bracket, except where two brackets share a
# row and one of their labels is longer than 20 characters: at 5 pt those two labels would run
# into each other, so the left one is set flush right and the right one flush left.
place_bracket_labels <- function(bracket_data) {
  bracket_data %>%
    arrange(y, xmin) %>%
    group_by(y) %>%
    mutate(
      long_pair_left = (nchar(node) > 20 | lead(nchar(node), default = 0) > 20) &
        !is.na(lead(xmin)),
      long_pair_right = lag(long_pair_left, default = FALSE),
      label_x = case_when(long_pair_left ~ xmax + 0.4,
                          long_pair_right ~ xmin - 0.4,
                          TRUE ~ (xmin + xmax) / 2),
      label_hjust = case_when(long_pair_left ~ 1, long_pair_right ~ 0, TRUE ~ 0.5)
    ) %>%
    ungroup()
}

build_bracket_plot <- function(bracket_data, n_labels, label_size = 1.8) {
  if (nrow(bracket_data) == 0) {
    return(ggplot() + theme_void())
  }

  max_y <- max(bracket_data$y)

  ggplot(bracket_data) +
    geom_segment(aes(x = xmin - 0.4, xend = xmax + 0.4, y = y, yend = y),
                 linewidth = 0.2, color = "grey40") +
    geom_segment(aes(x = xmin - 0.4, xend = xmin - 0.4, y = y, yend = y + 0.15),
                 linewidth = 0.2, color = "grey40") +
    geom_segment(aes(x = xmax + 0.4, xend = xmax + 0.4, y = y, yend = y + 0.15),
                 linewidth = 0.2, color = "grey40") +
    geom_text(data = place_bracket_labels(bracket_data),
              aes(x = label_x, y = y - 0.25, label = node, hjust = label_hjust),
              size = label_size, color = "grey30") +
    scale_x_continuous(limits = c(0.5, n_labels + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.3, max_y + 0.5), expand = c(0, 0)) +
    labs(x = "KaryoScope prediction") +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(
      axis.title.x = element_text(size = 7, family = "Arial", margin = margin(t = 2)),
      plot.margin = margin(0, 2, 2, 2, unit = "mm")
    )
}

# --display-names: bracket labels that do not overlap. Each label is centred under its bracket and
# printed by its display name. Labels of one bracket row that would run into each other go on
# successive text lines under that row (first line that is free, left to right). The test uses
# the label's Arial width at the label size and a lower bound on the width of one matrix column
# (BRACKET_MIN_COLUMN_PT; the columns of b and d are about 7 and 5.4 pt wide), so it errs towards
# an extra line. y runs downwards from the top bracket row (0); one y unit is BRACKET_PT_PER_UNIT
# points, the bracket panel being given an absolute height (the matrix above takes the rest).
BRACKET_LABEL_SIZE    <- 1.8   # mm, as build_bracket_plot (5.1 pt)
BRACKET_MIN_COLUMN_PT <- 4.5
BRACKET_PT_PER_UNIT   <- 6.4   # about the size of one y unit in the published panel b
BRACKET_LINE          <- 0.95  # between two text lines of one row (6.1 pt)
BRACKET_LABEL_DROP    <- 0.5   # from a bracket to its first text line
BRACKET_ROW_GAP       <- 0.9   # from a row's last text line to the next bracket
BRACKET_TOP_PAD       <- 0.5
BRACKET_BOTTOM_PAD    <- 0.55

layout_bracket_labels <- function(bracket_data) {
  pt <- BRACKET_LABEL_SIZE * .pt
  bd <- bracket_data %>%
    mutate(label = LAB(node), centre = (xmin + xmax) / 2,
           half = systemfonts::string_width(label, family = "Arial", size = pt, res = 72) /
             BRACKET_MIN_COLUMN_PT / 2 + 0.3) %>%
    arrange(depth, xmin)
  bd$line <- NA_integer_
  for (d in unique(bd$depth)) {
    ends <- numeric()
    for (i in which(bd$depth == d)) {
      k <- which(bd$centre[i] - bd$half[i] > ends)[1]
      if (is.na(k)) k <- length(ends) + 1
      ends[k] <- bd$centre[i] + bd$half[i]
      bd$line[i] <- k
    }
  }
  rows <- bd %>% group_by(depth) %>% summarise(n_lines = max(line), .groups = "drop") %>% arrange(depth)
  rows$bracket_y <- 0
  for (r in seq_len(nrow(rows))[-1]) {
    rows$bracket_y[r] <- rows$bracket_y[r - 1] - BRACKET_LABEL_DROP -
      (rows$n_lines[r - 1] - 1) * BRACKET_LINE - BRACKET_ROW_GAP
  }
  bd <- bd %>% left_join(rows, by = "depth") %>%
    mutate(y = bracket_y, label_y = bracket_y - BRACKET_LABEL_DROP - (line - 1) * BRACKET_LINE)
  list(data = bd, bottom = min(bd$label_y) - BRACKET_BOTTOM_PAD)
}

# The bracket panel of --display-names. `bottom` sets the lower y limit, so that both matrices'
# bracket panels use the same scale (the deeper of the two layouts).
build_bracket_plot_display <- function(layout, n_labels, bottom = layout$bottom) {
  bd <- layout$data
  ggplot(bd) +
    geom_segment(aes(x = xmin - 0.4, xend = xmax + 0.4, y = y, yend = y),
                 linewidth = 0.2, color = "grey40") +
    geom_segment(aes(x = xmin - 0.4, xend = xmin - 0.4, y = y, yend = y + 0.15),
                 linewidth = 0.2, color = "grey40") +
    geom_segment(aes(x = xmax + 0.4, xend = xmax + 0.4, y = y, yend = y + 0.15),
                 linewidth = 0.2, color = "grey40") +
    geom_text(aes(x = centre, y = label_y, label = label),
              size = BRACKET_LABEL_SIZE, color = "grey30", family = "Arial") +
    scale_x_continuous(limits = c(0.5, n_labels + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(bottom, BRACKET_TOP_PAD), expand = c(0, 0)) +
    labs(x = "KaryoScope prediction") +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(
      axis.title.x = element_text(size = 7, family = "Arial", margin = margin(t = 2)),
      plot.margin = margin(0, 2, 2, 2, unit = "mm")
    )
}


# -- Load data ---------------------------------------------------------------

message("Loading data...")
hierarchy <- parse_hierarchy(HIERARCHY_FILE)
repeat_parents <- hierarchy[["repeat"]]
# Add tandem_repeat as a child of 'repeat' for bracket annotations
# (merged from Satellite, Simple_repeat, Low_complexity, Noninterspersed)
repeat_parents[["tandem_repeat"]] <- "repeat"
region_parents <- hierarchy[["region"]]

rm_data <- bind_rows(
  read_contrast(RM_CONTRAST_HAP1, "hap1"),
  read_contrast(RM_CONTRAST_HAP2, "hap2")
)
cs_data <- bind_rows(
  read_contrast(CS_CONTRAST_HAP1, "hap1"),
  read_contrast(CS_CONTRAST_HAP2, "hap2")
)

# Stop on labels the hard-coded axis orders do not list: such rows are
# otherwise dropped from the bars and matrices without a warning (e.g. contrast
# tables made with another database vocabulary).
check_labels <- function(df, truth_ok, pred_ok, what) {
  bad_t <- setdiff(unique(df$truth), truth_ok)
  bad_p <- setdiff(unique(df$prediction), pred_ok)
  if (length(bad_t) || length(bad_p)) {
    stop(sprintf("%s: labels not in the plotting order (truth: %s; prediction: %s)",
                 what, paste(bad_t, collapse = ", "), paste(bad_p, collapse = ", ")))
  }
}
check_labels(rm_data, RM_TRUTH_ORDER, RM_PREDICTION_ORDER, "RepeatMasker")
check_labels(cs_data, CENSAT_LEAF_ORDER, CENSAT_PREDICTION_ORDER, "CenSat")
if (!"Arial" %in% systemfonts::system_fonts()$family) {
  stop("Arial is not installed (or not visible to fontconfig); the PDF would silently use another font")
}

message(sprintf("  RepeatMasker: %s rows, %.1f Gb total",
                format(nrow(rm_data), big.mark = ","), sum(rm_data$bp) / 1e9))
message(sprintf("  CenSat:       %s rows, %.1f Gb total",
                format(nrow(cs_data), big.mark = ","), sum(cs_data$bp) / 1e9))


# --paired: two bars per label in one panel (upper bar haplotype 1, lower bar haplotype 2).
PAIRED <- isTRUE(opt$paired)
OUTLINES <- PAIRED
paired_bars <- function(plot_data, order, colours, title, legend_rows = 1) {
  lv <- rev(order)
  plot_data <- plot_data %>%
    mutate(row = as.numeric(factor(as.character(truth), levels = lv)),
           y = row + ifelse(haplotype == "hap1", 0.21, -0.21))
  # "pat" and "mat" beside the two bars of the first label only, the same distance above and below them
  hap_key <- data.frame(x = 1.02, y = length(lv) + c(0.40, -0.40), label = c("pat", "mat"))
  ggplot(plot_data, aes(x = pct, y = y, fill = compat_display)) +
    geom_col(position = "stack", width = 0.32, orientation = "y") +
    geom_text(data = hap_key, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              size = 5 / .pt, hjust = 0, family = "Arial", colour = "grey20") +
    coord_cartesian(xlim = c(0, 1), clip = "off") +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(breaks = seq_along(lv), labels = LAB(lv),
                       limits = c(0.45, length(lv) + 0.55), expand = c(0, 0)) +
    scale_fill_manual(values = colours, name = "Concordance", drop = FALSE) +
    labs(x = "Fraction of annotated bases", y = NULL, title = title) +
    theme_natbiotech() +
    theme(legend.position = "bottom", legend.title.position = "top",
          axis.text.y = element_text(size = rel(0.9)),
          plot.title = element_text(size = rel(1), hjust = 0),
          plot.margin = margin(2, 6, 2, 2, unit = "mm")) +
    guides(fill = guide_legend(nrow = legend_rows))
}


# ============================================================================
# Panel A -- RepeatMasker concordance (stacked bars)
# ============================================================================

build_panel_A <- function(rm_data, stage_filter = "smoothed") {
  plot_data <- rm_data %>%
    filter(stage == stage_filter) %>%
    mutate(compat_display = classify_rm_compat(compatibility)) %>%
    group_by(haplotype, truth, compat_display) %>%
    summarise(bp = sum(bp), .groups = "drop") %>%
    group_by(haplotype, truth) %>%
    mutate(total_bp = sum(bp), pct = bp / total_bp) %>%
    ungroup() %>%
    filter(truth %in% RM_TRUTH_ORDER) %>%
    mutate(
      truth = factor(truth, levels = rev(RM_TRUTH_ORDER)),
      compat_display = factor(compat_display, levels = names(rm_compat_colours))
    )
  if (PAIRED) return(paired_bars(plot_data, RM_TRUTH_ORDER, rm_compat_colours, "Repeat feature set (RepeatMasker)", 2))

  ggplot(plot_data, aes(x = pct, y = truth, fill = compat_display)) +
    geom_col(position = "stack", width = 0.7) +
    facet_wrap(~ haplotype, ncol = 2, labeller = labeller(
      haplotype = c("hap1" = "Haplotype 1 (paternal)",
                     "hap2" = "Haplotype 2 (maternal)")
    )) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = rm_compat_colours, name = "Concordance") +
    labs(x = "Fraction of annotated bases", y = NULL) +
    theme_natbiotech() +
    theme(legend.position = "bottom", axis.text.y = element_text(size = rel(0.9)),
          panel.spacing = unit(4, "mm")) +
    if (DISPLAY_NAMES) scale_y_discrete(labels = LAB)
}


# ============================================================================
# Panel B -- CenSat concordance (stacked bars)
# ============================================================================

build_panel_B <- function(cs_data, stage_filter = "smoothed") {
  plot_data <- cs_data %>%
    filter(stage == stage_filter) %>%
    mutate(compat_display = classify_cs_compat(compatibility)) %>%
    group_by(haplotype, truth, compat_display) %>%
    summarise(bp = sum(bp), .groups = "drop") %>%
    group_by(haplotype, truth) %>%
    mutate(total_bp = sum(bp), pct = bp / total_bp) %>%
    ungroup() %>%
    filter(truth %in% CENSAT_LEAF_ORDER) %>%
    mutate(
      truth = factor(truth, levels = rev(CENSAT_LEAF_ORDER)),
      compat_display = factor(compat_display, levels = names(censat_compat_colours))
    )
  if (PAIRED) return(paired_bars(plot_data, CENSAT_LEAF_ORDER, censat_compat_colours, "Region feature set (CenSat)", 3))

  ggplot(plot_data, aes(x = pct, y = truth, fill = compat_display)) +
    geom_col(position = "stack", width = 0.7) +
    facet_wrap(~ haplotype, ncol = 2, labeller = labeller(
      haplotype = c("hap1" = "Haplotype 1 (paternal)",
                     "hap2" = "Haplotype 2 (maternal)")
    )) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = censat_compat_colours, name = "Concordance", drop = FALSE) +
    labs(x = "Fraction of annotated bases", y = NULL) +
    theme_natbiotech() +
    theme(legend.position = "bottom", legend.title.position = "top",
          axis.text.y = element_text(size = rel(0.9)), panel.spacing = unit(4, "mm")) +
    guides(fill = guide_legend(nrow = 3)) +
    if (DISPLAY_NAMES) scale_y_discrete(labels = LAB)
}


# ============================================================================
# Panel C / D -- Confusion matrix heatmap with hierarchy brackets
# ============================================================================

build_confusion_matrix <- function(data, truth_order, prediction_order,
                                   parent_map = NULL,
                                   stage_filter = "smoothed", title = "",
                                   bracket_bottom = NULL) {
  agg_data <- data %>%
    filter(stage == stage_filter) %>%
    group_by(truth, prediction) %>%
    summarise(bp = sum(bp), compatibility = first(compatibility), .groups = "drop") %>%
    mutate(agree = case_when(compatibility == "equivalent" ~ "Equivalent",
                             compatibility == "compatible" ~ "Compatible", TRUE ~ "no"))

  truth_labels <- intersect(truth_order, unique(agg_data$truth))
  pred_labels <- intersect(prediction_order, unique(agg_data$prediction))

  plot_data <- agg_data %>%
    filter(truth %in% truth_labels, prediction %in% pred_labels) %>%
    group_by(truth) %>%
    mutate(pct = bp / sum(bp)) %>%
    ungroup() %>%
    mutate(
      x_pos = as.numeric(factor(prediction, levels = pred_labels)),
      truth = factor(truth, levels = rev(truth_labels))
    )

  n_pred <- length(pred_labels)

  p_heat <- ggplot(plot_data, aes(x = x_pos, y = truth, fill = pct)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    # Outline the cells that agree with the truth, in the colours of the bar panels: Equivalent
    # (the truth label itself) and Compatible (a parent of the truth label). Cells without an outline
    # disagree. Only cells that print a number are outlined.
    (if (OUTLINES) list(
      geom_tile(data = function(d) d[d$agree == "Equivalent" & d$pct >= 0.005, ], fill = NA,
                colour = rm_compat_colours[["Equivalent"]], linewidth = 0.5, width = 0.86, height = 0.86),
      geom_tile(data = function(d) d[d$agree == "Compatible" & d$pct >= 0.005, ], fill = NA,
                colour = rm_compat_colours[["Compatible"]], linewidth = 0.5, width = 0.86, height = 0.86)
    ) else NULL) +
    geom_text(
      aes(label = ifelse(pct >= 0.005, percent(pct, accuracy = 1, suffix = ""), "")),
      size = 1.8, colour = "black"
    ) +
    scale_fill_gradient(
      low = "white", high = "#2166AC",
      labels = percent_format(suffix = ""),
      name = if (PAIRED) "% of class" else "% of truth",
      limits = c(0, 1)
    ) +
    scale_x_continuous(
      breaks = seq_along(pred_labels),
      labels = LAB(pred_labels),
      limits = c(0.5, n_pred + 0.5),
      expand = c(0, 0)
    ) +
    labs(x = if (PAIRED) "KaryoScope annotation" else NULL,
         y = if (PAIRED) paste(title, "annotation") else "Truth annotation",
         title = if (PAIRED) NULL else title) +
    theme_natbiotech() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.85)),
      axis.text.y = element_text(size = rel(0.85)),
      axis.line.x = element_blank(),
      panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3),
      plot.title = element_text(size = rel(1), hjust = 0.5),
      plot.margin = margin(2, 2, 0, 2, unit = "mm")
    ) +
    (if (PAIRED) theme(legend.position = "bottom", legend.key.width = unit(10, "mm"),
                       legend.key.height = unit(2, "mm")) else NULL) +
    if (DISPLAY_NAMES) scale_y_discrete(labels = LAB)

  if (!is.null(parent_map) && !PAIRED) {
    bracket_data <- compute_brackets(pred_labels, parent_map)
    p_brackets <- if (DISPLAY_NAMES) {
      layout <- layout_bracket_labels(bracket_data)
      bracket_bottom <- bracket_bottom %||% layout$bottom
      build_bracket_plot_display(layout, n_pred, bottom = bracket_bottom)
    } else {
      build_bracket_plot(bracket_data, n_pred)
    }

    combined <- p_heat / p_brackets +
      plot_layout(heights = if (DISPLAY_NAMES) {
        unit(c(1, (BRACKET_TOP_PAD - bracket_bottom) * BRACKET_PT_PER_UNIT), c("null", "pt"))
      } else {
        c(5, 2)
      })

    return(combined)
  }

  p_heat
}


# ============================================================================
# Assemble Figure 2
# ============================================================================

message("Building panels...")

pA <- build_panel_A(rm_data, "smoothed")
pB <- build_panel_B(cs_data, "smoothed")

# --display-names: both bracket panels get the y range of the deeper layout, so that the two
# matrices keep the same height. The bracket panels are taller than in the published figure (the
# staggered labels), so the row of matrices gets FIG2_MATRIX_ROW_HEIGHT instead of 1.45 and its
# cells keep about their published size.
FIG2_MATRIX_ROW_HEIGHT <- 1.45
bracket_bottom <- NULL
if (DISPLAY_NAMES) {
  visible_predictions <- function(data, order) {
    intersect(order, unique(data$prediction[data$stage == "smoothed"]))
  }
  bracket_bottom <- min(
    layout_bracket_labels(compute_brackets(visible_predictions(rm_data, RM_PREDICTION_ORDER),
                                           repeat_parents))$bottom,
    layout_bracket_labels(compute_brackets(visible_predictions(cs_data, CENSAT_PREDICTION_ORDER),
                                           region_parents))$bottom)
  FIG2_MATRIX_ROW_HEIGHT <- 1.75
}

pC <- build_confusion_matrix(rm_data, RM_TRUTH_ORDER, RM_PREDICTION_ORDER,
                              parent_map = repeat_parents,
                              stage_filter = "smoothed",
                              title = "RepeatMasker",
                              bracket_bottom = bracket_bottom)
pD <- build_confusion_matrix(cs_data, CENSAT_LEAF_ORDER, CENSAT_PREDICTION_ORDER,
                              parent_map = region_parents,
                              stage_filter = "smoothed",
                              title = "CenSat",
                              bracket_bottom = bracket_bottom)

# Bar charts across the top, confusion matrices below: a = RepeatMasker bars, b = RepeatMasker
# matrix, c = CenSat bars, d = CenSat matrix (the published Fig. 2 layout).
tag_theme <- theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))
figure2 <- (
  (pA + labs(tag = "a") | pB + labs(tag = "c")) /
    (wrap_elements(full = pC) + labs(tag = "b") + tag_theme |
       wrap_elements(full = pD) + labs(tag = "d") + tag_theme)
) +
  plot_layout(heights = c(1, FIG2_MATRIX_ROW_HEIGHT))

# --paired: the arrangement of ED Fig. 5 (bars in the left column, the wider matrices in the right).
if (PAIRED) {
  figure2 <- ((pA / pB) | (pC / pD)) +
    plot_annotation(tag_levels = list(c("a", "c", "b", "d")),
                    theme = theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))) +
    plot_layout(widths = c(1, 1.3))
}


# -- Save outputs ------------------------------------------------------------

message("Saving figures...")

# cairo_pdf rounds glyph advances to whole points, which spaces 5-7 pt labels unevenly ("S INE").
# The macOS Quartz device places glyphs at the font's true widths and embeds Arial.
pdf_device <- if (capabilities("aqua")) {
  function(filename, ...) grDevices::quartz(file = filename, type = "pdf", ...)
} else {
  warning("Quartz unavailable: falling back to cairo_pdf, whose glyph spacing is uneven at small sizes")
  cairo_pdf
}
# Nature main figures: at most 180 mm wide and 170 mm high.
FIG_WIDTH_MM  <- as.numeric(Sys.getenv("FIG_WIDTH_MM", "180"))
FIG_HEIGHT_MM <- as.numeric(Sys.getenv("FIG_HEIGHT_MM", if (PAIRED) "160" else "168"))

ggsave(file.path(OUT_DIR, "figure2_benchmarking.pdf"),
       figure2, width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", device = pdf_device)

ggsave(file.path(OUT_DIR, "figure2_benchmarking.png"),
       figure2, width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 600)

ggsave(file.path(OUT_DIR, "figure2A_repeatmasker_concordance.pdf"),
       pA, width = 120, height = 70, units = "mm", device = cairo_pdf)

ggsave(file.path(OUT_DIR, "figure2B_censat_concordance.pdf"),
       pB, width = 120, height = 80, units = "mm", device = cairo_pdf)

ggsave(file.path(OUT_DIR, "figure2C_confusion_repeatmasker.pdf"),
       pC, width = 150, height = 130, units = "mm", device = cairo_pdf)

ggsave(file.path(OUT_DIR, "figure2D_confusion_censat.pdf"),
       pD, width = 130, height = 130, units = "mm", device = cairo_pdf)

message("Done! Figures saved to: ", OUT_DIR)
if (DISPLAY_NAMES && length(DISPLAY_NAMES_UNLISTED)) {
  message("Not in common/display_names.v2.tsv (printed with underscores as spaces): ",
          paste(sort(DISPLAY_NAMES_UNLISTED), collapse = ", "))
}


# ============================================================================
# Supplementary: presmoothed vs smoothed comparison
# ============================================================================

build_smoothing_comparison <- function(data, classify_fn, compat_colours,
                                       panel_label = "") {
  plot_data <- data %>%
    mutate(compat_display = classify_fn(compatibility)) %>%
    group_by(haplotype, stage, compat_display) %>%
    summarise(bp = sum(bp), .groups = "drop") %>%
    mutate(
      Mb = bp / 1e6,
      stage = factor(stage, levels = c("presmoothed", "smoothed"),
                     labels = c("Pre-smoothed", "Smoothed"))
    )

  ggplot(plot_data, aes(x = stage, y = Mb, fill = compat_display)) +
    geom_col(position = "stack", width = 0.6) +
    facet_wrap(~ haplotype) +
    scale_fill_manual(values = compat_colours, name = "Concordance") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Megabases", title = panel_label) +
    theme_natbiotech() +
    theme(legend.position = "bottom")
}

p_smoothing_rm <- build_smoothing_comparison(
  rm_data, classify_rm_compat, rm_compat_colours, "RepeatMasker"
)
p_smoothing_cs <- build_smoothing_comparison(
  cs_data, classify_cs_compat, censat_compat_colours, "CenSat"
)

p_smoothing <- p_smoothing_rm / p_smoothing_cs +
  plot_annotation(tag_levels = "A")

ggsave(file.path(OUT_DIR, "supplementary_smoothing_comparison.pdf"),
       p_smoothing, width = 140, height = 120, units = "mm", device = cairo_pdf)

message("Supplementary smoothing figure saved.")
