#!/usr/bin/env Rscript
# =============================================================================
# 07_mihc.R  --  Hanover mIHC cell-proportion boxplots across genetic clusters
#                (CAF-style: boxplots + Kruskal-Wallis, not a heatmap)
#
# Input : panel_two_raw_data_prop.rds + panel_one_raw_data_prop.rds
#         These hold CELL-PROPORTION values, i.e. each feature is a cell type
#         expressed as a fraction of its denominator population
#         (e.g. CD3_PD1_Lag3 / all CD3+ cells; a CD3+ feature / total cells;
#          an AE13 feature / AE13+ cells). Columns are Area_CellType_prop with
#         Area in Core / Stroma / Margin / Liver.
#
# Analysis is UNCHANGED: the same RDS loaders / feature parsing / patient<->DNA
# class matching as the original mIHC code. Only the DISPLAY changed --
# from a categorical up/down significance heatmap to per-cluster boxplots that
# match 06_caf_subtypes.R in style.
#
# Cell types are dropped from the PLOT only (loaded data unchanged):
#   MIHC_HIDE_CELLTYPES  -> deleted from every figure (Total Cells, AE13+,
#                           Immune_cells, PDL1_pos_IC, Total_PDL1)
#   MIHC_SUPP_CELLTYPES  -> moved to the supplementary figure
# Both matched case/punctuation-insensitively.
#
# Output (mirrors CAF; same OUT_DIR):  OUT_DIR/mihc/  -- FOUR figures:
#   -> mihc_proportions_by_cluster_boxplot_main1.png / .csv           (main 1: CD3 immune-checkpoint)
#   -> mihc_proportions_by_cluster_boxplot_main2.png / .csv           (main 2: lineage markers)
#   -> mihc_proportions_by_cluster_boxplot_supplementary1.png / .csv  (supp 1: CD3 checkpoint combos + AE13)
#   -> mihc_proportions_by_cluster_boxplot_supplementary2.png / .csv  (supp 2: PDL1 co-expr + AE1_3)
# =============================================================================

suppressWarnings(source(file.path(
  dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
  "00_common_rnaseq.R"
)))
if (!exists("load_cohorts")) source("00_common_rnaseq.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)   # stat_compare_means for boxplot p-values
})

set.seed(42)

# =============================================================================
# mIHC INPUT LOADERS  --  verbatim from the original analysis (UNCHANGED)
# =============================================================================

first_existing_column <- function(data, candidates) {
  candidates <- unique(candidates[nzchar(candidates)])
  found <- candidates[candidates %in% colnames(data)]
  if (length(found)) found[[1]] else NULL
}

standardize_mihc_input <- function(object, preferred_id, panel_name) {
  data <- as.data.frame(
    object,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  id_col <- first_existing_column(
    data,
    c(
      preferred_id,
      "PatID", "PatID.x", "PatID.y", "PatID_RNAseq",
      "PatientID", "patient_id", "SampleID", "sample"
    )
  )
  if (is.null(id_col)) {
    stop("[mIHC] Could not find a patient/sample ID column in ", panel_name, ".")
  }
  
  other_id_cols <- intersect(
    c(
      "PatID", "PatID.x", "PatID.y", "PatID_RNAseq",
      "PatientID", "patient_id", "SampleID", "sample",
      COL_FMI, COL_RNASEQ
    ),
    colnames(data)
  )
  
  feature_cols <- setdiff(colnames(data), unique(c(id_col, other_id_cols)))
  if (length(feature_cols) == 0) {
    stop("[mIHC] No feature columns found in ", panel_name, ".")
  }
  
  out <- data |>
    dplyr::transmute(
      sample = as.character(.data[[id_col]]),
      dplyr::across(dplyr::all_of(feature_cols), identity)
    ) |>
    dplyr::filter(!is.na(sample), sample != "")
  
  # There should be one row per patient. If technical duplicates exist, average
  # numeric feature values so they are not treated as independent patients.
  out <- out |>
    dplyr::mutate(
      dplyr::across(
        -sample,
        ~ suppressWarnings(as.numeric(as.character(.x)))
      )
    ) |>
    dplyr::group_by(sample) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::everything(),
        ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  
  out
}

build_mihc_feature_map <- function(data) {
  position_regex <- paste0("^(", paste(MIHC_TEST_POSITIONS, collapse = "|"), ")_")
  density_cols <- grep(position_regex, colnames(data), value = TRUE)
  if (length(density_cols) == 0) {
    stop(
      "[mIHC] No tissue/cell-type columns found. Expected prefixes: ",
      paste(MIHC_TEST_POSITIONS, collapse = ", "), "."
    )
  }
  
  feature_map <- data.frame(
    source_column = density_cols,
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      # dplyr joins can append panel suffixes if both RDS objects contain the
      # same feature name. Remove only those join suffixes for parsing.
      parsed_column = sub("\\.(panel_two|panel_one)$", "", source_column),
      Area = sub("_.*$", "", parsed_column),
      raw_cell_type = sub("^[^_]+_", "", parsed_column),
      Cell_Type = sub("_?[Pp]rop$", "", raw_cell_type),
      suffix_priority = dplyr::case_when(
        grepl("_prop$", raw_cell_type) ~ 2L,
        grepl("_Prop$", raw_cell_type) ~ 3L,
        TRUE ~ 1L
      ),
      panel_priority = dplyr::if_else(
        grepl("\\.panel_one$", source_column),
        2L,
        1L
      )
    ) |>
    dplyr::filter(
      Area %in% MIHC_TEST_POSITIONS,
      !is.na(Cell_Type), Cell_Type != "",
      !Cell_Type %in% MIHC_EXCLUDE_DISCOVERY
    ) |>
    dplyr::arrange(Area, Cell_Type, suffix_priority, panel_priority) |>
    dplyr::distinct(Area, Cell_Type, .keep_all = TRUE)
  
  feature_map
}

load_hanover_mihc_data <- function(sample_clusters) {
  paths <- c(
    panel_two = HANOVER_MIHC_PANEL_TWO_RDS,
    panel_one = HANOVER_MIHC_PANEL_ONE_RDS
  )
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    message(
      "  [mIHC] missing input RDS file(s): ",
      paste(unname(missing), collapse = "; "),
      "; panel E omitted."
    )
    return(NULL)
  }
  
  message("  [mIHC] loading panel two: ", paths[["panel_two"]])
  panel_two <- standardize_mihc_input(
    readRDS(paths[["panel_two"]]),
    MIHC_PANEL_TWO_ID_COL,
    "panel two"
  )
  
  message("  [mIHC] loading panel one: ", paths[["panel_one"]])
  panel_one <- standardize_mihc_input(
    readRDS(paths[["panel_one"]]),
    MIHC_PANEL_ONE_ID_COL,
    "panel one"
  )
  
  # This follows the supplied code: retain patients represented in both mIHC
  # panels, then attach the RNA-seq-linked Hanover DNA class by PatID_RNAseq.
  panel_data <- dplyr::inner_join(
    panel_two,
    panel_one,
    by = "sample",
    suffix = c(".panel_two", ".panel_one")
  )
  
  cluster_map <- sample_clusters |>
    dplyr::transmute(
      sample = as.character(sample),
      cluster = as.character(cluster)
    ) |>
    dplyr::filter(
      !is.na(sample), sample != "",
      !is.na(cluster), cluster != ""
    ) |>
    dplyr::distinct(sample, .keep_all = TRUE)
  
  merged <- panel_data |>
    dplyr::inner_join(cluster_map, by = "sample")
  
  if (nrow(merged) < 4) {
    message("  [mIHC] fewer than four patients matched to DNA classes; panel E omitted.")
    return(NULL)
  }
  
  message(
    "  [mIHC] matched patients: ", nrow(merged),
    "; by class: ",
    paste(
      names(table(merged$cluster)),
      as.integer(table(merged$cluster)),
      sep = "=",
      collapse = "  "
    )
  )
  
  list(data = merged, feature_map = build_mihc_feature_map(merged))
}

# =============================================================================
# CONFIG (plot-stage only; analysis constants come from 00_common_rnaseq.R)
# =============================================================================
.split_env <- function(key, default) {
  trimws(strsplit(.env(key, default), ",", fixed = TRUE)[[1]])
}

# Cell types DROPPED from every plot (analysis unchanged; display only).
# NOTE: "AE13" is deleted but "AE1_3" is KEPT -- these are DISTINCT cell types.
# norm_key() (below) treats underscores/spaces as separators, so "AE13" and
# "AE1_3" get different keys and do NOT collide.
MIHC_HIDE_CELLTYPES <- .split_env(
  "MIHC_HIDE_CELLTYPES",
  paste(
    "Total Cells,Total_Cells,TotalCells,Total.Cells",  # Total Cells spellings
    "Immune_cells,PDL1_pos_IC,Total_PDL1",             # requested deletions
    "AE1_3+_TIGIT+,AE1_3_TIGIT",                        # requested deletion (NOT AE13_TIGIT)
    sep = ","
  )
)

# FOUR figures now: 2 main + 2 supplementary. Each vector below defines BOTH
# membership AND top->bottom row order for one figure. A kept cell type is
# assigned to the FIRST figure whose list contains it (main1 -> main2 -> supp1
# -> supp2); anything kept but unlisted defaults to supp2 and is appended after
# its ordered rows.
#
# MAIN 1 -- immune-checkpoint panel (CD3 single markers). Requested order:
#   CD3+ first, then CD3+_IC_neg ("IC_gen"), then the other single markers.
MIHC_MAIN_ORDER <- .split_env(
  "MIHC_MAIN_ORDER",
  paste(
    "CD3+,CD3+_IC_neg,CD3+_PD1+,CD3+_TIGIT+,CD3+_LAG3+",
    sep = ","
  )
)

# MAIN 2 -- lineage / myeloid / vascular markers.
MIHC_MAIN2_ORDER <- .split_env(
  "MIHC_MAIN2_ORDER",
  paste(
    "CD4+,CD8+,CD20+,CD34+,CD68+,CD68+_PDL1+",
    sep = ","
  )
)

# SUPPLEMENTARY 1 -- CD3 checkpoint co-expression combinations + AE13 epithelial.
# NOTE: AE13 (and AE13_TIGIT) are DISTINCT from AE1_3 -- norm_key keeps the
# underscore boundary so "AE13" -> "ae13" and "AE1_3" -> "ae1 3" never collide.
MIHC_SUPP_ORDER <- .split_env(
  "MIHC_SUPP_ORDER",
  paste(
    "CD3+_CTLA4+,CD3+_TIGIT+_LAG3+,CD3+_PD1+_LAG3+,CD3+_TIGIT+_PD1+",
    "AE13,AE13_TIGIT",
    sep = ","
  )
)

# SUPPLEMENTARY 2 -- PDL1 co-expression on lineage cells + epithelial (AE1/3).
# This is also the catch-all: any kept-but-unlisted cell type lands here.
MIHC_SUPP2_ORDER <- .split_env(
  "MIHC_SUPP2_ORDER",
  paste(
    "CD4+_PDL1+,CD8+_PDL1+,CD20+_PDL1+",
    "AE1_3+,AE1_3+_PDL1+",
    sep = ","
  )
)

out_dir <- .env("MIHC_OUT_DIR", OUT_DIR)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# narrow + tall, like the CAF figure
FIG_WIDTH_IN  <- as.numeric(.env("MIHC_FIG_WIDTH",  "6.5"))
ROW_HEIGHT    <- as.numeric(.env("MIHC_ROW_HEIGHT", "1.15"))  # inches per cell type

# Pairwise significance brackets (replaces the global Kruskal-Wallis p):
#   within each facet (Cell_Type x Area) run pairwise Wilcoxon rank-sum between
#   genetic clusters; draw a bracket for every pair whose SELECTION metric is
#   < MIHC_PAIR_CUT. MIHC_PAIR_METRIC picks that metric: "p" (raw, default) or
#   "padj" (BH-adjusted within the facet). The bracket LABEL always depicts the
#   BH-adjusted p (p_adj=...), independent of the selection metric. Both raw p
#   and padj for every pair are written to <stem>_pairwise_wilcox.csv.
MIHC_PAIR_CUT    <- as.numeric(.env("MIHC_PAIR_CUT", "0.01"))
MIHC_PAIR_METRIC <- tolower(.env("MIHC_PAIR_METRIC", "p"))     # "p" | "padj"
# Vertical spacing between stacked brackets, in PHYSICAL units (inches). This is
# the constant on-page distance between consecutive bracket labels, so labels
# never overlap no matter how many significant pairs a facet has. (The old
# behaviour spaced brackets as a fraction of the data range, which -- with a
# fixed panel height -- squeezed labels together in facets with many brackets.)
# Larger -> more air between bars; must be >= the label text height (~size 2.4
# text is ~0.11 in). Panels auto-grow taller so the busiest facet still keeps
# MIHC_BOX_MIN_FRAC of its height for the boxes.
MIHC_BRACKET_GAP_IN <- as.numeric(.env("MIHC_BRACKET_GAP_IN", "0.16"))
# Minimum fraction of each panel's height reserved for the boxes (the rest may
# be used by stacked brackets). Panel height is chosen so that the facet with
# the most brackets in a figure still satisfies this.
MIHC_BOX_MIN_FRAC   <- as.numeric(.env("MIHC_BOX_MIN_FRAC", "0.40"))
# Default p-value label text size (ggplot geom_text size units). Lower -> the
# "p_adj=..." labels are physically smaller, so more of them fit without
# touching. Can be overridden per facet in MIHC_FACET_OVERRIDES below.
MIHC_BRACKET_SIZE   <- as.numeric(.env("MIHC_BRACKET_SIZE", "2.4"))

# Figures in which to HIDE boxplot outliers FOR DISPLAY ONLY. Names are the
# short figure keys (main1 / main2 / supp1 / supp2). When a figure is listed,
# geom_boxplot is drawn with outliers = FALSE: the outlier points are not
# plotted AND -- importantly -- they no longer stretch the y-axis, so the boxes
# fill the panel instead of collapsing into a thin strip at the bottom. The
# boxes, medians and whiskers are UNCHANGED (quartiles/whiskers are computed the
# same way), and the statistics (Wilcoxon tests, p-values) use the full data and
# are unaffected -- this is purely a visual y-range fix. The supplementaries
# have extreme rare outliers, but bracket spacing is now computed against the
# full outlier-stretched axis range, so brackets no longer collide even with
# outliers shown -- hence this is EMPTY by default (all figures show outliers,
# matching main1/main2). Add figure keys (e.g. "supp1,supp2") only if you still
# want outliers hidden somewhere. Statistics always use the full data.
MIHC_HIDE_OUTLIERS  <- .split_env("MIHC_HIDE_OUTLIERS", "")

# -----------------------------------------------------------------------------
# MANUAL PER-FACET OVERRIDES  --  hand-tune the crowded facets
# -----------------------------------------------------------------------------
# The automatic layout spaces stacked brackets by a constant physical distance,
# but a few facets have several significant pairs with long "p_adj=..." labels
# that still touch. Use this table to fix those facets BY HAND without affecting
# any other panel.
#
# Each entry is  "<figure>|<CellType>|<Area>" = list(<knobs>) , where
#   <figure>   is one of: main1, main2, supp1, supp2
#   <CellType> is the facet's row label; matched case/punctuation-insensitively
#              and the trailing "+" is optional  (e.g. "CD3", "CD3+",
#              "CD3+_LAG3+", "CD20_PDL1" all work)
#   <Area>     is Core / Stroma / Margin / Liver
#
# Knobs (all optional; combine freely):
#   gap_mult : multiply the vertical gap between brackets in THIS facet only.
#              >1 spreads them apart (the usual fix for touching labels).
#   size     : label text size for THIS facet only (overrides MIHC_BRACKET_SIZE).
#              Lower = smaller text = less horizontal crowding.
#   y        : explicit numeric vector of y-positions, one per bracket, in the
#              facet's OWN data units, ordered strongest-p first (rank 1,2,...).
#              This is the fully-manual "set the coordinates myself" escape hatch;
#              it ignores gap_mult for this facet. Length must equal the number
#              of drawn brackets (see the printed count per facet when the script
#              runs, or the <stem>_pairwise_wilcox.csv for which pairs pass the
#              cut).
#   drop     : integer vector of bracket ranks to REMOVE from this facet (e.g.
#              drop = c(3,4) hides the 3rd and 4th brackets). Ranks are by
#              ascending p (1 = smallest p / strongest).
#
# The entries below target exactly the facets you marked with arrows. Tune the
# numbers (or comment a line out) to taste; they only affect the named facet.
MIHC_FACET_OVERRIDES <- list(
  # ---- Main 1 (immune-checkpoint markers) ----
  "main1|CD3|Core"          = list(gap_mult = 2.2, size = 2.1),
  "main1|CD3_LAG3|Stroma"   = list(gap_mult = 2.2, size = 2.1),
  "main1|CD3_LAG3|Margin"   = list(gap_mult = 2.2, size = 2.1),

  # ---- Supplementary 1 (checkpoint co-expression) ----
  "supp1|CD3_PD1_LAG3|Core"   = list(gap_mult = 2.2, size = 2.1),
  "supp1|CD3_PD1_LAG3|Stroma" = list(gap_mult = 2.2, size = 2.1),
  "supp1|CD3_PD1_LAG3|Margin" = list(gap_mult = 2.2, size = 2.1),
  "supp1|AE13_TIGIT|Core"     = list(gap_mult = 2.6, size = 2.0),

  # ---- Supplementary 2 (PDL1 co-expression) ----
  "supp2|CD20_PDL1|Margin"    = list(gap_mult = 2.4, size = 2.0),
  "supp2|CD4_PDL1|Core"       = list(gap_mult = 2.2, size = 2.1)
)

# Loose facet-key matcher: figure exact (lowercased), CellType via norm_key
# (defined later, so we match at call time), Area via norm_key. Returns the
# override list for a facet, or an empty list if none is set.
mihc_facet_override <- function(fig, ct, ar) {
  if (length(MIHC_FACET_OVERRIDES) == 0) return(list())
  keys <- names(MIHC_FACET_OVERRIDES)
  parts <- strsplit(keys, "\\|", perl = TRUE)
  want_fig <- tolower(fig)
  want_ct  <- norm_key(ct)
  want_ar  <- norm_key(ar)
  for (i in seq_along(keys)) {
    pk <- parts[[i]]
    if (length(pk) != 3) next
    if (tolower(trimws(pk[1])) == want_fig &&
        norm_key(pk[2]) == want_ct &&
        norm_key(pk[3]) == want_ar) {
      return(MIHC_FACET_OVERRIDES[[i]])
    }
  }
  list()
}

# =============================================================================
# LOAD  --  same clustering (alpha_0_5_K_6) + ID mapping as every other figure
# =============================================================================
message("Loading Hanover cohort (for sample <-> DNA class)...")
inputs <- load_cohorts()
hanover <- inputs[["Hanover"]]

message("Loading Hanover mIHC proportions...")
loaded <- load_hanover_mihc_data(hanover$sample_clusters)
if (is.null(loaded)) {
  stop("[mIHC] input RDS files not found or too few matched patients; see messages above.")
}
data        <- loaded$data
feature_map <- loaded$feature_map
cluster_order <- hanover$cluster_order

# =============================================================================
# RESHAPE  --  one row per (patient x Area x Cell_Type) proportion value
# =============================================================================
long <- do.call(rbind, lapply(seq_len(nrow(feature_map)), function(k) {
  f    <- feature_map[k, ]
  vals <- suppressWarnings(as.numeric(as.character(data[[f$source_column]])))
  data.frame(
    sample    = as.character(data$sample),
    cluster   = as.character(data$cluster),
    Area      = as.character(f$Area),
    Cell_Type = as.character(f$Cell_Type),
    proportion = vals,
    stringsAsFactors = FALSE
  )
}))

# Matching key. Separators (space, underscore, dot, plus, hyphen) collapse to a
# single space so user labels like "CD3+ PD1+" match data "CD3_PD1". CRUCIALLY,
# an internal separator is kept as a token boundary, so "AE1_3" -> "ae1 3" and
# "AE13" -> "ae13" get DIFFERENT keys and can be treated separately.
norm_key <- function(x) trimws(gsub("[[:space:]_.+-]+", " ", tolower(x)))

# Display relabelling: append "+" after the listed activation markers wherever
# they appear (idempotent -- a marker that already has "+" is left alone; longer
# markers matched first; "CD3" inside "CD34" is protected by the lookahead).
MIHC_PLUS_MARKERS <- .split_env(
  "MIHC_PLUS_MARKERS",
  "CD20,CD3,CD4,CD8,PD1,TIGIT,PDL1,AE1_3,CTLA4,LAG3"
)
add_plus <- function(x) {
  markers <- MIHC_PLUS_MARKERS[order(-nchar(MIHC_PLUS_MARKERS))]
  for (m in markers) {
    pat <- paste0(m, "(?![0-9A-Za-z+])")   # marker not continued by alnum or already "+"
    x <- gsub(pat, paste0(m, "+"), x, perl = TRUE)
  }
  x
}

kept <- long |>
  dplyr::filter(
    Area %in% MIHC_PLOT_POSITIONS,
    !norm_key(Cell_Type) %in% norm_key(MIHC_HIDE_CELLTYPES),  # deletions (AE13, not AE1_3)
    is.finite(proportion)
  ) |>
  dplyr::mutate(
    Cluster = ifelse(cluster %in% names(CLASS_NAMES), CLASS_NAMES[cluster], cluster),
    Area    = factor(Area, levels = MIHC_PLOT_POSITIONS),
    # membership: assign each cell type to the FIRST figure whose order list
    # contains it (main1 -> main2 -> supp1 -> supp2). Anything unlisted -> supp2.
    panel   = dplyr::case_when(
      norm_key(Cell_Type) %in% norm_key(MIHC_MAIN_ORDER)  ~ "main1",
      norm_key(Cell_Type) %in% norm_key(MIHC_MAIN2_ORDER) ~ "main2",
      norm_key(Cell_Type) %in% norm_key(MIHC_SUPP_ORDER)  ~ "supp1",
      TRUE                                                ~ "supp2"
    )
  )

if (nrow(kept) == 0) {
  stop("[mIHC] nothing left to plot after filtering positions / deleted cell types.")
}

# warn if any requested cell type (across the four figures) wasn't found
all_present <- unique(norm_key(kept$Cell_Type))
.wanted_lists <- list(main1 = MIHC_MAIN_ORDER, main2 = MIHC_MAIN2_ORDER,
                      supp1 = MIHC_SUPP_ORDER, supp2 = MIHC_SUPP2_ORDER)
for (lbl in names(.wanted_lists)) {
  wanted <- .wanted_lists[[lbl]]
  miss   <- wanted[!norm_key(wanted) %in% all_present]
  if (length(miss) > 0) {
    warning(sprintf("[mIHC] %s cell types not found in data: %s",
                    lbl, paste(miss, collapse = ", ")))
  }
}

# flag any kept cell type in NONE of the four lists: it lands in supp2 (the
# catch-all default) and is appended after the ordered SUPP2 rows.
listed <- norm_key(c(MIHC_MAIN_ORDER, MIHC_MAIN2_ORDER,
                     MIHC_SUPP_ORDER, MIHC_SUPP2_ORDER))
unlisted_keys <- setdiff(all_present, listed)
if (length(unlisted_keys) > 0) {
  present_names <- unique(kept$Cell_Type[norm_key(kept$Cell_Type) %in% unlisted_keys])
  warning("[mIHC] cell types not in any figure order (sent to supp2): ",
          paste(present_names, collapse = ", "))
}

# Order the panel's data cell types by the requested display list (matched via
# norm_key); append present-but-unlisted types at the end. Returns data-name
# levels in display order.
order_celltypes <- function(present, desired) {
  present_u <- unique(present)
  kp <- norm_key(present_u)
  ordered <- unlist(lapply(desired, function(d) present_u[kp == norm_key(d)]))
  c(ordered, setdiff(present_u, ordered))
}

cluster_level_order <- c(unname(CLASS_NAMES),
                         setdiff(unique(kept$Cluster), unname(CLASS_NAMES)))
cluster_level_order <- cluster_level_order[cluster_level_order %in% kept$Cluster]

# -----------------------------------------------------------------------------
# pairwise_brackets(df, cut, metric)
#   For each facet (Cell_Type x Area) run all pairwise Wilcoxon rank-sum tests
#   between genetic clusters, BH-adjust within the facet, and keep pairs whose
#   chosen metric (raw p or padj) is < cut. Does NOT compute y.positions -- the
#   vertical layout is deferred to layout_brackets() (below), which needs the
#   final panel height to space brackets by a CONSTANT PHYSICAL distance so
#   labels never overlap regardless of how many pairs are significant.
#   Returns:
#     $sig -> significant pairs, each carrying its facet anchor + box range:
#             group1/group2/p/padj/label/rank/wtop/box_range
#     $all -> every pair with p and padj (for the CSV)
# -----------------------------------------------------------------------------
pairwise_brackets <- function(df, cut, metric) {
  fmt_p <- function(p) ifelse(is.na(p), "NA",
                       ifelse(p < 1e-4, formatC(p, format = "e", digits = 1),
                              formatC(p, format = "g", digits = 2)))
  all_rows <- list(); sig_rows <- list()
  facets <- unique(df[, c("Cell_Type", "Area")])
  for (r in seq_len(nrow(facets))) {
    ct <- facets$Cell_Type[r]; ar <- facets$Area[r]
    sub <- df[df$Cell_Type == ct & df$Area == ar, ]
    grp <- droplevels(factor(sub$Cluster, levels = levels(df$Cluster)))
    if (nlevels(grp) < 2) next
    combs <- utils::combn(levels(grp), 2)
    pr <- apply(combs, 2, function(pair) {
      x <- sub$proportion[grp == pair[1]]; y <- sub$proportion[grp == pair[2]]
      if (length(x) < 1 || length(y) < 1) return(NA_real_)
      tryCatch(suppressWarnings(
        wilcox.test(x, y, exact = FALSE)$p.value), error = function(e) NA_real_)
    })
    padj <- p.adjust(pr, method = "BH")
    facet_all <- data.frame(
      Cell_Type = ct, Area = ar,
      group1 = combs[1, ], group2 = combs[2, ],
      p = pr, padj = padj, stringsAsFactors = FALSE)
    all_rows[[length(all_rows) + 1]] <- facet_all
    metric_val <- if (metric == "padj") padj else pr
    keep <- which(!is.na(metric_val) & metric_val < cut)
    if (length(keep) == 0) next
    # ROBUST anchoring: place brackets just above the boxes (upper whiskers),
    # NOT above far outliers. Anchoring to max(proportion) let a single extreme
    # outlier push the brackets thousands of units up and blow up the axis.
    ustats <- sapply(levels(grp), function(cl) {
      v <- sub$proportion[grp == cl]
      if (length(v) < 1) return(NA_real_)
      grDevices::boxplot.stats(v)$stats[5]           # upper whisker
    })
    lstats <- sapply(levels(grp), function(cl) {
      v <- sub$proportion[grp == cl]
      if (length(v) < 1) return(NA_real_)
      grDevices::boxplot.stats(v)$stats[1]           # lower whisker
    })
    wtop <- max(ustats, na.rm = TRUE)          # anchor: brackets start here
    wbot <- min(c(lstats, 0), na.rm = TRUE)    # box region bottom
    box_range <- max(wtop - wbot, .Machine$double.eps)
    # FULL data range incl. outliers -- this is what actually sets the panel's
    # y-axis when outliers are shown, so bracket spacing must be computed
    # against THIS range (not box_range) or brackets collide in facets whose
    # axis is stretched by a far outlier.
    data_max <- max(sub$proportion, na.rm = TRUE)
    data_min <- min(c(sub$proportion, 0), na.rm = TRUE)
    kept <- facet_all[keep, , drop = FALSE]
    kept <- kept[order(if (metric == "padj") kept$padj else kept$p), ]
    kept$rank <- seq_len(nrow(kept))           # 1 = closest to boxes
    kept$wtop <- wtop
    kept$box_range <- box_range
    kept$data_max <- data_max
    kept$data_min <- data_min
    # SELECTION follows `metric` (which pairs get a bracket), but the LABEL
    # always depicts the BH-adjusted p, as requested.
    kept$label <- paste0("p_adj=", fmt_p(kept$padj))
    sig_rows[[length(sig_rows) + 1]] <- kept
  }
  list(
    sig = if (length(sig_rows)) do.call(rbind, sig_rows) else NULL,
    all = if (length(all_rows)) do.call(rbind, all_rows) else NULL
  )
}

# -----------------------------------------------------------------------------
# layout_brackets(sig, panel_h_in, s_min_in, cluster_lv, top_pad)
#   Turn the significant pairs from pairwise_brackets() into drawable brackets
#   whose consecutive labels are separated by a CONSTANT PHYSICAL distance
#   (s_min_in inches) on the printed page, independent of each facet's data
#   range or number of brackets. This is what prevents the labels from piling
#   on top of each other in facets with many significant pairs.
#
#   Geometry: within one panel of physical height panel_h_in, a physical gap of
#   s_min_in corresponds to a data-unit step of  step = a * box_range /(1-a*kp),
#   where a = s_min_in/panel_h_in and kp = (#brackets + top_pad). This is the
#   step that, after the y-axis is expanded to include the top bracket + its
#   label (via the geom_blank point at wtop + step*kp), leaves exactly s_min_in
#   between successive brackets. top_pad reserves headroom for the topmost
#   label's text height.
#   Returns $draw (for stat_pvalue_manual) and $blank (axis-reserving points).
# -----------------------------------------------------------------------------
layout_brackets <- function(sig, panel_h_in, s_min_in, cluster_lv,
                            top_pad = 0.9, fig = "", default_size = 2.4) {
  if (is.null(sig)) return(list(draw = NULL, blank = NULL))
  a <- s_min_in / panel_h_in
  parts <- split(sig, list(sig$Cell_Type, sig$Area), drop = TRUE)
  draw <- do.call(rbind, lapply(parts, function(g) {
    g <- g[order(g$rank), , drop = FALSE]
    ov <- mihc_facet_override(fig, g$Cell_Type[1], g$Area[1])

    # (1) drop: remove specific bracket ranks in this facet, then renumber.
    if (!is.null(ov$drop)) {
      g <- g[!(g$rank %in% ov$drop), , drop = FALSE]
      if (nrow(g) == 0) return(NULL)
      g$rank <- seq_len(nrow(g))
    }

    # (2) per-facet label size (falls back to the global default).
    g$.size <- if (!is.null(ov$size)) ov$size else default_size

    # (3) y-positions: explicit override, else constant-physical spacing with an
    #     optional per-facet gap multiplier.
    #
    #     OUTLIER-ROBUST spacing: the on-page gap between consecutive brackets is
    #     held at a constant physical distance (s_min_in inches) computed against
    #     the facet's ACTUAL y-axis range, which -- when outliers are shown -- is
    #     set by the far outlier (data_max), NOT by the box/whisker span. Two
    #     regimes give exactly s_min_in spacing in both cases:
    #       R1  brackets fit below the outlier ceiling (wtop + step*kp <= amax):
    #           axis top = amax, range = amax - amin, so step = a*(amax - amin).
    #       R2  the bracket stack pokes above the data; the axis top is then set
    #           by the reserving geom_blank, giving step = a*(wtop-amin)/(1-a*kp).
    #     Falling back to box_range only if the full range is degenerate.
    spacing_step <- function(gap_mult) {
      k  <- nrow(g); kp <- k * gap_mult + top_pad
      amax <- g$data_max[1]; amin <- g$data_min[1]
      rng  <- amax - amin
      if (!is.finite(rng) || rng <= 0) rng <- g$box_range[1]
      step1 <- a * rng * gap_mult                      # R1 candidate
      if (g$wtop[1] + step1 * kp <= amax) {
        step1                                          # R1: fits under outliers
      } else {
        denom <- 1 - a * kp                            # R2: stack tops the axis
        if (denom > 0) a * (g$wtop[1] - amin) * gap_mult / denom
        else rng * gap_mult / kp                       # guard: panel too short
      }
    }

    if (!is.null(ov$y)) {
      if (length(ov$y) != nrow(g)) {
        warning(sprintf(
          "[mIHC] override y for '%s|%s|%s' has %d values but facet has %d brackets; ignoring y.",
          fig, g$Cell_Type[1], g$Area[1], length(ov$y), nrow(g)))
        gap_mult <- if (!is.null(ov$gap_mult)) ov$gap_mult else 1
        step <- spacing_step(gap_mult)
        g$y.position <- g$wtop[1] + step * g$rank
        g$.step <- step
      } else {
        g$y.position <- ov$y
        g$.step <- if (nrow(g) > 1) stats::median(diff(sort(ov$y)))
                   else a * g$box_range[1]
      }
    } else {
      gap_mult <- if (!is.null(ov$gap_mult)) ov$gap_mult else 1
      step <- spacing_step(gap_mult)
      g$y.position <- g$wtop[1] + step * g$rank
      g$.step <- step
    }
    g
  }))
  blank <- do.call(rbind, lapply(split(draw, list(draw$Cell_Type, draw$Area), drop = TRUE),
    function(g) data.frame(
      Cell_Type = g$Cell_Type[1], Area = g$Area[1], Cluster = cluster_lv[1],
      proportion = max(g$y.position) + g$.step[1] * top_pad,
      stringsAsFactors = FALSE)))
  list(draw = draw, blank = blank)
}

# =============================================================================
# BOXPLOT  --  proportion per cluster, faceted Cell_Type (rows) x Area (cols)
# =============================================================================
draw_mihc_boxplot <- function(df, title, stem, desired_order) {
  if (nrow(df) == 0) {
    message("[mIHC] no cell types for '", stem, "'; skipping.")
    return(invisible(NULL))
  }
  df$Cluster <- factor(df$Cluster, levels = cluster_level_order)
  
  # rows follow the requested display order (unlisted types appended at end);
  # facet-strip LABELS get "+" appended after the activation markers.
  ct_order <- order_celltypes(df$Cell_Type, desired_order)
  df$Cell_Type <- factor(df$Cell_Type, levels = ct_order,
                         labels = add_plus(ct_order))
  
  readr::write_csv(df, file.path(out_dir, paste0(stem, ".csv")))
  
  n_clusters <- nlevels(df$Cluster)
  if (n_clusters > length(CLUSTER_PALETTE)) {
    warning(sprintf("%d clusters but CLUSTER_PALETTE has %d colours -- extend it.",
                    n_clusters, length(CLUSTER_PALETTE)))
  }
  cluster_colors <- setNames(CLUSTER_PALETTE[seq_len(n_clusters)],
                             levels(df$Cluster))
  
  # Pairwise Wilcoxon brackets per facet (Cell_Type x Area), replacing the
  # global Kruskal-Wallis p. Only pairs below MIHC_PAIR_CUT get a bracket.
  brk <- pairwise_brackets(df, MIHC_PAIR_CUT, MIHC_PAIR_METRIC)
  if (!is.null(brk$all)) {
    readr::write_csv(brk$all,
                     file.path(out_dir, paste0(stem, "_pairwise_wilcox.csv")))
  }

  # short figure name (main1/main2/supp1/supp2) used to look up per-facet
  # overrides -- derived from the file stem.
  fig_key <- sub(".*_(main[0-9]+|supp[a-z]*[0-9]+|supplementary[0-9]+)$", "\\1", stem)
  fig_key <- switch(fig_key,
                    supplementary1 = "supp1", supplementary2 = "supp2",
                    fig_key)

  # --- panel height: grow so the BUSIEST facet in this figure can stack all its
  # brackets with a CONSTANT PHYSICAL gap (MIHC_BRACKET_GAP_IN) while still
  # leaving MIHC_BOX_MIN_FRAC of the panel for the boxes. Facets with fewer
  # brackets simply use the same physical gap (extra space stays empty). Per-facet
  # FIXED per-row panel height for EVERY figure, so main and supplementary look
  # like one set (same panel size, same figure width; only the number of rows
  # differs, which is inherent to each figure's marker count). We deliberately
  # do NOT grow the panel with the bracket count any more: with outliers shown
  # the y-axis is already stretched, so layout_brackets spaces brackets by a
  # constant physical gap WITHIN this fixed panel (regime R1) no matter how many
  # significant pairs a facet has. If a rare facet has many brackets AND no
  # outlier to stretch its axis, raise MIHC_ROW_HEIGHT (taller rows everywhere)
  # or give that facet a gap_mult / explicit y in MIHC_FACET_OVERRIDES.
  top_pad <- 0.9
  n_celltypes <- nlevels(df$Cell_Type)
  panel_h <- ROW_HEIGHT
  lay <- layout_brackets(brk$sig, panel_h, MIHC_BRACKET_GAP_IN,
                         levels(df$Cluster), top_pad,
                         fig = fig_key, default_size = MIHC_BRACKET_SIZE)
  n_sig <- if (is.null(lay$draw)) 0L else nrow(lay$draw)

  # hide outliers for display in the figures listed in MIHC_HIDE_OUTLIERS: this
  # both removes the points AND stops the y-axis stretching to them, so boxes
  # fill the panel. Statistics use the full data regardless.
  hide_out <- fig_key %in% MIHC_HIDE_OUTLIERS
  box_layer <- if (hide_out) {
    geom_boxplot(outliers = FALSE, lwd = 0.35, alpha = 0.85)
  } else {
    geom_boxplot(outlier.size = 0.6, lwd = 0.35, alpha = 0.85)
  }
  p <- ggplot(df, aes(x = Cluster, y = proportion, fill = Cluster)) +
    box_layer +
    facet_grid(Cell_Type ~ Area, scales = "free_y", switch = "y") +
    scale_fill_manual(values = cluster_colors) +
    # modest, FIXED headroom; the exact top is reserved per-facet by geom_blank
    # (brk$blank) so wide gaps never blow up the axis.
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = title, x = NULL, y = "Cell proportion", fill = "DNA class") +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "right",
      axis.text.x  = element_blank(),   # cluster names hidden -> use legend
      axis.ticks.x = element_blank(),
      axis.text.y  = element_text(size = 7),
      strip.background = element_rect(fill = "grey90"),
      strip.text.y.left = element_text(size = 7, face = "bold", angle = 0),
      strip.text.x = element_text(size = 8, face = "bold"),
      strip.placement = "outside",
      panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(2, "mm")
    )
  if (n_sig > 0) {
    # label size can vary per facet (via MIHC_FACET_OVERRIDES$size), and
    # ggpubr::stat_pvalue_manual takes a single size per call -- so add one
    # layer per distinct size value.
    for (sz in sort(unique(lay$draw$.size))) {
      p <- p +
        ggpubr::stat_pvalue_manual(
          lay$draw[lay$draw$.size == sz, , drop = FALSE],
          label = "label", tip.length = 0.01,
          bracket.size = 0.3, size = sz, inherit.aes = FALSE)
    }
    # reserve exactly enough top space per facet for the highest bracket
    p <- p +
      geom_blank(data = lay$blank,
                 aes(x = Cluster, y = proportion), inherit.aes = FALSE)
  }

  # figure height uses the (possibly grown) per-row panel height so the
  # constant-physical bracket spacing is honoured on the printed page.
  fig_height <- max(4, 1.2 + panel_h * n_celltypes)
  ggsave_both(file.path(out_dir, paste0(stem, ".png")),
              plot = p, width = FIG_WIDTH_IN, height = fig_height, dpi = 300,
              limitsize = FALSE)
  message(sprintf(" -> %s.png / .csv  (%d cell types x %d areas)",
                  stem, n_celltypes, nlevels(df$Area)))
  invisible(p)
}

message("\nDrawing figures...")
draw_mihc_boxplot(
  dplyr::filter(kept, panel == "main1"),
  "mIHC immune-checkpoint markers across genetic clusters (Hanover)",
  "mihc_proportions_by_cluster_boxplot_main1",
  MIHC_MAIN_ORDER
)
draw_mihc_boxplot(
  dplyr::filter(kept, panel == "main2"),
  "mIHC lineage markers across genetic clusters (Hanover)",
  "mihc_proportions_by_cluster_boxplot_main2",
  MIHC_MAIN2_ORDER
)
draw_mihc_boxplot(
  dplyr::filter(kept, panel == "supp1"),
  "mIHC checkpoint co-expression across genetic clusters (Hanover) -- supplementary 1",
  "mihc_proportions_by_cluster_boxplot_supplementary1",
  MIHC_SUPP_ORDER
)
draw_mihc_boxplot(
  dplyr::filter(kept, panel == "supp2"),
  "mIHC PDL1 co-expression across genetic clusters (Hanover) -- supplementary 2",
  "mihc_proportions_by_cluster_boxplot_supplementary2",
  MIHC_SUPP2_ORDER
)

message("\nDone. Outputs written to: ", out_dir)
