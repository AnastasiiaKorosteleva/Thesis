#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure 2  --  panels C and D (Hanover mIHC cell proportions)
#
#   Panel 2C : PDL1 co-expression on lineage cells + epithelial AE1/3
#              (CD4+_PDL1+, CD8+_PDL1+, CD20+_PDL1+, AE1_3+, AE1_3+_PDL1+)
#   Panel 2D : CD3 checkpoint co-expression + AE13 epithelial
#              (CD3+_CTLA4+, CD3+_TIGIT+_LAG3+, CD3+_PD1+_LAG3+,
#               CD3+_TIGIT+_PD1+, AE13, AE13_TIGIT)
# =============================================================================
library(readr)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)   # stat_pvalue_manual() for the significance brackets
library(grid)


set.seed(42)


# =============================================================================
# STEP 1: CONFIG  (values copied from 00_common_rnaseq.R + 07_mihc_v4.R)
# =============================================================================

.env <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) v else default
}

.env_flag <- function(key, default = "1") {
  tolower(.env(key, default)) %in% c("1", "true", "yes", "y")
}

.split_env <- function(key, default) {
  trimws(strsplit(.env(key, default), ",", fixed = TRUE)[[1]])
}

# ---- Inputs ----------------------------------------------------------------
# Every input now lives in the paper's data/ folder; only the figures go to this
# panel's code/ folder. A trailing slash on DATA_DIR is tolerated.
DATA_DIR <- sub("/+$", "", .env(
  "RNA_DATA_DIR",
  paste0(
    "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
    "Stratification_paper_final/data"
  )
))

CLUSTER_FILE <- .env(
  "RNA_CLUSTER_FILE",
  file.path(DATA_DIR, "cluster_assignments_alpha_0_5_K_6.csv")
)

# Hanover ID map (FMI_Order_ID <-> PatID_RNAseq). A .csv path is read with
# readr instead of readxl, so either format works.
HANOVER_IDS_XLSX <- .env(
  "HANOVER_IDS_XLSX",
  file.path(DATA_DIR, "IDs.xlsx")
)
COL_FMI    <- .env("RNA_COL_FMI", "FMI_Order_ID")
COL_RNASEQ <- .env("RNA_COL_RNASEQ", "PatID_RNAseq")

# The original pipeline keeps only patients that also have RNA-seq (load_cohorts
# filters sample %in% colnames(counts)). Reproduced here by reading the sample
# names of the counts object only -- no DESeq2 involved. Set
# RNA_MIHC_REQUIRE_RNASEQ=0 to keep every mIHC patient with a cluster instead.
MIHC_REQUIRE_RNASEQ <- .env_flag("RNA_MIHC_REQUIRE_RNASEQ", "1")

HANOVER_COUNTS_RDS <- .env(
  "HANOVER_COUNTS_RDS",
  file.path(DATA_DIR, "all.patients.raw.gene.counts.Rds")
)

HANOVER_MIHC_PANEL_TWO_RDS <- .env(
  "HANOVER_MIHC_PANEL_TWO_RDS",
  file.path(DATA_DIR, "panel_two_raw_data_prop.rds")
)
HANOVER_MIHC_PANEL_ONE_RDS <- .env(
  "HANOVER_MIHC_PANEL_ONE_RDS",
  file.path(DATA_DIR, "panel_one_raw_data_prop.rds")
)
MIHC_PANEL_TWO_ID_COL <- .env("MIHC_PANEL_TWO_ID_COL", "PatID")
MIHC_PANEL_ONE_ID_COL <- .env("MIHC_PANEL_ONE_ID_COL", "PatID.y")

# Fail early and clearly if an input moved.
required_inputs <- c(CLUSTER_FILE, HANOVER_IDS_XLSX,
                     HANOVER_MIHC_PANEL_TWO_RDS, HANOVER_MIHC_PANEL_ONE_RDS)
if (MIHC_REQUIRE_RNASEQ) {
  required_inputs <- c(required_inputs, HANOVER_COUNTS_RDS)
}
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop("Input file(s) not found:\n",
       paste0("  - ", missing_inputs, collapse = "\n"))
}

# ---- Output ----------------------------------------------------------------
out_dir <- .env(
  "RNA_FIGURE_OUT_DIR",
  paste0(
    "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
    "Stratification_paper_final/code/Supplementary_Figure_2/"
  )
)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

FIG_DPI <- as.numeric(.env("RNA_FIGURE_DPI", "600"))

# narrow + tall, like the CAF figure (07_mihc_v4.R)
FIG_WIDTH_IN <- as.numeric(.env("MIHC_FIG_WIDTH",  "6.5"))
ROW_HEIGHT   <- as.numeric(.env("MIHC_ROW_HEIGHT", "1.15"))  # inches per cell type

# ---- Positions (Liver is tested, not displayed) ----------------------------
MIHC_TEST_POSITIONS <- .split_env("RNA_MIHC_TEST_POSITIONS", "Core,Stroma,Margin,Liver")
MIHC_PLOT_POSITIONS <- .split_env("RNA_MIHC_PLOT_POSITIONS", "Core,Stroma,Margin")

MIHC_EXCLUDE_DISCOVERY <- c(
  "CD3-/AE13-/CD34-",
  "CD3-/AE13-/CD34-/TIGIT+",
  "CD3-/AE13-/CD34-/CTLA4+"
)

# Cell types dropped from every plot (display only).
# NOTE: "AE13" is distinct from "AE1_3" -- norm_key() keeps the underscore as a
# token boundary, so the two never collide.
MIHC_HIDE_CELLTYPES <- .split_env(
  "MIHC_HIDE_CELLTYPES",
  paste(
    "Total Cells,Total_Cells,TotalCells,Total.Cells",
    "Immune_cells,PDL1_pos_IC,Total_PDL1",
    "AE1_3+_TIGIT+,AE1_3_TIGIT",
    sep = ","
  )
)

# ---- Membership + top-to-bottom row order of each figure -------------------
# 2C == supp2 of 07_mihc_v4.R, 2D == supp1 of 07_mihc_v4.R.
PANEL_2C_ORDER <- .split_env(
  "MIHC_PANEL_2C_ORDER",
  "CD4+_PDL1+,CD8+_PDL1+,CD20+_PDL1+,AE1_3+,AE1_3+_PDL1+"
)
PANEL_2D_ORDER <- .split_env(
  "MIHC_PANEL_2D_ORDER",
  "CD3+_CTLA4+,CD3+_TIGIT+_LAG3+,CD3+_PD1+_LAG3+,CD3+_TIGIT+_PD1+,AE13,AE13_TIGIT"
)

# ---- Pairwise significance brackets ----------------------------------------
# Within each facet (Cell_Type x Area) all cluster pairs are tested with a
# Wilcoxon rank-sum test and BH-adjusted WITHIN THE FACET. A bracket is drawn
# for every pair whose SELECTION metric is < MIHC_PAIR_CUT (metric = raw "p" by
# default), while the LABEL always shows the BH-adjusted p.
MIHC_PAIR_CUT       <- as.numeric(.env("MIHC_PAIR_CUT", "0.01"))
MIHC_PAIR_METRIC    <- tolower(.env("MIHC_PAIR_METRIC", "p"))     # "p" | "padj"
MIHC_BRACKET_GAP_IN <- as.numeric(.env("MIHC_BRACKET_GAP_IN", "0.16"))
MIHC_BRACKET_SIZE   <- as.numeric(.env("MIHC_BRACKET_SIZE", "2.4"))
MIHC_HIDE_OUTLIERS  <- .split_env("MIHC_HIDE_OUTLIERS", "")       # e.g. "2c,2d"

# PER-MARKER outlier hiding (display only). A marker listed here is drawn with
# geom_boxplot(outliers = FALSE): its outlier points are not plotted AND they no
# longer stretch the y-axis, so the boxes of that row use the whole panel
# instead of collapsing onto the baseline under one far point. Because
# facet_grid(scales = "free_y") gives every ROW its own y scale, this spreads
# only the listed marker; all other rows are untouched. Quartiles, whiskers and
# every p-value are computed on the FULL data regardless -- nothing is dropped
# from the analysis. Matched case/punctuation-insensitively.
MIHC_HIDE_OUTLIER_CELLTYPES <- .split_env(
  "MIHC_HIDE_OUTLIER_CELLTYPES",
  "CD3+_PD1+_LAG3+"
)

# ---- Palette + cluster gene names ------------------------------------------
CLUSTER_PALETTE <- c(
  "red", "#4DAF4A", "#1B9E77", "#377EB8", "#984EA3",
  "#E6AB02", "lightblue", "#A65628", "#F781BF", "#999999"
)

CLASS_NAMES <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_TERT",
  "3" = "IDH1_ARID1A",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_PBRM1"
)

# Plot-facing wording is always "Cluster" (07_mihc_v4.R said "DNA class").
LEGEND_TITLE <- .env("MIHC_LEGEND_TITLE", "Cluster")

# ---- Manual per-facet bracket overrides ------------------------------------
# "<figure>|<CellType>|<Area>" = list(gap_mult=, size=, y=, drop=)
# <figure> is 2c / 2d; <CellType> and <Area> are matched case/punctuation-
# insensitively. Entries carried over from 07_mihc_v4.R (supp1 -> 2d,
# supp2 -> 2c).
MIHC_FACET_OVERRIDES <- list(
  "2d|CD3_PD1_LAG3|Core"   = list(gap_mult = 2.2, size = 2.1),
  "2d|CD3_PD1_LAG3|Stroma" = list(gap_mult = 2.2, size = 2.1),
  "2d|CD3_PD1_LAG3|Margin" = list(gap_mult = 2.2, size = 2.1),
  "2d|AE13_TIGIT|Core"     = list(gap_mult = 2.6, size = 2.0),
  "2c|CD20_PDL1|Margin"    = list(gap_mult = 2.4, size = 2.0),
  "2c|CD4_PDL1|Core"       = list(gap_mult = 2.2, size = 2.1)
)


# =============================================================================
# STEP 2: HELPERS
# =============================================================================

# Matching key. Separators (space, underscore, dot, plus, hyphen) collapse to a
# single space, so "CD3+ PD1+" matches "CD3_PD1" while "AE1_3" -> "ae1 3" and
# "AE13" -> "ae13" stay DIFFERENT.
norm_key <- function(x) trimws(gsub("[[:space:]_.+-]+", " ", tolower(x)))

# Append "+" after the listed activation markers (idempotent; longer markers
# first; "CD3" inside "CD34" protected by the lookahead).
MIHC_PLUS_MARKERS <- .split_env(
  "MIHC_PLUS_MARKERS",
  "CD20,CD3,CD4,CD8,PD1,TIGIT,PDL1,AE1_3,CTLA4,LAG3"
)
add_plus <- function(x) {
  markers <- MIHC_PLUS_MARKERS[order(-nchar(MIHC_PLUS_MARKERS))]
  for (m in markers) {
    pat <- paste0(m, "(?![0-9A-Za-z+])")
    x <- gsub(pat, paste0(m, "+"), x, perl = TRUE)
  }
  x
}

# ggsave a plot to BOTH png_path and the matching .eps (cairo_ps if available).
ggsave_both <- function(png_path, plot, width, height, dpi = FIG_DPI, ...) {
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, ...)
  eps_path <- sub("\\.png$", ".eps", png_path)
  eps_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_ps else "eps"
  ggplot2::ggsave(eps_path, plot = plot, width = width, height = height,
                  device = eps_device, fallback_resolution = dpi, ...)
  invisible(c(png_path, eps_path))
}

first_existing_column <- function(data, candidates) {
  candidates <- unique(candidates[nzchar(candidates)])
  found <- candidates[candidates %in% colnames(data)]
  if (length(found)) found[[1]] else NULL
}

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
# STEP 3: mIHC INPUT LOADERS  (verbatim from 07_mihc_v4.R)
# =============================================================================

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
  
  # One row per patient: average technical duplicates instead of treating them
  # as independent patients.
  out |>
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
  
  data.frame(
    source_column = density_cols,
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      # dplyr joins append panel suffixes when both RDS hold the same feature
      # name; strip only those for parsing.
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
}

load_hanover_mihc_data <- function(sample_clusters) {
  paths <- c(
    panel_two = HANOVER_MIHC_PANEL_TWO_RDS,
    panel_one = HANOVER_MIHC_PANEL_ONE_RDS
  )
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("[mIHC] missing input RDS file(s): ",
         paste(unname(missing), collapse = "; "))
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
  
  # Retain patients represented in both mIHC panels, then attach the
  # RNA-seq-linked Hanover cluster by sample id.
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
    stop("[mIHC] fewer than four patients matched to clusters.")
  }
  
  message(
    "  [mIHC] matched patients: ", nrow(merged),
    "; by cluster: ",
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
# STEP 4: SAMPLE <-> CLUSTER MAP (Hanover; same mapping as load_cohorts())
# =============================================================================

# Sample ids of the Hanover counts object, without rebuilding the count matrix.
counts_sample_ids <- function(path) {
  if (!file.exists(path)) {
    stop("[mIHC] Hanover counts object not found: ", path,
         "\nSet RNA_MIHC_REQUIRE_RNASEQ=0 to skip the RNA-seq restriction.")
  }
  obj <- readRDS(path)
  if (is.matrix(obj)) return(colnames(obj))
  
  df <- as.data.frame(obj, check.names = FALSE, stringsAsFactors = FALSE)
  first_as_numeric <- suppressWarnings(as.numeric(as.character(df[[1]])))
  remaining_numeric <- vapply(
    df[, -1, drop = FALSE],
    function(z) all(!is.na(suppressWarnings(as.numeric(as.character(z))))),
    logical(1)
  )
  if (anyNA(first_as_numeric) && all(remaining_numeric)) {
    colnames(df)[-1]
  } else {
    colnames(df)
  }
}

load_hanover_sample_clusters <- function() {
  message("Loading clusters: ", CLUSTER_FILE)
  ca <- readr::read_csv(CLUSTER_FILE, show_col_types = FALSE, progress = FALSE)
  stopifnot(all(c("PatientID", "Cluster") %in% colnames(ca)))
  ca <- ca |>
    dplyr::transmute(
      PatientID = as.character(PatientID),
      Cluster   = as.character(Cluster)
    ) |>
    dplyr::filter(!is.na(PatientID), PatientID != "",
                  !is.na(Cluster), Cluster != "") |>
    dplyr::distinct(PatientID, .keep_all = TRUE)
  
  message("Loading Hanover ID map: ", HANOVER_IDS_XLSX)
  ids <- if (grepl("\\.csv$", HANOVER_IDS_XLSX, ignore.case = TRUE)) {
    readr::read_csv(HANOVER_IDS_XLSX, show_col_types = FALSE, progress = FALSE)
  } else {
    readxl::read_excel(HANOVER_IDS_XLSX)
  }
  stopifnot(all(c(COL_FMI, COL_RNASEQ) %in% colnames(ids)))
  
  sc <- ids |>
    dplyr::transmute(
      patient_id = as.character(.data[[COL_FMI]]),
      sample     = as.character(.data[[COL_RNASEQ]])
    ) |>
    dplyr::left_join(ca, by = c("patient_id" = "PatientID")) |>
    dplyr::filter(!is.na(sample), sample != "",
                  !is.na(Cluster), Cluster != "") |>
    dplyr::transmute(sample = sample, patient_id = patient_id, cluster = Cluster) |>
    dplyr::distinct(sample, .keep_all = TRUE)
  
  if (MIHC_REQUIRE_RNASEQ) {
    keep <- counts_sample_ids(HANOVER_COUNTS_RDS)
    sc <- sc |> dplyr::filter(sample %in% keep)
  }
  
  message("Hanover samples with a cluster: ", nrow(sc))
  sc
}


# =============================================================================
# STEP 5: PAIRWISE BRACKETS + LAYOUT  (verbatim from 07_mihc_v4.R)
# =============================================================================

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
    # Anchor brackets just above the BOXES (upper whiskers), not above far
    # outliers, so one extreme value cannot push the stack off the panel.
    ustats <- sapply(levels(grp), function(cl) {
      v <- sub$proportion[grp == cl]
      if (length(v) < 1) return(NA_real_)
      grDevices::boxplot.stats(v)$stats[5]
    })
    lstats <- sapply(levels(grp), function(cl) {
      v <- sub$proportion[grp == cl]
      if (length(v) < 1) return(NA_real_)
      grDevices::boxplot.stats(v)$stats[1]
    })
    wtop <- max(ustats, na.rm = TRUE)
    wbot <- min(c(lstats, 0), na.rm = TRUE)
    box_range <- max(wtop - wbot, .Machine$double.eps)
    # Full data range incl. outliers: this is what actually sets the y-axis when
    # outliers are drawn, so spacing must be computed against it.
    data_max <- max(sub$proportion, na.rm = TRUE)
    data_min <- min(c(sub$proportion, 0), na.rm = TRUE)
    kept_pairs <- facet_all[keep, , drop = FALSE]
    kept_pairs <- kept_pairs[order(
      if (metric == "padj") kept_pairs$padj else kept_pairs$p), ]
    kept_pairs$rank <- seq_len(nrow(kept_pairs))   # 1 = closest to the boxes
    kept_pairs$wtop <- wtop
    kept_pairs$box_range <- box_range
    kept_pairs$data_max <- data_max
    kept_pairs$data_min <- data_min
    # Selection follows `metric`; the LABEL always shows the BH-adjusted p.
    kept_pairs$label <- paste0("p_adj=", fmt_p(kept_pairs$padj))
    sig_rows[[length(sig_rows) + 1]] <- kept_pairs
  }
  list(
    sig = if (length(sig_rows)) do.call(rbind, sig_rows) else NULL,
    all = if (length(all_rows)) do.call(rbind, all_rows) else NULL
  )
}

layout_brackets <- function(sig, panel_h_in, s_min_in, cluster_lv,
                            top_pad = 0.9, fig = "", default_size = 2.4) {
  if (is.null(sig)) return(list(draw = NULL, blank = NULL))
  a <- s_min_in / panel_h_in
  parts <- split(sig, list(sig$Cell_Type, sig$Area), drop = TRUE)
  draw <- do.call(rbind, lapply(parts, function(g) {
    g <- g[order(g$rank), , drop = FALSE]
    ov <- mihc_facet_override(fig, g$Cell_Type[1], g$Area[1])
    
    # (1) drop specific bracket ranks in this facet, then renumber.
    if (!is.null(ov$drop)) {
      g <- g[!(g$rank %in% ov$drop), , drop = FALSE]
      if (nrow(g) == 0) return(NULL)
      g$rank <- seq_len(nrow(g))
    }
    
    # (2) per-facet label size.
    g$.size <- if (!is.null(ov$size)) ov$size else default_size
    
    # (3) y-positions: constant PHYSICAL gap between consecutive brackets.
    spacing_step <- function(gap_mult) {
      k  <- nrow(g); kp <- k * gap_mult + top_pad
      amax <- g$data_max[1]; amin <- g$data_min[1]
      rng  <- amax - amin
      if (!is.finite(rng) || rng <= 0) rng <- g$box_range[1]
      step1 <- a * rng * gap_mult                    # R1: fits under outliers
      if (g$wtop[1] + step1 * kp <= amax) {
        step1
      } else {
        denom <- 1 - a * kp                          # R2: stack tops the axis
        if (denom > 0) a * (g$wtop[1] - amin) * gap_mult / denom
        else rng * gap_mult / kp                     # guard: panel too short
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
# STEP 6: LOAD + RESHAPE
# =============================================================================

sample_clusters <- load_hanover_sample_clusters()

message("Loading Hanover mIHC proportions...")
loaded <- load_hanover_mihc_data(sample_clusters)
data        <- loaded$data
feature_map <- loaded$feature_map

# one row per (patient x Area x Cell_Type) proportion value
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

kept <- long |>
  dplyr::filter(
    Area %in% MIHC_PLOT_POSITIONS,
    !norm_key(Cell_Type) %in% norm_key(MIHC_HIDE_CELLTYPES),
    is.finite(proportion)
  ) |>
  dplyr::mutate(
    Cluster = ifelse(cluster %in% names(CLASS_NAMES), CLASS_NAMES[cluster], cluster),
    Area    = factor(Area, levels = MIHC_PLOT_POSITIONS),
    panel   = dplyr::case_when(
      norm_key(Cell_Type) %in% norm_key(PANEL_2C_ORDER) ~ "2c",
      norm_key(Cell_Type) %in% norm_key(PANEL_2D_ORDER) ~ "2d",
      TRUE                                              ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(panel))

if (nrow(kept) == 0) {
  stop("[mIHC] nothing left to plot after filtering positions / cell types.")
}

# warn about requested cell types that are absent from the data
all_present <- unique(norm_key(kept$Cell_Type))
for (lbl in c("2c", "2d")) {
  wanted <- if (lbl == "2c") PANEL_2C_ORDER else PANEL_2D_ORDER
  miss   <- wanted[!norm_key(wanted) %in% all_present]
  if (length(miss) > 0) {
    warning(sprintf("[mIHC] %s cell types not found in data: %s",
                    lbl, paste(miss, collapse = ", ")))
  }
}

order_celltypes <- function(present, desired) {
  present_u <- unique(present)
  kp <- norm_key(present_u)
  ordered <- unlist(lapply(desired, function(d) present_u[kp == norm_key(d)]))
  c(ordered, setdiff(present_u, ordered))
}

cluster_level_order <- c(unname(CLASS_NAMES),
                         setdiff(unique(kept$Cluster), unname(CLASS_NAMES)))
cluster_level_order <- cluster_level_order[cluster_level_order %in% kept$Cluster]


# =============================================================================
# STEP 7: BOXPLOT BUILDER  (rows = Cell_Type, columns = Area)
# =============================================================================

draw_mihc_boxplot <- function(df, title, stem, desired_order, fig_key) {
  if (nrow(df) == 0) {
    message("[mIHC] no cell types for '", stem, "'; skipping.")
    return(invisible(NULL))
  }
  df$Cluster <- factor(df$Cluster, levels = cluster_level_order)
  
  # rows follow the requested display order; strip LABELS get "+" appended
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
  
  brk <- pairwise_brackets(df, MIHC_PAIR_CUT, MIHC_PAIR_METRIC)
  if (!is.null(brk$all)) {
    readr::write_csv(brk$all,
                     file.path(out_dir, paste0(stem, "_pairwise_wilcox.csv")))
  }
  
  top_pad <- 0.9
  n_celltypes <- nlevels(df$Cell_Type)
  panel_h <- ROW_HEIGHT
  lay <- layout_brackets(brk$sig, panel_h, MIHC_BRACKET_GAP_IN,
                         levels(df$Cluster), top_pad,
                         fig = fig_key, default_size = MIHC_BRACKET_SIZE)
  n_sig <- if (is.null(lay$draw)) 0L else nrow(lay$draw)
  
  # Outlier display: whole figure via MIHC_HIDE_OUTLIERS, single markers via
  # MIHC_HIDE_OUTLIER_CELLTYPES. Markers whose outliers are hidden are drawn as
  # a SEPARATE layer with outliers = FALSE, so only their row's free y scale is
  # freed from the far points; the boxes themselves are identical.
  hide_out <- fig_key %in% MIHC_HIDE_OUTLIERS
  hide_rows <- hide_out |
    (norm_key(as.character(df$Cell_Type)) %in% norm_key(MIHC_HIDE_OUTLIER_CELLTYPES))
  
  df_shown  <- df[!hide_rows, , drop = FALSE]
  df_hidden <- df[hide_rows, , drop = FALSE]
  
  message(sprintf("  outliers hidden for: %s",
                  if (nrow(df_hidden) == 0) "none" else
                    paste(levels(droplevels(df_hidden$Cell_Type)), collapse = ", ")))
  
  box_layers <- list()
  if (nrow(df_shown) > 0) {
    box_layers <- c(box_layers, list(
      geom_boxplot(data = df_shown, outlier.size = 0.6, lwd = 0.35, alpha = 0.85)
    ))
  }
  if (nrow(df_hidden) > 0) {
    box_layers <- c(box_layers, list(
      geom_boxplot(data = df_hidden, outliers = FALSE, lwd = 0.35, alpha = 0.85)
    ))
  }
  
  p <- ggplot(df, aes(x = Cluster, y = proportion, fill = Cluster)) +
    box_layers +
    facet_grid(Cell_Type ~ Area, scales = "free_y", switch = "y") +
    scale_fill_manual(values = cluster_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = title, x = NULL, y = "Cell proportion", fill = LEGEND_TITLE) +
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
    # label size may vary per facet, and stat_pvalue_manual takes one size per
    # call -> one layer per distinct size.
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
  
  fig_height <- max(4, 1.2 + panel_h * n_celltypes)
  ggsave_both(file.path(out_dir, paste0(stem, ".png")),
              plot = p, width = FIG_WIDTH_IN, height = fig_height,
              dpi = FIG_DPI, limitsize = FALSE)
  message(sprintf(" -> %s.png / .eps / .csv  (%d cell types x %d areas, %d brackets)",
                  stem, n_celltypes, nlevels(df$Area), n_sig))
  invisible(p)
}


# =============================================================================
# STEP 8: DRAW PANELS 2C / 2D
# =============================================================================

message("\nDrawing figures...")

draw_mihc_boxplot(
  dplyr::filter(kept, panel == "2c"),
  "mIHC PDL1 co-expression across clusters (Hanover)",
  "Supplementary_Figure_2C_mIHC_PDL1_coexpression",
  PANEL_2C_ORDER,
  fig_key = "2c"
)

draw_mihc_boxplot(
  dplyr::filter(kept, panel == "2d"),
  "mIHC checkpoint co-expression across clusters (Hanover)",
  "Supplementary_Figure_2D_mIHC_checkpoint_coexpression",
  PANEL_2D_ORDER,
  fig_key = "2d"
)

message("\nDone. Outputs written to: ", out_dir)