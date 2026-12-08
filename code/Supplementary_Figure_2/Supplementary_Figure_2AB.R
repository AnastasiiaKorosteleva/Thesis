#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure 2  --  per-cohort Kaplan-Meier overall survival
#
#   Panel 2A : Hanover cohort  (PatID starts with "ORD-")
#   Panel 2B : Canada  cohort  (PatID starts with "LBR-")
# =============================================================================

library(readr)
library(dplyr)
library(ggplot2)
library(survminer)
library(cowplot)


# =============================================================================
# STEP 1: CONFIG (paths, cluster names, axis extents)
# =============================================================================

.env <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) v else default
}

# All inputs are read from the paper's data/ folder; the figures are written
# into this panel's code/ folder. A trailing slash on DATA_DIR is tolerated.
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

CLINICAL_FILE <- .env(
  "RNA_CLINICAL_FILE",
  file.path(DATA_DIR, "Combined_clinical.csv")
)

OUT_DIR <- .env(
  "RNA_FIGURE_OUT_DIR",
  paste0(
    "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
    "Stratification_paper_final/code/Supplementary_Figure_2/"
  )
)

# Fail early and clearly if an input moved.
missing_inputs <- c(CLUSTER_FILE, CLINICAL_FILE)
missing_inputs <- missing_inputs[!file.exists(missing_inputs)]
if (length(missing_inputs) > 0) {
  stop("Input file(s) not found:\n", paste0("  - ", missing_inputs, collapse = "\n"))
}

FIG_DPI <- as.numeric(.env("RNA_FIGURE_DPI", "600"))

# Panel geometry in inches: curve panel on top, number-at-risk table below.
FIG_W         <- 12
KM_PANEL_H    <- 6.6
TABLE_PANEL_H <- 1.9

K_VALUE <- as.integer(.env("RNA_K", "6"))

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Fixed palette + cluster gene names (identical across all figures) ------
CLUSTER_PALETTE <- c(
  "red", "#4DAF4A", "#1B9E77", "#377EB8", "#984EA3",
  "#E6AB02", "lightblue", "#A65628", "#F781BF", "#999999"
)
names(CLUSTER_PALETTE) <- as.character(seq_along(CLUSTER_PALETTE))

# Keyed by the BARE cluster id "1".."6" (never "Class_N"): the keys are matched
# against levels(Cluster), which carry bare ids.
CLASS_NAMES <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_TERT",
  "3" = "IDH1_ARID1A",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_PBRM1"
)

# Put the gene names on the curves/legend. FALSE falls back to "Cluster 1"...
USE_CLASS_NAMES <- tolower(.env("RNA_KM_USE_CLASS_NAMES", "1")) %in%
  c("1", "true", "yes", "y")

# Prefix each legend entry with "Cluster N: " (plot-facing wording is always
# "Cluster", never "class").
SHOW_CLUSTER_NUMBER <- tolower(.env("RNA_KM_SHOW_CLUSTER_NUMBER", "1")) %in%
  c("1", "true", "yes", "y")

LEGEND_TITLE <- "Cluster"

# ---- Per-cohort x-axis extent (months) --------------------------------------
# The two cohorts have very different follow-up, so each KM gets its own
# x-limit and tick spacing. Hanover runs long (220 months); Canada is short.
HANOVER_XMAX <- as.numeric(.env("RNA_KM_XMAX_HANOVER", "220"))
CANADA_XMAX  <- as.numeric(.env("RNA_KM_XMAX_CANADA",  "60"))
HANOVER_TIME_BREAK <- as.numeric(.env("RNA_KM_TIME_BREAK_HANOVER", "24"))
CANADA_TIME_BREAK  <- as.numeric(.env("RNA_KM_TIME_BREAK_CANADA",  "12"))

# ---- Position of the log-rank p label ---------------------------------------
# Relative coordinates inside the curve panel: c(fraction of the x-axis,
# fraction of the y-axis). The label is left-aligned at that point, so
# c(0.60, 0.98) puts it in the TOP-RIGHT corner and c(0.01, 0.02) in the
# bottom-left one. Hanover sits top-right because the long tail of the curves
# runs along the bottom of that panel.
PVAL_POS_HANOVER <- c(0.60, 0.98)
PVAL_POS_CANADA  <- c(0.01, 0.02)

# ---- Known patient-ID mismatches (cluster file vs clinical table) -----------
# Two patients lack the "C_" prefix in the cluster-assignment file. They are not
# ORD-/LBR- patients, so they do not enter either panel, but the join is kept
# honest and the unmatched-ID diagnostic stays meaningful.
PATID_FIXES <- c(
  "D6R9UW" = "C_D6R9UW",
  "TKX8RH" = "C_TKX8RH"
)


# =============================================================================
# STEP 2: HELPERS
# =============================================================================

# Save a ggplot to BOTH .png and a matching vector .eps (cairo_ps when the R
# build supports cairo, so transparency in the KM confidence bands is kept).
ggsave_both <- function(png_path, plot, width, height, dpi = FIG_DPI, ...) {
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, ...)
  
  eps_path   <- sub("\\.png$", ".eps", png_path)
  eps_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_ps else "eps"
  
  ggplot2::ggsave(eps_path, plot = plot, width = width, height = height,
                  device = eps_device, fallback_resolution = dpi, ...)
  
  invisible(c(png_path, eps_path))
}

format_pvalue <- function(p) {
  if (length(p) == 0 || is.na(p)) return("= NA")
  if (p < 0.001) return("< 0.001")
  paste0("= ", formatC(p, format = "f", digits = 3))
}

# Map OS_STATUS to a 0/1 event flag. Handles "1:DECEASED"/"0:LIVING",
# "DECEASED"/"ALIVE", "Dead"/"Alive", TRUE/FALSE, and bare 0/1.
normalise_os_event <- function(x) {
  raw <- trimws(toupper(as.character(x)))
  num <- suppressWarnings(as.numeric(sub(":.*$", "", raw)))  # leading "1:" etc.
  event <- rep(NA_real_, length(raw))
  event[grepl("DECEAS|DEAD|EXPIRED|^1$|^TRUE$|EVENT", raw)] <- 1
  event[grepl("LIVING|ALIVE|CENSOR|^0$|^FALSE$", raw)]      <- 0
  # Fall back to the numeric prefix where the text was uninformative.
  event[is.na(event) & !is.na(num)] <- ifelse(num[is.na(event) & !is.na(num)] >= 1, 1, 0)
  event
}

# Legend labels for the clusters present in one cohort.
make_legend_labs <- function(present_numbers) {
  if (!USE_CLASS_NAMES) {
    return(paste0("Cluster ", present_numbers))
  }
  
  nm <- unname(CLASS_NAMES[present_numbers])
  nm[is.na(nm)] <- ""
  
  out <- ifelse(
    nzchar(nm),
    if (SHOW_CLUSTER_NUMBER) paste0("Cluster ", present_numbers, ": ", nm) else nm,
    paste0("Cluster ", present_numbers)
  )
  
  unname(out)
}

# Read the cluster assignments and standardise to PatID / cluster.
load_clusters <- function(path) {
  ca <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE)
  
  id_col <- intersect(c("PatientID", "PatID", "Patient_ID", "...1"), names(ca))[1]
  cl_col <- intersect(c("Cluster", "cluster"), names(ca))[1]
  
  if (is.na(id_col) || is.na(cl_col)) {
    stop("Cluster file must contain an ID column and a Cluster column: ", path)
  }
  
  tibble::tibble(
    PatID   = trimws(as.character(ca[[id_col]])),
    cluster = trimws(as.character(ca[[cl_col]]))
  ) |>
    dplyr::filter(!is.na(PatID), PatID != "", !is.na(cluster), cluster != "") |>
    dplyr::distinct(PatID, .keep_all = TRUE)
}


# =============================================================================
# STEP 3: LOAD + MERGE (clusters <-> clinical survival)
# =============================================================================

message("Loading cluster assignments: ", CLUSTER_FILE)
clusters <- load_clusters(CLUSTER_FILE)

message("Loading clinical table: ", CLINICAL_FILE)
clinical <- readr::read_csv(CLINICAL_FILE, show_col_types = FALSE, progress = FALSE)

id_col <- intersect(c("PatID", "PatientID", "Patient_ID", "...1"), names(clinical))[1]
if (is.na(id_col)) stop("Clinical file has no recognisable patient-ID column.")
if (id_col != "PatID") clinical <- dplyr::rename(clinical, PatID = dplyr::all_of(id_col))
clinical$PatID <- trimws(as.character(clinical$PatID))

req <- c("OS_STATUS", "OS_MONTHS")
missing <- setdiff(req, names(clinical))
if (length(missing) > 0) stop("Clinical file missing survival columns: ",
                              paste(missing, collapse = ", "))

# Apply the known ID fixes before the join.
fix_hits <- clusters$PatID %in% names(PATID_FIXES)
clusters$PatID[fix_hits] <- unname(PATID_FIXES[clusters$PatID[fix_hits]])
message("Applied ", sum(fix_hits), " patient-ID fix(es) to the cluster assignments.")

unmatched_ids <- setdiff(clusters$PatID, clinical$PatID)
if (length(unmatched_ids) > 0) {
  message("Cluster IDs with no clinical row (n = ", length(unmatched_ids), "): ",
          paste(utils::head(unmatched_ids, 20L), collapse = ", "))
}

# Only the survival columns are needed: the figure carries no clinical
# annotation.
survival_data <- clusters |>
  dplyr::left_join(
    clinical |> dplyr::select(PatID, OS_STATUS, OS_MONTHS),
    by = "PatID"
  ) |>
  dplyr::mutate(
    OS_MONTHS = suppressWarnings(as.numeric(as.character(OS_MONTHS))),
    OS_EVENT  = normalise_os_event(OS_STATUS),
    Cluster   = factor(cluster, levels = as.character(seq_len(K_VALUE)))
  ) |>
  dplyr::filter(!is.na(OS_MONTHS), !is.na(OS_EVENT), !is.na(Cluster), OS_MONTHS >= 0)

if (nrow(survival_data) == 0) stop("No valid survival rows after merge/parse.")


# =============================================================================
# STEP 4: KM BUILDER (one cohort -> one panel, shared style)
# =============================================================================

make_km <- function(data, cohort_name, stem, xmax, time_break,
                    pval_pos = c(0.01, 0.02)) {
  data <- droplevels(data)
  km_xlim <- c(0, xmax)
  
  n_pat   <- dplyr::n_distinct(data$PatID)
  n_event <- sum(data$OS_EVENT)
  
  present_numbers <- levels(data$Cluster)              # e.g. "1","3","4"
  legend_labs <- make_legend_labs(present_numbers)
  palette     <- unname(CLUSTER_PALETTE[present_numbers])
  
  fit <- survival::survfit(
    survival::Surv(OS_MONTHS, OS_EVENT) ~ Cluster,
    data = data
  )
  
  # Global log-rank across the clusters present in this cohort.
  logrank_p <- NA_real_
  if (nlevels(data$Cluster) >= 2 && n_event > 0) {
    lr <- survival::survdiff(
      survival::Surv(OS_MONTHS, OS_EVENT) ~ Cluster, data = data
    )
    df <- length(lr$n) - 1L
    logrank_p <- stats::pchisq(lr$chisq, df = df, lower.tail = FALSE)
  }
  logrank_label <- paste0("Log-rank p ", format_pvalue(logrank_p))
  
  gg <- survminer::ggsurvplot(
    fit  = fit,
    data = data,
    risk.table            = TRUE,
    risk.table.height     = 0.24,
    risk.table.title      = "Number at risk",
    risk.table.y.text     = TRUE,
    risk.table.y.text.col = TRUE,
    pval        = logrank_label,
    pval.coord  = c(km_xlim[[1]] + pval_pos[[1]] * diff(km_xlim), pval_pos[[2]]),
    pval.size   = 5,
    pval.method = FALSE,
    conf.int    = FALSE,
    censor      = TRUE,
    censor.shape = "|",
    censor.size  = 3,
    size         = 1,
    surv.median.line = "none",
    palette      = palette,
    legend.title = LEGEND_TITLE,
    legend.labs  = legend_labs,
    legend       = "right",
    xlab = "Overall survival (months)",
    ylab = "Overall survival probability",
    xlim = km_xlim,
    break.time.by = time_break,
    break.y.by = 0.25,
    ylim = c(0, 1),
    ggtheme      = ggplot2::theme_classic(base_size = 15),
    tables.theme = survminer::theme_cleantable(base_size = 12),
    title = paste0(
      "Kaplan-Meier overall survival: ", cohort_name,
      "\nPatients included: n = ", n_pat
    )
  )
  
  gg$plot <- gg$plot +
    ggplot2::theme(
      plot.title   = ggplot2::element_text(hjust = 0.5, face = "bold", size = 17),
      axis.title   = ggplot2::element_text(face = "bold", size = 14),
      axis.text    = ggplot2::element_text(size = 12, colour = "black"),
      legend.title = ggplot2::element_text(face = "bold", size = 12),
      legend.text  = ggplot2::element_text(size = 11),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin  = ggplot2::margin(t = 10, r = 20, b = 5, l = 10)
    )
  
  gg$table <- gg$table +
    ggplot2::theme(
      plot.title   = ggplot2::element_text(hjust = 0, face = "bold", size = 13),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_text(size = 11, colour = "black"),
      plot.margin  = ggplot2::margin(t = 0, r = 20, b = 5, l = 10)
    )
  
  combined <- cowplot::plot_grid(
    gg$plot, gg$table,
    ncol = 1, align = "v", axis = "lr",
    rel_heights = c(KM_PANEL_H, TABLE_PANEL_H)
  )
  
  out_png <- file.path(OUT_DIR, paste0(stem, ".png"))
  ggsave_both(
    out_png, plot = combined,
    width = FIG_W, height = KM_PANEL_H + TABLE_PANEL_H,
    units = "in", dpi = FIG_DPI, bg = "white"
  )
  
  message(sprintf("  [%s] n=%d, events=%d, log-rank p=%s  ->  %s (+ .eps)",
                  cohort_name, n_pat, n_event,
                  ifelse(is.na(logrank_p), "NA", signif(logrank_p, 3)), out_png))
  
  invisible(out_png)
}


# =============================================================================
# STEP 5: SPLIT BY PatID PREFIX + DRAW PANELS 2A / 2B
# =============================================================================

hanover <- survival_data |> dplyr::filter(grepl("^ORD-", PatID))
canada  <- survival_data |> dplyr::filter(grepl("^LBR-", PatID))

message("\nHanover (ORD-) rows: ", nrow(hanover),
        " | Canada (LBR-) rows: ", nrow(canada))

# ---- Panel 2A: Hanover ------------------------------------------------------
if (nrow(hanover) == 0) {
  warning("No Hanover (ORD-) patients matched; skipping panel 2A.")
} else {
  make_km(
    hanover, "Hanover cohort", "Supplementary_Figure_2A_KM_Hanover",
    xmax = HANOVER_XMAX, time_break = HANOVER_TIME_BREAK,
    pval_pos = PVAL_POS_HANOVER
  )
}

# ---- Panel 2B: Canada -------------------------------------------------------
if (nrow(canada) == 0) {
  warning("No Canada (LBR-) patients matched; skipping panel 2B.")
} else {
  make_km(
    canada, "Canada cohort", "Supplementary_Figure_2B_KM_Canada",
    xmax = CANADA_XMAX, time_break = CANADA_TIME_BREAK,
    pval_pos = PVAL_POS_CANADA
  )
}

message("\n[DONE] Supplementary Figure 2 panels A/B written to ", OUT_DIR)