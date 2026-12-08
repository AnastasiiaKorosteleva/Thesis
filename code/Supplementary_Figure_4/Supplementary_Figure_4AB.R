#!/usr/bin/env Rscript
# =============================================================================
# Supplementary Figure 4  --  panels A and B
#
#   Panel 4A : NTP leak-free 5-fold CV, balanced accuracy per parameter set
#              (heatmap N_TOP x distance)   [source: build_signature.R]
#   Panel 4B : Supervised methods, 8915 CV accuracy vs AACR FDR-significance
#              (grouped bars)               [source: CMSCaller_NTP.R, PART 2]
#
# PLOT-ONLY: both panels are drawn from the summary tables the analysis scripts
# already wrote, so nothing is recomputed here (no CMScaller / sda / pamr /
# glmnet / permutations). Run build_signature.R and CMSCaller_NTP.R first.
#
# Run with:  Rscript Supplementary_Figure_4AB.R
#
# Outputs (PNG + EPS at 600 dpi, into OUT_DIR):
#   Supplementary_Figure_4A_NTP_cv_balacc_grid.png / .eps
#   Supplementary_Figure_4B_supervised_summary.png / .eps
# =============================================================================


library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)


.env <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) v else default
}

# ---- Inputs ----------------------------------------------------------------
# The analysis scripts have been run with different out_dir values over time, so
# every input is looked up by BASENAME in each folder of SF4_IN_DIRS, in order,
# and the first hit wins. Add or reorder folders freely (comma-separated).
SF4_IN_DIRS <- trimws(strsplit(.env(
  "SF4_IN_DIRS",
  paste(
    paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
           "Stratification_paper_final/data"),
    paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
           "pyNBS_development/Classificator/AACR_validation"),
    paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
           "Stratification_paper_final/Supplementary_Figure_4/AACR_validation"),
    sep = ","
  )
), ",", fixed = TRUE)[[1]])
SF4_IN_DIRS <- sub("/+$", "", SF4_IN_DIRS[nzchar(SF4_IN_DIRS)])

# First existing <dir>/<basename>, or NA if none of the folders has it.
find_input <- function(basename) {
  cand <- file.path(SF4_IN_DIRS, basename)
  hit <- cand[file.exists(cand)]
  if (length(hit)) hit[[1]] else NA_character_
}

# ---- Output ----------------------------------------------------------------
OUT_DIR <- .env(
  "SF4_OUT_DIR",
  paste0(
    "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
    "Stratification_paper_final/code/Supplementary_Figure_4/"
  )
)
FIG_DPI <- as.numeric(.env("SF4_DPI", "600"))



# Save a plot as PNG + matching vector EPS (cairo_ps when available).
ggsave_both <- function(stem, plot, width, height, dpi = FIG_DPI) {
  png_path <- file.path(OUT_DIR, paste0(stem, ".png"))
  eps_path <- file.path(OUT_DIR, paste0(stem, ".eps"))
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, bg = "white")
  eps_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_ps else "eps"
  ggplot2::ggsave(eps_path, plot = plot, width = width, height = height,
                  device = eps_device, fallback_resolution = dpi, bg = "white")
  message("  -> ", png_path)
  message("  -> ", eps_path)
}


# =============================================================================
# PANEL 4A -- NTP leak-free 5-fold CV, balanced accuracy per parameter set
# =============================================================================

load_cv_summary <- function() {
  csv <- find_input("NTP_cv_5fold_summary.csv")
  if (!is.na(csv)) {
    message("Panel 4A source: ", csv)
    return(readr::read_csv(csv, show_col_types = FALSE, progress = FALSE))
  }

  rds <- find_input("NTP_cv_5fold.rds")
  if (!is.na(rds)) {
    message("Panel 4A source: ", rds, " (summary element)")
    return(as.data.frame(readRDS(rds)$summary))
  }

  stop("Panel 4A: neither NTP_cv_5fold_summary.csv nor NTP_cv_5fold.rds found in:\n",
       paste0("  - ", SF4_IN_DIRS, collapse = "\n"))
}

ntp_cv_summary <- load_cv_summary()
stopifnot(all(c("N_TOP", "DISTANCE", "cv_balanced_accuracy") %in%
                names(ntp_cv_summary)))

message("Panel 4A: ", nrow(ntp_cv_summary), " parameter sets; best bal. acc = ",
        sprintf("%.4f", max(ntp_cv_summary$cv_balanced_accuracy, na.rm = TRUE)))

p_grid <- ggplot(ntp_cv_summary,
                 aes(factor(N_TOP), DISTANCE, fill = cv_balanced_accuracy)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f", cv_balanced_accuracy)), size = 3.2) +
  scale_fill_gradient(low = "#fff7ec", high = "#b30000", name = "bal. acc") +
  labs(title = "NTP leak-free 5-fold CV (8915)",
       subtitle = "balanced accuracy per parameter set",
       x = "N_TOP", y = "distance") +
  theme_bw(base_size = 12)

ggsave_both("Supplementary_Figure_4A_NTP_cv_balacc_grid", p_grid,
            width = 7, height = 5)


# =============================================================================
# PANEL 4B -- supervised methods: CV accuracy vs AACR FDR-significance
# =============================================================================

load_supervised_summary <- function() {
  csv <- find_input("PART2_supervised_summary.csv")
  if (!is.na(csv)) {
    message("Panel 4B source: ", csv)
    return(readr::read_csv(csv, show_col_types = FALSE, progress = FALSE))
  }

  xlsx <- find_input("PART2_supervised_summary.xlsx")
  if (!is.na(xlsx) && requireNamespace("readxl", quietly = TRUE)) {
    message("Panel 4B source: ", xlsx, " (sheet supervised_summary)")
    return(readxl::read_excel(xlsx, sheet = "supervised_summary"))
  }

  rds <- find_input("PART2_supervised.rds")
  if (!is.na(rds)) {
    message("Panel 4B source: ", rds, " (summary element)")
    return(as.data.frame(readRDS(rds)$summary))
  }

  stop("Panel 4B: none of PART2_supervised_summary.csv / ",
       "PART2_supervised_summary.xlsx / PART2_supervised.rds was found in:\n",
       paste0("  - ", SF4_IN_DIRS, collapse = "\n"),
       "\nRun make_PART2_supervised_summary.R (or PART 2 of CMSCaller_NTP.R) ",
       "to compute it. The panel is NOT drawn from transcribed numbers.")
}

supervised_summary <- as.data.frame(load_supervised_summary())
stopifnot(all(c("method", "balanced_accuracy", "pct_FDR_significant") %in%
                names(supervised_summary)))

# CMSCaller_NTP.R multiplies balanced_accuracy by 100 before writing the CSV.
# Accept either scale: rescale only if the column is still a 0-1 fraction.
if (max(supervised_summary$balanced_accuracy, na.rm = TRUE) <= 1) {
  supervised_summary$balanced_accuracy <- supervised_summary$balanced_accuracy * 100
  message("Panel 4B: balanced_accuracy was a 0-1 fraction; rescaled to percent.")
}

sm_long <- supervised_summary %>%
  dplyr::select(method, balanced_accuracy, pct_FDR_significant) %>%
  tidyr::pivot_longer(-method, names_to = "metric", values_to = "value")

message("Panel 4B: ", dplyr::n_distinct(sm_long$method), " methods (",
        paste(sort(unique(sm_long$method)), collapse = ", "), ")")

p_bar <- ggplot(sm_long, aes(reorder(method, value), value, fill = metric)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = ifelse(metric == "balanced_accuracy",
                               sprintf("%.3f", value),
                               sprintf("%.1f%%", value))),
            position = position_dodge(width = 0.9), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(balanced_accuracy = "#2166ac",
                               pct_FDR_significant = "#b30000"),
                    labels = c("balanced acc (8915 CV)", "% FDR-signif (AACR)")) +
  labs(title = "Supervised methods: 8915 CV accuracy vs AACR FDR-significance",
       x = NULL, y = NULL, fill = NULL) +
  theme_bw(base_size = 12)

ggsave_both("Supplementary_Figure_4B_supervised_summary", p_bar,
            width = 7.5, height = 5)

message("\n[DONE] Supplementary Figure 4 panels A/B written to ", OUT_DIR)
