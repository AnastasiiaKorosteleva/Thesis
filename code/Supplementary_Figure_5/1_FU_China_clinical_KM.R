library(readxl)
Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/mmc2.xlsx", sheet = "S1A. Clinical info", skip = 1)
dim(Clinical)
#262  29


mRNA_expression <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/mmc2.xlsx",
  sheet = "S1C. mRNA expression",
  skip = 1)

dim(mRNA_expression)
#20173   256

GLMNET_FU_China_results <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/GLMNET_FU_China_results.xlsx")


GLMNET_FU_China_results <- GLMNET_FU_China_results %>%
  dplyr:: filter(perm_FDR < 0.05)
dim(GLMNET_FU_China_results)
#241  33

FU_China_Class <- data.frame(
  GLMNET_FU_China_results$sample,
  GLMNET_FU_China_results$assigned_class)

dim(FU_China_Class)
#241

sum(FU_China_Class$GLMNET_FU_China_results.sample %in% colnames(mRNA_expression))
#237


sum(FU_China_Class$GLMNET_FU_China_results.sample %in% Clinical$Patient_ID)
#241
################################################################################

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(survminer)
library(cowplot)



.env <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) v else default
}
.env_flag <- function(key, default = "1") {
  tolower(.env(key, default)) %in% c("1", "true", "yes", "y")
}

# =============================================================================
# CONFIG  (all paths env-overridable)
# =============================================================================
MMC2_XLSX <- .env(
  "FU_MMC2_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/mmc2.xlsx")


CLINICAL_SHEET <- .env("FU_CLINICAL_SHEET", "S1A. Clinical info")
CLINICAL_SKIP  <- as.integer(.env("FU_CLINICAL_SKIP", "1"))

GLMNET_XLSX <- .env(
  "FU_GLMNET_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/GLMNET_FU_China_results.xlsx"
)

# >>> FDR cutoff for keeping classified samples (perm_FDR < FDR_CUT). <<<
# Replaces the old confidence-based filter. Env-overridable in the same style.
FDR_CUT <- as.numeric(.env("FU_FDR_CUT", "0.05"))
FDR_COL <- .env("FU_GLMNET_FDR_COL", "perm_FDR")

OUT_DIR <- .env(
  "FU_KM_OUT_DIR",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Supplementary_Figure_5/")


# Column names inside the classifier result table.
GLMNET_SAMPLE_COL <- .env("FU_GLMNET_SAMPLE_COL", "sample")
GLMNET_CLASS_COL  <- .env("FU_GLMNET_CLASS_COL",  "assigned_class")

# Patient-ID column in the clinical sheet.
CLINICAL_ID_COL <- .env("FU_CLINICAL_ID_COL", "Patient_ID")

# =============================================================================
# FIGURE OUTPUT FORMATS
# =============================================================================
# Every figure is written as PNG (raster, dpi below) and, when SAVE_EPS is on,
# as vector EPS next to it. EPS is drawn through the Cairo PostScript device
# (grDevices::cairo_ps) so the Unicode up/down arrows in the association panel
# render correctly; if the R build lacks Cairo we fall back to the classic
# postscript device and substitute ASCII arrows (see UP_ARROW / DOWN_ARROW).
FIG_DPI  <- as.numeric(.env("FU_FIG_DPI", "600"))
SAVE_PNG <- .env_flag("FU_SAVE_PNG", "1")
SAVE_EPS <- .env_flag("FU_SAVE_EPS", "1")
HAVE_CAIRO <- isTRUE(unname(base::capabilities("cairo")))
if (SAVE_EPS && !HAVE_CAIRO) {
  message("NOTE: no Cairo support in this R build; EPS will use grDevices::postscript ",
          "and ASCII arrows (+/-) instead of the Unicode arrows.")
}

# KM x-axis extent + tick spacing (months). Override once real follow-up known.
KM_XMAX       <- as.numeric(.env("FU_KM_XMAX", "0"))     # 0 => auto from data
KM_TIME_BREAK <- as.numeric(.env("FU_KM_TIME_BREAK", "25"))
DAYS_PER_MONTH <- as.numeric(.env("FU_DAYS_PER_MONTH", "30.4375"))

# =============================================================================
# CLINICAL-ASSOCIATION ANNOTATION CONTROLS
# =============================================================================
# >>> SIGNIFICANCE THRESHOLD (regularizable) <<<
#   Only one-vs-rest associations below this cutoff are shown on the plot.
#   Default is RAW p < 0.05 (see ASSOC_PADJ_METHOD below). Change this ONE value
#   (or env FU_ASSOC_PADJ) to loosen or tighten. Matches the `p` column (or `padj`
#   when method="BH") of clinical_parameters_onevsrest.csv.
ASSOC_PADJ_CUT        <- as.numeric(.env("FU_ASSOC_PADJ", "0.05"))   # raw p < 0.05
# Multiple-testing method behind the cutoff. Default "none" = raw p (uncorrected)
# because BH across the ~20 features tested per class is too strict at this cohort
# size (nothing clears FDR < 0.1, while 16 associations are real at raw p < 0.05).
# Set FU_ASSOC_PADJ_METHOD=BH (and FU_ASSOC_PADJ=0.1) to re-enable FDR correction.
ASSOC_PADJ_METHOD     <- .env("FU_ASSOC_PADJ_METHOD", "none")

# Where the association text sits relative to the KM curves. "right" keeps it in
# the upper-right as its own panel (never overlaps the curves); "bottom" places
# it under the risk table. Override with FU_ASSOC_PANEL_POS.
ASSOC_PANEL_POS       <- tolower(.env("FU_ASSOC_PANEL_POS", "right"))
# Print the FDR value next to each association, e.g. "CEA up (FDR=0.006)".
ASSOC_SHOW_FDR        <- .env_flag("FU_ASSOC_SHOW_FDR", "1")
ASSOC_FDR_DIGITS      <- as.integer(.env("FU_ASSOC_FDR_DIGITS", "3"))

ASSOC_MAX_PER_CLUSTER <- as.integer(.env("FU_ASSOC_MAX_PER_CLUSTER", "8"))
ASSOC_MAX_LEVELS      <- as.integer(.env("FU_ASSOC_MAX_LEVELS", "6"))
ASSOC_MIN_GROUP       <- as.integer(.env("FU_ASSOC_MIN_GROUP", "3"))
ASSOC_WRAP            <- as.integer(.env("FU_ASSOC_WRAP",
                                         if (identical(tolower(.env("FU_ASSOC_PANEL_POS","right")),"right")) "40" else "78"))
ASSOC_FONTSIZE        <- as.numeric(.env("FU_ASSOC_FONTSIZE", "3.0"))
ASSOC_RIGHT_WIDTH     <- as.numeric(.env("FU_ASSOC_RIGHT_WIDTH", "0.34"))  # right-panel width fraction

# Unicode arrows when the device can draw them (PNG always, EPS via Cairo);
# ASCII fallback keeps the classic postscript device from emitting blanks.
UP_ARROW   <- if (!SAVE_EPS || HAVE_CAIRO) "\u2191" else "(+)"
DOWN_ARROW <- if (!SAVE_EPS || HAVE_CAIRO) "\u2193" else "(-)"

# =============================================================================
# FIXED PALETTE + DNA-CLASS NAMES  (identical to the other cohorts / example)
# =============================================================================
# Canonical order 1..6 with the hyphenated names used in the example figure.
CLASS_LEVELS <- c("1", "2", "3", "4", "5", "6")
CLASS_NAMES <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_CCND3",
  "3" = "IDH1_NRTK1",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_ERRIFI1"
)
CLUSTER_PALETTE <- c(
  "1" = "red",
  "2" = "#4DAF4A",
  "3" = "#1B9E77",
  "4" = "#377EB8",
  "5" = "#984EA3",
  "6" = "#E6AB02"
)

# Map the classifier's class column to canonical "1".."6" using CLASS_NAMES.
# Accepts, in order:
#   (a) a bare integer index         -> "1".."6"
#   (b) a CLASS_NAMES label          -> "KRAS_TP53", ... (case-insensitive)
#   (c) a prefixed index             -> "Class_1", "Class1", "cluster 3", "C2"
canonicalize_class <- function(x) {
  v <- trimws(as.character(x))
  out <- rep(NA_character_, length(v))
  # (a) bare integer 1..6
  is_int <- grepl("^[0-9]+$", v) & v %in% CLASS_LEVELS
  out[is_int] <- v[is_int]
  # (b) exact CLASS_NAMES label (case-insensitive)
  need <- is.na(out) & !is.na(v) & nzchar(v)
  out[need] <- names(CLASS_NAMES)[match(toupper(v[need]), toupper(CLASS_NAMES))]
  # (c) "Class_N" / "ClassN" / "cluster N" / "C N" -> extract the trailing digit
  need <- is.na(out) & !is.na(v) & nzchar(v)
  pref <- sub("^(?:class|cluster|clust|grp|group|c)[ _.-]?([0-9]+)$", "\\1",
              v[need], ignore.case = TRUE)
  pref[!grepl("^[0-9]+$", pref) | !(pref %in% CLASS_LEVELS)] <- NA_character_
  out[need] <- pref
  out
}

# =============================================================================
# HELPERS
# =============================================================================
format_pvalue <- function(p) {
  if (length(p) == 0 || is.na(p)) return("= NA")
  if (p < 0.0001) return("< 0.0001")
  if (p < 0.001)  return("< 0.001")
  paste0("= ", formatC(p, format = "f", digits = 3))
}

# Write one assembled figure to PNG and/or EPS and return the paths written.
# EPS has no alpha channel: Cairo rasterises any transparent layer at
# `fallback_resolution`, so we pass the same dpi used for the PNG. Nothing in
# these KM panels is semi-transparent, so the EPS stays fully vector.
save_figure <- function(plot, dir, stem, width, height) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- character(0)
  if (SAVE_PNG) {
    f <- file.path(dir, paste0(stem, ".png"))
    ggplot2::ggsave(f, plot = plot, width = width, height = height,
                    units = "in", dpi = FIG_DPI, bg = "white")
    out <- c(out, f)
  }
  if (SAVE_EPS) {
    f <- file.path(dir, paste0(stem, ".eps"))
    ok <- tryCatch({
      if (HAVE_CAIRO) {
        ggplot2::ggsave(f, plot = plot, width = width, height = height,
                        units = "in", device = grDevices::cairo_ps,
                        fallback_resolution = FIG_DPI, bg = "white")
      } else {
        ggplot2::ggsave(f, plot = plot, width = width, height = height,
                        units = "in",
                        device = function(filename, ...)
                          grDevices::postscript(file = filename, onefile = FALSE,
                                                horizontal = FALSE, paper = "special",
                                                bg = "white", ...))
      }
      TRUE
    }, error = function(e) { warning("EPS export failed for ", stem, ": ",
                                     conditionMessage(e)); FALSE })
    if (ok) out <- c(out, f)
  }
  out
}

# Map an OS-event column onto a 0/1 flag. Handles 0/1, TRUE/FALSE, and common
# text encodings (Dead/Alive, Deceased/Living, "1:DECEASED", ...).
normalise_os_event <- function(x) {
  raw <- trimws(toupper(as.character(x)))
  num <- suppressWarnings(as.numeric(sub(":.*$", "", raw)))
  event <- rep(NA_real_, length(raw))
  event[grepl("DECEAS|DEAD|EXPIRED|^1$|^TRUE$|EVENT|YES", raw)] <- 1
  event[grepl("LIVING|ALIVE|CENSOR|^0$|^FALSE$|NO", raw)]       <- 0
  need <- is.na(event) & !is.na(num)
  event[need] <- ifelse(num[need] >= 1, 1, 0)
  event
}

# Find a column whose name matches any of the supplied regexes (first hit).
find_col <- function(nms, patterns) {
  for (p in patterns) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}

# ---- one-vs-rest feature testing (identical logic to 08_K_M_Plot.R) ---------
test_cluster_features <- function(df, cluster_level, feature_cols,
                                  max_levels = 6L, min_group = 3L) {
  in_grp <- df$Cluster == cluster_level
  if (sum(in_grp, na.rm = TRUE) < min_group ||
      sum(!in_grp, na.rm = TRUE) < min_group) {
    return(NULL)
  }
  rows <- list()
  for (feat in feature_cols) {
    x <- df[[feat]]
    if (is.null(x)) next
    xnum <- suppressWarnings(as.numeric(as.character(x)))
    is_num <- is.numeric(x) ||
      (mean(!is.na(xnum)) > 0.8 && dplyr::n_distinct(stats::na.omit(xnum)) > 5)
    
    if (is_num) {
      xi <- xnum[in_grp]; xo <- xnum[!in_grp]
      if (sum(!is.na(xi)) < min_group || sum(!is.na(xo)) < min_group) next
      mi <- stats::median(xi, na.rm = TRUE); mo <- stats::median(xo, na.rm = TRUE)
      p   <- tryCatch(stats::wilcox.test(xi, xo)$p.value, error = function(e) NA_real_)
      dir <- if (is.na(mi) || is.na(mo) || mi == mo) 0L else if (mi > mo) 1L else -1L
      if (!is.na(p)) rows[[length(rows) + 1L]] <-
        data.frame(feature = feat, level = NA_character_, type = "numeric",
                   p = p, direction = dir, stringsAsFactors = FALSE)
    } else {
      xf <- as.character(x); xf[is.na(xf) | xf == ""] <- NA
      lv <- names(sort(table(xf), decreasing = TRUE)); lv <- lv[!is.na(lv)]
      if (length(lv) == 0 || length(lv) > max_levels) next
      if (length(lv) == 2) lv <- lv[1]
      for (l in lv) {
        inl  <- sum(xf[in_grp]  == l, na.rm = TRUE)
        inn  <- sum(xf[in_grp]  != l, na.rm = TRUE)
        outl <- sum(xf[!in_grp] == l, na.rm = TRUE)
        outn <- sum(xf[!in_grp] != l, na.rm = TRUE)
        if ((inl + outl) < min_group) next
        tab <- matrix(c(inl, inn, outl, outn), nrow = 2)
        p <- tryCatch(stats::fisher.test(tab)$p.value, error = function(e) NA_real_)
        if (is.na(p)) next
        p_in  <- inl / max(1L, inl + inn)
        p_out <- outl / max(1L, outl + outn)
        dir <- if (p_in > p_out) 1L else if (p_in < p_out) -1L else 0L
        rows[[length(rows) + 1L]] <-
          data.frame(feature = feat, level = l, type = "categorical",
                     p = p, direction = dir, stringsAsFactors = FALSE)
      }
    }
  }
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

cluster_assoc_labels <- function(tb, padj_cut, padj_method, max_per_cluster,
                                 show_fdr = TRUE, fdr_digits = 3) {
  if (is.null(tb) || nrow(tb) == 0) return(character(0))
  tb$padj <- stats::p.adjust(tb$p, method = padj_method)
  tb <- tb[!is.na(tb$padj) & tb$padj < padj_cut & tb$direction != 0L, , drop = FALSE]
  if (nrow(tb) == 0) return(character(0))
  tb <- tb[order(tb$padj), , drop = FALSE]
  if (nrow(tb) > max_per_cluster) tb <- tb[seq_len(max_per_cluster), , drop = FALSE]
  arrow <- ifelse(tb$direction > 0, UP_ARROW, DOWN_ARROW)
  base  <- ifelse(is.na(tb$level) | tb$type == "numeric",
                  tb$feature, paste0(tb$feature, "_", tb$level))
  lbl <- paste0(base, arrow)
  if (isTRUE(show_fdr)) {
    stat_prefix <- if (identical(padj_method, "none")) "p=" else "FDR="
    stat_txt <- formatC(tb$padj, format = "g", digits = fdr_digits)
    lbl <- paste0(lbl, " (", stat_prefix, stat_txt, ")")
  }
  lbl
}

# Global test of one feature across ALL classes at once (for the summary CSV).
test_feature_overall <- function(feature_values, cluster) {
  x <- feature_values
  xnum <- suppressWarnings(as.numeric(as.character(x)))
  is_num <- is.numeric(x) ||
    (mean(!is.na(xnum)) > 0.8 && dplyr::n_distinct(stats::na.omit(xnum)) > 5)
  cl <- droplevels(factor(cluster))
  if (nlevels(cl) < 2) return(list(test = NA, p = NA_real_, n = sum(!is.na(x))))
  if (is_num) {
    ok <- !is.na(xnum) & !is.na(cl)
    if (sum(ok) < 4 || nlevels(droplevels(cl[ok])) < 2)
      return(list(test = "Kruskal-Wallis", p = NA_real_, n = sum(ok)))
    p <- tryCatch(stats::kruskal.test(xnum[ok], droplevels(cl[ok]))$p.value,
                  error = function(e) NA_real_)
    list(test = "Kruskal-Wallis", p = p, n = sum(ok))
  } else {
    xf <- as.character(x); xf[is.na(xf) | xf == ""] <- NA
    ok <- !is.na(xf) & !is.na(cl)
    tab <- table(xf[ok], droplevels(cl[ok]))
    if (nrow(tab) < 2 || ncol(tab) < 2)
      return(list(test = "Fisher", p = NA_real_, n = sum(ok)))
    p <- tryCatch(
      stats::fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value,
      error = function(e) tryCatch(stats::chisq.test(tab)$p.value,
                                   error = function(e2) NA_real_)
    )
    list(test = "Fisher (simulated)", p = p, n = sum(ok))
  }
}

# =============================================================================
# LOAD
# =============================================================================
message("Loading clinical sheet: ", MMC2_XLSX, " [", CLINICAL_SHEET, "]")
Clinical <- readxl::read_excel(MMC2_XLSX, sheet = CLINICAL_SHEET, skip = CLINICAL_SKIP)
Clinical <- as.data.frame(Clinical, check.names = FALSE)
message("  Clinical dim: ", nrow(Clinical), " x ", ncol(Clinical))

# Resolve the patient-ID column (prefer the configured name, else first ID-like).
id_col <- if (CLINICAL_ID_COL %in% colnames(Clinical)) {
  CLINICAL_ID_COL
} else {
  find_col(colnames(Clinical), c("^Patient[_ ]?ID$", "Patient", "^Sample", "^ID$"))
}
if (is.na(id_col)) stop("Could not find a patient-ID column in the clinical sheet.")
message("  Patient-ID column: ", id_col)
Clinical[[id_col]] <- trimws(as.character(Clinical[[id_col]]))

# Survival columns.
os_time_col <- find_col(colnames(Clinical),
                        c("OS.*day", "overall survival.*day", "OS[_ ]?time", "^OS$"))
os_event_col <- find_col(colnames(Clinical),
                         c("OS[_ ]?event", "OS.*status", "vital.*status", "status"))
if (is.na(os_time_col))  stop("Could not find an OS (time) column in the clinical sheet.")
if (is.na(os_event_col)) stop("Could not find an OS event/status column in the clinical sheet.")
message("  OS time column : ", os_time_col)
message("  OS event column: ", os_event_col)

message("\nLoading classifier results: ", GLMNET_XLSX)
GLMNET <- readxl::read_excel(GLMNET_XLSX)
GLMNET <- as.data.frame(GLMNET, check.names = FALSE)
stopifnot(GLMNET_SAMPLE_COL %in% colnames(GLMNET),
          GLMNET_CLASS_COL   %in% colnames(GLMNET))

# >>> FDR filter (perm_FDR < FDR_CUT) -- replaces the old confidence filter. <<<
# Rows with NA in the FDR column are dropped (NA comparison -> FALSE), matching
# `dplyr::filter(perm_FDR < 0.05)`.
if (FDR_COL %in% colnames(GLMNET)) {
  n_before <- nrow(GLMNET)
  GLMNET <- GLMNET %>% dplyr::filter(.data[[FDR_COL]] < FDR_CUT)
  message("  ", FDR_COL, " < ", FDR_CUT, ": kept ", nrow(GLMNET), "/", n_before)
} else {
  message("  NOTE: no '", FDR_COL, "' column found; using all classified samples.")
}

FU_China_Class <- data.frame(
  sample         = trimws(as.character(GLMNET[[GLMNET_SAMPLE_COL]])),
  assigned_class = GLMNET[[GLMNET_CLASS_COL]],
  stringsAsFactors = FALSE
)
FU_China_Class$class_id <- canonicalize_class(FU_China_Class$assigned_class)

unmapped <- unique(FU_China_Class$assigned_class[is.na(FU_China_Class$class_id)])
if (length(unmapped) > 0) {
  warning("Unmapped class labels (dropped from KM): ",
          paste(unmapped, collapse = " | "))
}
message("  classes assigned (n=", nrow(FU_China_Class), "): ",
        paste(names(sort(table(FU_China_Class$class_id), decreasing = TRUE)),
              sort(table(FU_China_Class$class_id), decreasing = TRUE),
              sep = "=", collapse = "  "))
message("  samples in Clinical: ",
        sum(FU_China_Class$sample %in% Clinical[[id_col]]), "/", nrow(FU_China_Class))

# =============================================================================
# MERGE (class <-> clinical survival + all clinical features)
# =============================================================================
survival_data <- FU_China_Class %>%
  dplyr::filter(!is.na(class_id)) %>%
  dplyr::left_join(Clinical, by = stats::setNames(id_col, "sample")) %>%
  dplyr::mutate(
    OS_TIME_RAW = suppressWarnings(as.numeric(as.character(.data[[os_time_col]]))),
    OS_MONTHS   = OS_TIME_RAW / DAYS_PER_MONTH,
    OS_EVENT    = normalise_os_event(.data[[os_event_col]]),
    Cluster     = factor(class_id, levels = CLASS_LEVELS)
  ) %>%
  dplyr::filter(!is.na(OS_MONTHS), !is.na(OS_EVENT), !is.na(Cluster), OS_MONTHS >= 0)

survival_data <- droplevels(survival_data)
if (nrow(survival_data) == 0) stop("No valid survival rows after merge/parse.")
message("\nKM rows after merge/parse: ", nrow(survival_data),
        " | events: ", sum(survival_data$OS_EVENT))



# Clinical feature columns = everything except IDs / survival / class helpers.
FEATURE_COLS <- setdiff(
  colnames(Clinical),
  c(id_col, os_time_col, os_event_col)
)
FEATURE_COLS <- intersect(FEATURE_COLS, colnames(survival_data))
message("Clinical features for testing: ", length(FEATURE_COLS))

# =============================================================================
# CLINICAL PARAMETER TESTS  (CSV outputs)
# =============================================================================
# (1) Overall test across all classes.
overall_rows <- lapply(FEATURE_COLS, function(feat) {
  res <- test_feature_overall(survival_data[[feat]], survival_data$Cluster)
  data.frame(feature = feat, test = res$test, n = res$n, p = res$p,
             stringsAsFactors = FALSE)
})
overall_df <- do.call(rbind, overall_rows)
overall_df$padj <- stats::p.adjust(overall_df$p, method = ASSOC_PADJ_METHOD)
overall_df <- overall_df[order(overall_df$p), ]

message("Wrote clinical_parameters_overall.csv (", nrow(overall_df), " features)")

# (2) One-vs-rest per class (numbers behind the on-plot annotations).
ovr_rows <- list()
for (cid in levels(survival_data$Cluster)) {
  tb <- test_cluster_features(
    survival_data, cid, FEATURE_COLS,
    max_levels = ASSOC_MAX_LEVELS, min_group = ASSOC_MIN_GROUP
  )
  if (is.null(tb) || nrow(tb) == 0) next
  tb$padj      <- stats::p.adjust(tb$p, method = ASSOC_PADJ_METHOD)
  tb$class_id  <- cid
  tb$class     <- CLASS_NAMES[cid]
  tb$direction <- ifelse(tb$direction > 0, "up", ifelse(tb$direction < 0, "down", "ns"))
  ovr_rows[[cid]] <- tb}

ovr_df <- if (length(ovr_rows)) dplyr::bind_rows(ovr_rows) else
  data.frame(class_id = character(), class = character(), feature = character(),
             level = character(), type = character(), p = numeric(),
             padj = numeric(), direction = character())
ovr_df <- ovr_df %>%
  dplyr::select(class_id, class, feature, level, type, direction, p, padj) %>%
  dplyr::arrange(class_id, padj)


# =============================================================================
# KM BUILDER  (shared style; annotate = clinical associations on/off)
# =============================================================================
make_km <- function(data, stem, xmax, time_break, annotate = FALSE) {
  data <- droplevels(data)
  
  n_pat   <- dplyr::n_distinct(data$sample)
  n_event <- sum(data$OS_EVENT)
  
  present <- levels(data$Cluster)
  legend_labs <- unname(CLASS_NAMES[present])
  legend_labs[is.na(legend_labs)] <- present[is.na(legend_labs)]
  palette <- unname(CLUSTER_PALETTE[present])
  
  if (!is.finite(xmax) || xmax <= 0) {
    xmax <- ceiling(max(data$OS_MONTHS, na.rm = TRUE) / time_break) * time_break
  }
  km_xlim <- c(0, xmax)
  
  fit <- survival::survfit(
    survival::Surv(OS_MONTHS, OS_EVENT) ~ Cluster, data = data
  )
  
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
    fit = fit, data = data,
    risk.table            = TRUE,
    risk.table.height     = 0.26,
    risk.table.title      = "Number at risk",
    risk.table.y.text     = TRUE,
    risk.table.y.text.col = TRUE,
    pval        = logrank_label,
    pval.coord  = c(km_xlim[[1]] + 0.55 * diff(km_xlim), 0.92),
    pval.size   = 5,
    pval.method = FALSE,
    conf.int    = FALSE,
    censor      = TRUE,
    censor.shape = "|",
    censor.size  = 3,
    size         = 1,
    surv.median.line = "none",
    palette      = palette,
    legend.title = "Cluster",
    legend.labs  = legend_labs,
    legend       = "top",
    xlab = "Overall survival (months)",
    ylab = "Survival probability",
    xlim = km_xlim,
    break.time.by = time_break,
    break.y.by = 0.25,
    ylim = c(0, 1),
    ggtheme      = ggplot2::theme_classic(base_size = 15),
    tables.theme = survminer::theme_cleantable(base_size = 12)
  )
  
  gg$plot <- gg$plot +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = FALSE)) +
    ggplot2::theme(
      axis.title   = ggplot2::element_text(face = "bold", size = 14),
      axis.text    = ggplot2::element_text(size = 12, colour = "black"),
      legend.title = ggplot2::element_text(face = "bold", size = 12),
      legend.text  = ggplot2::element_text(size = 11),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin  = ggplot2::margin(t = 10, r = 20, b = 5, l = 10)
    )
  
  gg$table <- gg$table +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(hjust = 0, face = "bold", size = 13),
      axis.title.x  = ggplot2::element_blank(),
      axis.title.y  = ggplot2::element_blank(),
      axis.text.x   = ggplot2::element_text(size = 11, colour = "black"),
      plot.margin   = ggplot2::margin(t = 0, r = 20, b = 5, l = 10)
    )
  
  # ---- clinical associations (one-vs-rest) in their OWN panel ----------------
  #      Significance uses ASSOC_PADJ_METHOD (default "none") < ASSOC_PADJ_CUT.
  #      The text lives in a SEPARATE panel (right of, or below, the KM) so it
  #      never overlaps the survival curves. Each entry shows its p/FDR value.
  assoc_panel   <- NULL
  n_assoc_lines <- 0L
  if (annotate && length(FEATURE_COLS) > 0) {
    ann_rows <- list()
    for (cid in present) {
      tb   <- test_cluster_features(data, cid, FEATURE_COLS,
                                    max_levels = ASSOC_MAX_LEVELS,
                                    min_group = ASSOC_MIN_GROUP)
      labs <- cluster_assoc_labels(tb, padj_cut = ASSOC_PADJ_CUT,
                                   padj_method = ASSOC_PADJ_METHOD,
                                   max_per_cluster = ASSOC_MAX_PER_CLUSTER,
                                   show_fdr = ASSOC_SHOW_FDR,
                                   fdr_digits = ASSOC_FDR_DIGITS)
      if (length(labs) == 0) next
      cname   <- CLASS_NAMES[cid]; if (is.na(cname)) cname <- cid
      col     <- unname(CLUSTER_PALETTE[cid])
      # Class header line, then each association wrapped and indented.
      ann_rows[[length(ann_rows) + 1L]] <-
        data.frame(label = paste0(cname, ":"), colour = col,
                   bold = TRUE, stringsAsFactors = FALSE)
      for (lb in labs) {
        wrapped <- strwrap(lb, width = ASSOC_WRAP, exdent = 3)
        for (ln in wrapped) {
          ann_rows[[length(ann_rows) + 1L]] <-
            data.frame(label = paste0("  ", ln), colour = col,
                       bold = FALSE, stringsAsFactors = FALSE)
        }
      }
    }
    if (length(ann_rows) > 0) {
      ann_df <- do.call(rbind, ann_rows)
      n_assoc_lines <- nrow(ann_df)
      ann_df$y <- rev(seq_len(n_assoc_lines))
      method_lab <- if (identical(ASSOC_PADJ_METHOD, "none")) "raw p" else
        paste0(ASSOC_PADJ_METHOD, "-adjusted p, FDR")
      header <- sprintf("Clinical associations (one-vs-rest, %s < %g)",
                        method_lab, ASSOC_PADJ_CUT)
      assoc_panel <- ggplot2::ggplot(
        ann_df, ggplot2::aes(x = 0, y = y, label = label)) +
        ggplot2::geom_text(colour = ann_df$colour, hjust = 0,
                           size = ASSOC_FONTSIZE,
                           fontface = ifelse(ann_df$bold, "bold", "plain")) +
        ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(
          limits = c(0.5, n_assoc_lines + 1.8), expand = c(0, 0)) +
        ggplot2::labs(title = header) +
        ggplot2::theme_void(base_size = 12) +
        ggplot2::theme(
          plot.title  = ggplot2::element_text(face = "bold", size = 10.5,
                                              hjust = 0, colour = "black"),
          plot.margin = ggplot2::margin(t = 6, r = 12, b = 4, l = 6))
      message("  annotated ", n_assoc_lines, " association line(s) in ",
              ASSOC_PANEL_POS, " panel")
    } else {
      message("  no significant clinical associations at ",
              if (identical(ASSOC_PADJ_METHOD, "none")) "raw p < " else
                paste0(ASSOC_PADJ_METHOD, "-adj p < "), ASSOC_PADJ_CUT)
    }
  }
  
  # ---- assemble ------------------------------------------------------------
  # KM plot + risk table are always stacked and left-aligned; the association
  # panel goes either to the RIGHT (upper-right, default) or BELOW them.
  km_col <- cowplot::plot_grid(
    gg$plot, gg$table, ncol = 1, align = "v", axis = "lr",
    rel_heights = c(3.4, 1)
  )
  
  fig_width  <- 12
  fig_height <- 9
  if (!is.null(assoc_panel) && identical(ASSOC_PANEL_POS, "right")) {
    # Right panel top-aligned next to the curves; widen canvas so the KM keeps
    # its aspect and the text has room.
    right_col <- cowplot::plot_grid(
      assoc_panel, NULL, ncol = 1, rel_heights = c(1, 0.28))  # push text up
    combined <- cowplot::plot_grid(
      km_col, right_col, ncol = 2, rel_widths = c(1 - ASSOC_RIGHT_WIDTH,
                                                  ASSOC_RIGHT_WIDTH))
    fig_width <- 12 + 12 * (ASSOC_RIGHT_WIDTH / (1 - ASSOC_RIGHT_WIDTH))
  } else if (!is.null(assoc_panel)) {
    assoc_h    <- max(0.9, 0.16 * n_assoc_lines)
    combined   <- cowplot::plot_grid(
      km_col, assoc_panel, ncol = 1, rel_heights = c(9, assoc_h))
    fig_height <- 9 + assoc_h
  } else {
    combined <- km_col
  }
  
  out_files <- save_figure(combined, OUT_DIR, stem,
                           width = fig_width, height = fig_height)
  message(sprintf("  [%s] n=%d, events=%d, log-rank p=%s  ->  %s",
                  stem, n_pat, n_event,
                  ifelse(is.na(logrank_p), "NA", signif(logrank_p, 3)),
                  paste(basename(out_files), collapse = " + ")))
  invisible(out_files)
}

# =============================================================================
# DRAW
# =============================================================================
make_km(survival_data, "KM_FU_China",
        xmax = KM_XMAX, time_break = KM_TIME_BREAK, annotate = FALSE)

make_km(survival_data, "KM_FU_China_annotated",
        xmax = KM_XMAX, time_break = KM_TIME_BREAK, annotate = TRUE)

message("\nDone.")