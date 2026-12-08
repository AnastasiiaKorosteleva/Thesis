#!/usr/bin/env Rscript
# =============================================================================
# 00_common_rnaseq.R
#
# Shared machinery for the RNA-seq cross-cohort (Hanover + Canada) figures.
# Sourced by every 0x_*.R figure script. Holds:
#   - libraries, config/paths, .env helpers
#   - counts prep, one-vs-rest DESeq2, log-normalised expression
#   - cross-cohort UNIFY logic (shared row set/order; Hallmark fixed order;
#     PROGENy WNT<->p53 swap; optional Hallmark row deletion)
#   - PLAIN ComplexHeatmap drawing (no owner-block boxes, no gaps) + PNG writer
#   - pipeline helpers: prepare_pipeline(), assemble_panels()
#
# Analysis is ALWAYS per-cohort on its own data; only the DISPLAY (rows drawn
# and their order) is shared so Hanover/Canada read side by side.
# =============================================================================

library(readr)
library(dplyr)
library(tidyr)
library(readxl)
library(DESeq2)
library(clusterProfiler)
library(msigdbr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(progeny)

set.seed(123)



HAVE_DIGEST     <- requireNamespace("digest", quietly = TRUE)
HAVE_APEGLM     <- requireNamespace("apeglm", quietly = TRUE)
HAVE_ASHR       <- requireNamespace("ashr", quietly = TRUE)
HAVE_PROGENY    <- requireNamespace("progeny", quietly = TRUE)
HAVE_MCPCOUNTER <- requireNamespace("MCPcounter", quietly = TRUE)
HAVE_XCELL2     <- requireNamespace("xCell2", quietly = TRUE)



.env <- function(key, default) {
  value <- Sys.getenv(key)
  if (nzchar(value)) value else default
}

.env_flag <- function(key, default = "1") {
  tolower(.env(key, default)) %in% c("1", "true", "yes", "y")
}


# =============================================================================
# DUAL-FORMAT FIGURE SAVING (PNG + EPS)
# -----------------------------------------------------------------------------
# Every figure is written in BOTH .png (raster, res 240/300) and .eps (vector).
# EPS uses the cairo_ps device when the R build supports cairo, so alpha /
# transparency (jitter points, KM confidence bands) is preserved; otherwise it
# falls back to the base postscript() device.
# =============================================================================

# Draw a base-graphics figure (via draw_fn) into an .eps file next to `png_path`.
save_eps_base <- function(png_path, width, height, draw_fn) {
  eps_path <- sub("\\.png$", ".eps", png_path)
  if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_ps(eps_path, width = width, height = height,
                        fallback_resolution = 300)
  } else {
    grDevices::setEPS()
    grDevices::postscript(eps_path, width = width, height = height,
                          horizontal = FALSE, onefile = FALSE, paper = "special")
  }
  draw_fn()
  grDevices::dev.off()
  eps_path
}

# ggsave a plot to BOTH png_path and the matching .eps (cairo_ps if available).
ggsave_both <- function(png_path, plot, width, height, dpi = 300, ...) {
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, ...)
  eps_path <- sub("\\.png$", ".eps", png_path)
  eps_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_ps else "eps"
  ggplot2::ggsave(eps_path, plot = plot, width = width, height = height,
                  device = eps_device, ...)
  invisible(c(png_path, eps_path))
}


# =============================================================================
# CONFIG
# =============================================================================
# =============================================================================

CLUSTER_FILE <- .env(
  "RNA_CLUSTER_FILE",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/cluster_assignments_alpha_0_5_K_6.csv"
)

HANOVER_COUNTS_RDS <- .env(
  "HANOVER_COUNTS_RDS",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/all.patients.raw.gene.counts.Rds"
)
HANOVER_IDS_XLSX <- .env(
  "HANOVER_IDS_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/IDs.xlsx"
)
COL_FMI    <- .env("RNA_COL_FMI", "FMI_Order_ID")
COL_RNASEQ <- .env("RNA_COL_RNASEQ", "PatID_RNAseq")

CANADA_COUNTS_RDS <- .env(
  "CANADA_COUNTS_RDS",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/lcm.patients.raw.gene.counts.canada.Rds"
)

OUT_DIR <- .env(
  "RNA_FIGURE_OUT_DIR",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_4"
)
CACHE_DIR <- file.path(OUT_DIR, "cache")
TAG <- .env("RNA_TAG", "alpha_0_5_K_6")

# ---- Core analysis ----------------------------------------------------------
PADJ_CUT               <- as.numeric(.env("RNA_PADJ", "0.05"))
SCORE_PADJ_CUT         <- as.numeric(.env("RNA_SCORE_PADJ", "0.05"))
MIN_COUNT              <- as.integer(.env("RNA_MIN_COUNT", "10"))
MIN_GSEA_GENES         <- as.integer(.env("RNA_MIN_GSEA_GENES", "100"))
MIN_GS_SIZE            <- as.integer(.env("RNA_MIN_GS_SIZE", "10"))
MAX_GS_SIZE            <- as.integer(.env("RNA_MAX_GS_SIZE", "500"))
TOP_PATHWAYS_PER_CLASS <- as.integer(.env("RNA_TOP_GSEA", "5"))
GSEA_RANK              <- .env("RNA_GSEA_RANK", "stat")
SHRINK_PREF            <- .env("RNA_SHRINK", "apeglm")
FORCE_RECOMPUTE        <- .env_flag("RNA_FORCE", "0")

# ---- PROGENy ---------------------------------------------------------------
DO_PROGENY   <- .env_flag("RNA_PROGENY", "1")
PROGENY_TOP  <- as.integer(.env("RNA_PROGENY_TOP", "100"))

# ---- Deconvolution ----------------------------------------------------------
DO_XCELL2    <- .env_flag("RNA_XCELL2", "1")
DO_MCP       <- .env_flag("RNA_MCP", "1")
XCELL2_REF   <- .env("RNA_XCELL2_REF", "LM22.xCell2Ref")
TOP_DECONV_CELLTYPES <- as.integer(.env("RNA_TOP_DECONV", "0"))

# ---- Hanover mIHC -----------------------------------------------------------
DO_MIHC <- .env_flag("RNA_MIHC", "1")
HANOVER_MIHC_PANEL_TWO_RDS <- .env(
  "HANOVER_MIHC_PANEL_TWO_RDS",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/panel_two_raw_data_prop.rds"
)
HANOVER_MIHC_PANEL_ONE_RDS <- .env(
  "HANOVER_MIHC_PANEL_ONE_RDS",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/panel_one_raw_data_prop.rds"
)
MIHC_PANEL_TWO_ID_COL <- .env("MIHC_PANEL_TWO_ID_COL", "PatID")
MIHC_PANEL_ONE_ID_COL <- .env("MIHC_PANEL_ONE_ID_COL", "PatID.y")
# Match the supplied code exactly: Liver participates in BH correction, but is
# omitted from the displayed heatmap.
MIHC_TEST_POSITIONS <- trimws(strsplit(
  .env("RNA_MIHC_TEST_POSITIONS", "Core,Stroma,Margin,Liver"),
  ",",
  fixed = TRUE
)[[1]])
MIHC_PLOT_POSITIONS <- trimws(strsplit(
  .env("RNA_MIHC_PLOT_POSITIONS", "Core,Stroma,Margin"),
  ",",
  fixed = TRUE
)[[1]])
MIHC_MIN_GROUP_N <- as.integer(.env("RNA_MIHC_MIN_GROUP_N", "1"))
MIHC_RAW_P_CUT <- as.numeric(.env("RNA_MIHC_RAW_P", "0.05"))
MIHC_RAW_P_STRONG_CUT <- as.numeric(.env("RNA_MIHC_RAW_P_STRONG", "0.01"))
MIHC_PADJ_CUT <- as.numeric(.env("RNA_MIHC_PADJ", "0.05"))
MIHC_SIGNIFICANT_ONLY <- .env_flag("RNA_MIHC_SIGNIFICANT_ONLY", "1")
TOP_MIHC_CELLTYPES <- as.integer(.env("RNA_TOP_MIHC_CELLTYPES", "0"))

MIHC_EXCLUDE_DISCOVERY <- c(
  "CD3-/AE13-/CD34-",
  "CD3-/AE13-/CD34-/TIGIT+",
  "CD3-/AE13-/CD34-/CTLA4+"
)
MIHC_EXCLUDE_PLOT <- c(
  "Total_PDL1",
  "AE1_3",
  "Immune_cells",
  "PDL1_pos_IC"
)

# ---- Figure look ------------------------------------------------------------
ROW_FONTSIZE       <- as.numeric(.env("RNA_ROW_FONTSIZE", "8"))
ROW_WRAP           <- as.integer(.env("RNA_ROW_WRAP", "34"))
HEAT_Z_CAP         <- as.numeric(.env("RNA_HEAT_ZCAP", "1.5"))
FIGURE_WIDTH_IN    <- as.numeric(.env("RNA_FIG_WIDTH", "16"))
FIGURE_MIN_HEIGHT  <- as.numeric(.env("RNA_FIG_MIN_HEIGHT", "9"))
ROW_HEIGHT_IN      <- as.numeric(.env("RNA_ROW_HEIGHT_IN", "0.16"))
COLUMN_GAP_MM      <- as.numeric(.env("RNA_COLUMN_GAP_MM", "5"))
PANEL_GAP_MM       <- as.numeric(.env("RNA_PANEL_GAP_MM", "4"))

# Hallmark / Progeny owner-block emphasis.
BLOCK_OUTLINE_LWD  <- as.numeric(.env("RNA_BLOCK_LWD", "2.2"))
BLOCK_ROW_GAP_MM   <- as.numeric(.env("RNA_BLOCK_GAP_MM", "2.4"))

# Original-style mIHC panel sizing.
MIHC_ROW_HEIGHT_IN <- as.numeric(.env("RNA_MIHC_ROW_HEIGHT_IN", "0.22"))
MIHC_MIN_HEIGHT_IN <- as.numeric(.env("RNA_MIHC_MIN_HEIGHT_IN", "4.2"))

GENE_ID_TYPE <- .env("RNA_GENE_ID_TYPE", "SYMBOL")
if (GENE_ID_TYPE != "SYMBOL") {
  stop(
    "This script expects HGNC gene symbols in rownames(counts). ",
    "Set RNA_GENE_ID_TYPE=SYMBOL or convert the row names before running."
  )
}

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


# ---- Shared-row visualisation (added in rewrite) ----------------------------
# Each cohort is ALWAYS analysed independently on its own data. The only thing
# shared across cohorts is the VISUALISATION: which pathways/features appear and
# their vertical order, so Hanover and Canada heatmaps are row-aligned and can
# be read side by side. Row selection/order are decided by SIGNIFICANCE ALONE
# (each cohort's own BH-adjusted p) -- no value pooling, no averaging, no
# cross-cohort correction. Colours, stars, and per-row owner cells are each
# cohort's own.
#   UNIFY_COHORTS = TRUE  -> shared row set + order (most significant in both
#                            cohorts first); figures still drawn per cohort.
#   UNIFY_COHORTS = FALSE -> fully independent figures (each cohort picks its
#                            own rows and order); no row alignment.
UNIFY_COHORTS <- .env_flag("RNA_UNIFY_COHORTS", "1")
# Cohorts whose significance is combined to CHOOSE the shared row set/order.
UNIFY_COHORT_NAMES <- trimws(strsplit(
  .env("RNA_UNIFY_COHORT_NAMES", "Hanover,Canada"), ",", fixed = TRUE
)[[1]])
# Minimum number of cohorts a feature must be significant in to be shown.
#   2 = must be significant in BOTH cohorts ("most sign for both", strictest);
#   1 = significant in EITHER cohort (union, more rows). Default 1.
UNIFY_SELECT_MIN_COHORTS <- as.integer(.env("RNA_UNIFY_MIN_COHORTS", "1"))
# Width (inches) of a single standalone A/B/C/D panel figure.
PANEL_FIG_WIDTH_IN <- as.numeric(.env("RNA_PANEL_FIG_WIDTH", "9"))


# ---- Cross-cohort figure sizing --------------------------------------------
CROSS_COHORT_WIDTH_IN      <- as.numeric(.env("RNA_CROSS_COHORT_WIDTH", "13.5"))
CROSS_COHORT_MIN_HEIGHT_IN <- as.numeric(.env("RNA_CROSS_COHORT_MIN_HEIGHT", "5.2"))
CROSS_COHORT_ROW_HEIGHT_IN <- as.numeric(.env("RNA_CROSS_COHORT_ROW_HEIGHT", "0.19"))
CROSS_COHORT_GAP_MM        <- as.numeric(.env("RNA_CROSS_COHORT_GAP_MM", "5"))

# ---- UNIFORM CELL SIZE across all three figures ------------------------------
# The complaint: the coloured squares came out different sizes in A/B/STIM.
# Root cause: ComplexHeatmap stretched the heatmap body to fill whatever canvas
# height it was given, so cell size = canvas / n_rows and changed per figure.
#
# Fix: fix the CELL itself to a physical square (mm). Every cell is then
# identical across all figures regardless of row/column count, and the PNG
# canvas is SIZED FROM the cells (n_cells x CELL_SIZE_MM + fixed overhead for
# headers, titles, row labels, legend). Do NOT also pass fixed_width/height --
# those force stretching again. All knobs are env-overridable.
CELL_SIZE_MM <- as.numeric(.env("RNA_CELL_SIZE_MM", "6"))   # square cell side

# Fixed non-heatmap overhead (mm) used to derive the canvas from the cells.
CANVAS_ROWLABEL_MM  <- as.numeric(.env("RNA_CANVAS_ROWLABEL_MM",  "72"))  # left row labels
CANVAS_LEGEND_MM    <- as.numeric(.env("RNA_CANVAS_LEGEND_MM",    "40"))  # right heatmap legend
CANVAS_TOP_MM       <- as.numeric(.env("RNA_CANVAS_TOP_MM",       "14"))  # figure title strip
CANVAS_BOTTOM_MM    <- as.numeric(.env("RNA_CANVAS_BOTTOM_MM",    "24"))  # bottom legend strip
# ---- Class-header formatting (defined before CANVAS_HEADER_MM uses it) ------
CLASS_HEADER_FONTSIZE  <- as.numeric(.env("RNA_CLASS_HEADER_FONTSIZE", "7"))
CLASS_HEADER_ROT       <- as.numeric(.env("RNA_CLASS_HEADER_ROT", "90"))
# Draw the class NAME inside each coloured header block? Default OFF: the blocks
# are plain colour swatches and the class identity is read from the cluster
# legend. Set RNA_CLASS_HEADER_SHOW_LABELS=1 to restore the in-box text.
CLASS_HEADER_SHOW_LABELS <- tolower(.env("RNA_CLASS_HEADER_SHOW_LABELS", "0")) %in%
  c("1", "true", "yes", "y")
# Header strip height (mm). Short by default now that it holds no text; if you
# turn labels back on, raise this (e.g. 30) so the text fits.
CLASS_HEADER_HEIGHT_MM <- as.numeric(.env(
  "RNA_CLASS_HEADER_HEIGHT_MM",
  if (CLASS_HEADER_SHOW_LABELS) "30" else "6"
))

# class-header block + column-title strip. Follows the header height so a short
# (textless) header doesn't leave a large empty gap; ~10 mm reserved for the
# per-cohort column title above the blocks.
CANVAS_HEADER_MM    <- as.numeric(.env("RNA_CANVAS_HEADER_MM",
                                       as.character(CLASS_HEADER_HEIGHT_MM + 10)))

# ---- Hallmark / PROGENy display-only overrides -----------------------------
# PROGENy: swap DISPLAY positions of WNT and p53 (values/analysis unchanged).
PROGENY_SWAP_WNT_P53 <- .env_flag("RNA_PROGENY_SWAP_WNT_P53", "1")
# Hallmark: when TRUE, drop the listed pathways from the DISPLAY only.
DELETE_HALLMARK <- .env_flag("RNA_DELETE_HALLMARK", "0")
delete_hallmark <- c(
  "INTERFERON ALPHA RESPONSE", "MYC TARGETS V2", "E2F TARGETS",
  "BILE ACID METABOLISM", "ANGIOGENESIS", "PROTEIN SECRETION"
)

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# =============================================================================
# GENERAL HELPERS
# =============================================================================
make_key <- function(...) {
  payload <- list(...)
  if (HAVE_DIGEST) {
    digest::digest(payload, algo = "xxhash64")
  } else {
    paste0(
      vapply(
        payload,
        function(x) paste0(format(x), collapse = "|"),
        character(1)
      ),
      collapse = "#"
    ) |> substr(1, 500)
  }
}

matrix_fingerprint <- function(x) {
  x <- as.matrix(x)
  if (HAVE_DIGEST) {
    return(digest::digest(x, algo = "xxhash64"))
  }
  
  # Fallback is deliberately compact. Install digest for exact cache keys.
  make_key(
    dim(x), rownames(x), colnames(x),
    sum(x, na.rm = TRUE),
    colSums(x, na.rm = TRUE),
    head(rowSums(x, na.rm = TRUE), 100),
    tail(rowSums(x, na.rm = TRUE), 100)
  )
}

cache_get <- function(path, key) {
  if (FORCE_RECOMPUTE || !file.exists(path)) return(NULL)
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(obj) || !identical(obj$key, key)) return(NULL)
  message("  [cache] hit: ", basename(path))
  obj$value
}

cache_put <- function(path, key, value) {
  saveRDS(
    list(key = key, value = value, saved_at = Sys.time()),
    path
  )
  message("  [cache] saved: ", basename(path))
  invisible(value)
}

prepare_count_matrix <- function(x, dataset_name) {
  if (is.matrix(x) && is.numeric(x)) {
    count_matrix <- x
  } else {
    count_df <- as.data.frame(
      x,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    
    if (ncol(count_df) < 2) {
      stop(dataset_name, ": count object has fewer than two columns.")
    }
    
    first_as_numeric <- suppressWarnings(
      as.numeric(as.character(count_df[[1]]))
    )
    remaining_numeric <- vapply(
      count_df[, -1, drop = FALSE],
      function(z) {
        all(!is.na(suppressWarnings(as.numeric(as.character(z)))))
      },
      logical(1)
    )
    first_column_is_gene_id <- anyNA(first_as_numeric) && all(remaining_numeric)
    
    if (first_column_is_gene_id) {
      gene_ids <- as.character(count_df[[1]])
      if (anyNA(gene_ids) || any(gene_ids == "")) {
        stop(dataset_name, ": first column has missing/empty gene IDs.")
      }
      rownames(count_df) <- make.unique(gene_ids)
      count_df <- count_df[, -1, drop = FALSE]
    }
    
    count_df[] <- lapply(
      count_df,
      function(z) suppressWarnings(as.numeric(as.character(z)))
    )
    count_matrix <- as.matrix(count_df)
  }
  
  storage.mode(count_matrix) <- "double"
  if (is.null(rownames(count_matrix))) {
    stop(dataset_name, ": no gene names in rownames.")
  }
  if (is.null(colnames(count_matrix))) {
    stop(dataset_name, ": no sample IDs in colnames.")
  }
  if (anyNA(count_matrix)) {
    stop(dataset_name, ": NA values after numeric conversion.")
  }
  if (any(count_matrix < 0)) {
    stop(dataset_name, ": negative count values.")
  }
  
  rownames(count_matrix) <- make.unique(as.character(rownames(count_matrix)))
  round(count_matrix)
}

sort_cluster_levels <- function(x) {
  x <- unique(as.character(x))
  if (all(grepl("^[0-9]+$", x))) {
    as.character(sort(as.integer(x)))
  } else {
    sort(x)
  }
}

class_labels <- function(cluster_order) {
  ids <- as.character(cluster_order)
  labels <- CLASS_NAMES[ids]
  missing <- is.na(labels)
  labels[missing] <- paste("Cluster", ids[missing])
  unname(labels)
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

wrap_labels <- function(x, width = ROW_WRAP) {
  vapply(
    x,
    function(label) paste(strwrap(label, width = width), collapse = "\n"),
    character(1)
  )
}

row_z_score <- function(mat) {
  mat <- as.matrix(mat)
  if (nrow(mat) == 0 || ncol(mat) == 0) return(mat)
  
  out <- t(vapply(
    seq_len(nrow(mat)),
    function(i) {
      row <- as.numeric(mat[i, ])
      mu <- mean(row, na.rm = TRUE)
      sigma <- stats::sd(row, na.rm = TRUE)
      if (!is.finite(sigma) || sigma == 0) {
        rep(0, length(row))
      } else {
        z <- (row - mu) / sigma
        z[!is.finite(z)] <- 0
        z
      }
    },
    numeric(ncol(mat))
  ))
  
  dimnames(out) <- dimnames(mat)
  out
}

cap_matrix <- function(mat, limit) {
  mat[mat > limit] <- limit
  mat[mat < -limit] <- -limit
  mat
}

contrast_text_colours <- function(colours) {
  rgb <- grDevices::col2rgb(colours)
  luminance <- 0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  ifelse(luminance > 160, "black", "white")
}

shrink_lfc <- function(dds, coef_name, pref = SHRINK_PREF) {
  if (pref == "none") return(NULL)
  
  order_try <- switch(
    pref,
    apeglm = c("apeglm", "ashr", "normal"),
    ashr   = c("ashr", "apeglm", "normal"),
    normal = c("normal", "ashr"),
    c("apeglm", "ashr", "normal")
  )
  
  for (method in order_try) {
    if (method == "apeglm" && !HAVE_APEGLM) next
    if (method == "ashr" && !HAVE_ASHR) next
    
    result <- tryCatch(
      {
        if (method == "ashr") {
          DESeq2::lfcShrink(
            dds,
            contrast = c("group", "target", "rest"),
            type = "ashr",
            quiet = TRUE
          )
        } else {
          DESeq2::lfcShrink(
            dds,
            coef = coef_name,
            type = method,
            quiet = TRUE
          )
        }
      },
      error = function(e) {
        message(
          "    lfcShrink(", method, ") failed: ",
          conditionMessage(e)
        )
        NULL
      }
    )
    
    if (!is.null(result)) {
      attr(result, "shrink_method") <- method
      return(result)
    }
  }
  
  NULL
}

clean_sample_clusters <- function(sample_clusters, counts, dataset_name) {
  required <- c("sample", "cluster")
  if (!all(required %in% colnames(sample_clusters))) {
    stop(dataset_name, ": sample_clusters must contain sample and cluster.")
  }
  
  keep <- intersect(c("sample", "cluster", "patient_id"), colnames(sample_clusters))
  out <- sample_clusters |>
    dplyr::select(dplyr::all_of(keep)) |>
    dplyr::mutate(
      sample = as.character(sample),
      cluster = as.character(cluster),
      patient_id = if ("patient_id" %in% keep) {
        as.character(patient_id)
      } else {
        as.character(sample)
      }
    ) |>
    dplyr::filter(
      !is.na(sample), sample != "",
      !is.na(cluster), cluster != "",
      sample %in% colnames(counts)
    ) |>
    dplyr::distinct(sample, .keep_all = TRUE)
  
  if (nrow(out) < 6) {
    stop(dataset_name, ": fewer than six matched RNA-seq samples.")
  }
  
  cluster_order <- sort_cluster_levels(out$cluster)
  out$cluster <- factor(out$cluster, levels = cluster_order)
  out <- out |> dplyr::arrange(cluster, sample)
  
  list(sample_clusters = out, cluster_order = cluster_order)
}

run_one_vs_rest_de <- function(counts, sample_clusters, dataset_name) {
  cleaned <- clean_sample_clusters(sample_clusters, counts, dataset_name)
  sample_clusters <- cleaned$sample_clusters
  cluster_order <- cleaned$cluster_order
  
  counts <- counts[, sample_clusters$sample, drop = FALSE]
  counts <- counts[rowSums(counts) >= MIN_COUNT, , drop = FALSE]
  mode(counts) <- "integer"
  
  if (nrow(counts) < MIN_GSEA_GENES) {
    stop(dataset_name, ": too few genes after count filtering.")
  }
  
  key <- make_key(
    dataset_name,
    TAG,
    MIN_COUNT,
    PADJ_CUT,
    SHRINK_PREF,
    matrix_fingerprint(counts),
    sample_clusters$sample,
    as.character(sample_clusters$cluster)
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("DE_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("\n", dataset_name)
  message("  matched RNA-seq samples: ", nrow(sample_clusters))
  message(
    "  cluster sizes: ",
    paste(
      names(table(sample_clusters$cluster)),
      as.integer(table(sample_clusters$cluster)),
      sep = "=",
      collapse = "  "
    )
  )
  message("  genes after rowSum >= ", MIN_COUNT, ": ", nrow(counts))
  
  de_tables <- vector("list", length(cluster_order))
  names(de_tables) <- cluster_order
  
  for (cluster_id in cluster_order) {
    message("  [DESeq2] cluster ", cluster_id, " vs rest")
    
    group <- factor(
      ifelse(sample_clusters$cluster == cluster_id, "target", "rest"),
      levels = c("rest", "target")
    )
    
    if (sum(group == "target") < 2 || sum(group == "rest") < 2) {
      stop(
        dataset_name,
        ": cluster ", cluster_id,
        " lacks enough target/rest samples."
      )
    }
    
    col_data <- data.frame(
      group = group,
      row.names = sample_clusters$sample,
      check.names = FALSE
    )
    
    dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = counts,
      colData = col_data,
      design = ~ group
    )
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
    
    result <- DESeq2::results(
      dds,
      contrast = c("group", "target", "rest"),
      alpha = PADJ_CUT
    )
    result_df <- as.data.frame(result)
    result_df$Gene <- rownames(result_df)
    result_df$Cluster <- cluster_id
    
    shrunk <- shrink_lfc(dds, "group_target_vs_rest")
    if (!is.null(shrunk)) {
      shrunk_df <- as.data.frame(shrunk)
      result_df$log2FoldChange_shrunk <- shrunk_df[
        rownames(result_df),
        "log2FoldChange"
      ]
      result_df$shrink_method <- attr(shrunk, "shrink_method")
    } else {
      result_df$log2FoldChange_shrunk <- NA_real_
      result_df$shrink_method <- "none"
    }
    
    de_tables[[cluster_id]] <- result_df |>
      dplyr::select(
        Cluster, Gene, baseMean, log2FoldChange,
        log2FoldChange_shrunk, lfcSE, stat,
        pvalue, padj, shrink_method
      )
    
    readr::write_csv(
      de_tables[[cluster_id]][
        order(de_tables[[cluster_id]]$padj),
      ],
      file.path(
        OUT_DIR,
        sprintf(
          "DE_%s_class%s_%s.csv",
          dataset_name,
          cluster_id,
          TAG
        )
      )
    )
  }
  
  value <- list(
    de_tables = de_tables,
    cluster_order = cluster_order,
    sample_clusters = sample_clusters,
    filtered_counts = counts
  )
  cache_put(cache_path, key, value)
  value
}

get_log_normalized_expression <- function(
    filtered_counts,
    sample_clusters,
    dataset_name
) {
  counts <- filtered_counts[, sample_clusters$sample, drop = FALSE]
  mode(counts) <- "integer"
  
  key <- make_key(
    "log_normalized",
    dataset_name,
    TAG,
    matrix_fingerprint(counts),
    sample_clusters$sample
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("LOGNORM_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("  [log-normalization] ", dataset_name)
  col_data <- data.frame(
    row.names = colnames(counts),
    intercept = factor(rep("all", ncol(counts)))
  )
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts,
    colData = col_data,
    design = ~ 1
  )
  dds <- DESeq2::estimateSizeFactors(dds)
  normalized_counts <- DESeq2::counts(dds, normalized = TRUE)
  expr <- log2(normalized_counts + 1)
  storage.mode(expr) <- "double"
  
  cache_put(cache_path, key, expr)
}

# =============================================================================
# HALLMARK GENE SETS
# =============================================================================
load_hallmark_sets <- function() {
  hallmark <- tryCatch(
    msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
    error = function(e_new) {
      msigdbr::msigdbr(species = "Homo sapiens", category = "H")
    }
  )
  
  term2gene <- hallmark |>
    dplyr::transmute(term = gs_name, gene = gene_symbol) |>
    dplyr::filter(
      !is.na(term), !is.na(gene), term != "", gene != ""
    ) |>
    dplyr::distinct()
  
  term2name <- term2gene |>
    dplyr::distinct(term) |>
    dplyr::mutate(
      name = tools::toTitleCase(
        gsub("_", " ", sub("^HALLMARK_", "", term))
      )
    )
  
  list(term2gene = term2gene, term2name = term2name)
}

make_ranked_list <- function(de_table, rank_col = "stat") {
  if (!rank_col %in% colnames(de_table)) rank_col <- "stat"
  
  ranked <- de_table |>
    dplyr::filter(
      !is.na(Gene),
      !is.na(.data[[rank_col]]),
      is.finite(.data[[rank_col]])
    ) |>
    dplyr::transmute(ID = Gene, score = .data[[rank_col]]) |>
    dplyr::filter(!is.na(ID), ID != "") |>
    dplyr::group_by(ID) |>
    dplyr::slice_max(order_by = abs(score), n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  
  gene_list <- ranked$score
  names(gene_list) <- ranked$ID
  sort(gene_list, decreasing = TRUE)
}

# =============================================================================
# ANALYSIS RUNNERS (Hallmark GSEA, PROGENy, xCell2, MCP-counter)
# =============================================================================
run_hallmark_gsea <- function(
    de_tables,
    cluster_order,
    dataset_name,
    hallmark_sets
) {
  key <- make_key(
    "hallmark",
    dataset_name,
    TAG,
    GSEA_RANK,
    MIN_GS_SIZE,
    MAX_GS_SIZE,
    vapply(
      cluster_order,
      function(cluster_id) {
        table <- de_tables[[cluster_id]]
        make_key(
          table$Gene,
          table$stat,
          table$log2FoldChange_shrunk
        )
      },
      character(1)
    )
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("GSEA_Hallmark_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  results <- list()
  for (cluster_id in cluster_order) {
    message("  [Hallmark GSEA] ", dataset_name, " cluster ", cluster_id)
    
    rank_col <- if (GSEA_RANK == "lfc_shrunk") {
      "log2FoldChange_shrunk"
    } else {
      "stat"
    }
    gene_list <- make_ranked_list(
      de_tables[[cluster_id]],
      rank_col = rank_col
    )
    
    if (length(gene_list) < MIN_GSEA_GENES) {
      message(
        "    only ", length(gene_list),
        " ranked genes; skipping"
      )
      next
    }
    
    gsea <- tryCatch(
      clusterProfiler::GSEA(
        geneList = gene_list,
        TERM2GENE = hallmark_sets$term2gene,
        TERM2NAME = hallmark_sets$term2name,
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        minGSSize = MIN_GS_SIZE,
        maxGSSize = MAX_GS_SIZE,
        eps = 0,
        verbose = FALSE
      ),
      error = function(e) {
        message("    Hallmark GSEA failed: ", conditionMessage(e))
        NULL
      }
    )
    
    if (is.null(gsea) || nrow(as.data.frame(gsea)) == 0) {
      message("    no Hallmark GSEA results")
      next
    }
    
    result_df <- as.data.frame(gsea)
    result_df$Cluster <- cluster_id
    results[[cluster_id]] <- result_df
  }
  
  cache_put(cache_path, key, results)
}



# =============================================================================
# PROGENy
# =============================================================================

run_progeny_estimate <- function(expr, dataset_name) {
  if (!DO_PROGENY) return(NULL)
  
  key <- make_key(
    "progeny",
    dataset_name,
    TAG,
    PROGENY_TOP,
    matrix_fingerprint(expr)
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("PROGENy_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("  [PROGENy] ", dataset_name)
  scores <- tryCatch(
    progeny::progeny(
      expr = as.matrix(expr),
      scale = TRUE,
      organism = "Human",
      top = PROGENY_TOP,
      perm = 1,
      verbose = FALSE
    ),
    error = function(e) {
      message("  [PROGENy] failed: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(scores)) return(NULL)
  
  # progeny returns samples x pathways; plotting helper expects pathways x samples.
  estimate <- t(as.matrix(scores))
  cache_put(cache_path, key, estimate)
}

# =============================================================================
# xCell2 AND MCP-COUNTER
# =============================================================================

resolve_xcell2_ref <- function(spec) {
  if (exists(spec, envir = .GlobalEnv, inherits = FALSE)) {
    return(get(spec, envir = .GlobalEnv))
  }
  
  if (
    nzchar(spec) &&
    grepl("\\.rds$", spec, ignore.case = TRUE) &&
    file.exists(spec)
  ) {
    return(readRDS(spec))
  }
  
  env <- new.env(parent = emptyenv())
  loaded <- tryCatch(
    {
      utils::data(list = spec, package = "xCell2", envir = env)
      TRUE
    },
    error = function(e) FALSE,
    warning = function(w) FALSE
  )
  
  if (loaded && exists(spec, envir = env, inherits = FALSE)) {
    return(get(spec, envir = env, inherits = FALSE))
  }
  
  NULL
}

run_xcell2_estimate <- function(expr, dataset_name) {
  if (!DO_XCELL2) return(NULL)
  if (!HAVE_XCELL2) {
    message("  [xCell2] package absent; panel omitted.")
    return(NULL)
  }
  
  reference <- resolve_xcell2_ref(XCELL2_REF)
  if (is.null(reference)) {
    message(
      "  [xCell2] reference '", XCELL2_REF,
      "' not found as an object, RDS file, or xCell2 dataset; panel omitted."
    )
    return(NULL)
  }
  
  key <- make_key(
    "xCell2",
    dataset_name,
    TAG,
    XCELL2_REF,
    matrix_fingerprint(expr)
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("xCell2_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("  [xCell2] ", dataset_name)
  estimate <- tryCatch(
    as.matrix(
      xCell2::xCell2Analysis(
        mix = as.matrix(expr),
        xcell2object = reference
      )
    ),
    error = function(e) {
      message("  [xCell2] failed: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(estimate) || nrow(estimate) == 0) return(NULL)
  
  # Orient to cell types x samples.
  sample_ids <- colnames(expr)
  overlap_cols <- sum(colnames(estimate) %in% sample_ids)
  overlap_rows <- sum(rownames(estimate) %in% sample_ids)
  if (overlap_rows > overlap_cols) estimate <- t(estimate)
  
  cache_put(cache_path, key, estimate)
}

run_mcp_estimate <- function(expr, dataset_name) {
  if (!DO_MCP) return(NULL)
  if (!HAVE_MCPCOUNTER) {
    message("  [MCP-counter] package absent; panel omitted.")
    return(NULL)
  }
  
  key <- make_key(
    "MCPcounter",
    dataset_name,
    TAG,
    matrix_fingerprint(expr)
  )
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("MCPcounter_%s_%s.rds", dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("  [MCP-counter] ", dataset_name)
  estimate <- tryCatch(
    as.matrix(
      MCPcounter::MCPcounter.estimate(
        as.matrix(expr),
        featuresType = "HUGO_symbols"
      )
    ),
    error = function(e) {
      message("  [MCP-counter] failed: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(estimate) || nrow(estimate) == 0) return(NULL)
  cache_put(cache_path, key, estimate)
}

# =============================================================================
# ANALYSIS -> MATRIX HELPERS
# =============================================================================
normalise_feature_key <- function(x) {
  tolower(gsub("[^A-Za-z0-9]+", "", as.character(x)))
}

swap_two_display_rows <- function(features, first_name, second_name) {
  if (length(features) < 2) return(features)
  
  key <- normalise_feature_key(features)
  first_key <- normalise_feature_key(first_name)
  second_key <- normalise_feature_key(second_name)
  
  first_idx <- which(key == first_key)
  second_idx <- which(key == second_key)
  
  if (length(first_idx) == 0 || length(second_idx) == 0) {
    return(features)
  }
  
  i <- first_idx[1]
  j <- second_idx[1]
  
  out <- features
  out[c(i, j)] <- out[c(j, i)]
  out
}

gsea_full <- function(gsea_results, cluster_order) {
  if (length(gsea_results) == 0) return(NULL)
  
  gsea_all <- dplyr::bind_rows(gsea_results) |>
    dplyr::filter(!is.na(Description), !is.na(NES), is.finite(NES)) |>
    dplyr::mutate(Cluster = as.character(Cluster))
  
  if (nrow(gsea_all) == 0) return(NULL)
  
  all_desc <- sort(unique(gsea_all$Description))
  
  heat_long <- gsea_all |>
    dplyr::group_by(Description, Cluster) |>
    dplyr::arrange(p.adjust, dplyr::desc(abs(NES)), .by_group = TRUE) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup() |>
    dplyr::select(Description, Cluster, NES, p.adjust)
  
  heat_long <- tidyr::expand_grid(
    Description = all_desc,
    Cluster = cluster_order
  ) |>
    dplyr::left_join(heat_long, by = c("Description", "Cluster")) |>
    dplyr::mutate(
      NES = dplyr::coalesce(NES, 0),
      p.adjust = dplyr::coalesce(p.adjust, 1)
    )
  
  nes_wide <- heat_long |>
    dplyr::select(Description, Cluster, NES) |>
    tidyr::pivot_wider(names_from = Cluster, values_from = NES)
  
  padj_wide <- heat_long |>
    dplyr::select(Description, Cluster, p.adjust) |>
    tidyr::pivot_wider(names_from = Cluster, values_from = p.adjust)
  
  nes_mat <- as.matrix(nes_wide[, -1, drop = FALSE])
  rownames(nes_mat) <- nes_wide$Description
  
  padj_mat <- as.matrix(padj_wide[, -1, drop = FALSE])
  rownames(padj_mat) <- padj_wide$Description
  
  list(
    mat = nes_mat[all_desc, cluster_order, drop = FALSE],
    padj = padj_mat[all_desc, cluster_order, drop = FALSE]
  )
}

score_full <- function(estimate, sample_clusters, cluster_order, tag = "score") {
  if (is.null(estimate)) return(NULL)
  
  estimate <- as.matrix(estimate)
  storage.mode(estimate) <- "double"
  
  if (nrow(estimate) == 0 || ncol(estimate) == 0) return(NULL)
  if (is.null(rownames(estimate)) || is.null(colnames(estimate))) {
    stop("[", tag, "] estimate must have feature and sample names.")
  }
  
  common <- intersect(colnames(estimate), sample_clusters$sample)
  if (length(common) < 4) {
    message("  [", tag, "] too few matched samples; panel omitted.")
    return(NULL)
  }
  
  estimate <- estimate[, common, drop = FALSE]
  clusters <- sample_clusters$cluster[match(common, sample_clusters$sample)]
  clusters <- factor(as.character(clusters), levels = cluster_order)
  
  keep_rows <- rowSums(is.finite(estimate)) >= 4
  estimate <- estimate[keep_rows, , drop = FALSE]
  if (nrow(estimate) == 0) return(NULL)
  
  z <- t(vapply(
    seq_len(nrow(estimate)),
    function(i) {
      values <- as.numeric(estimate[i, ])
      mu <- mean(values, na.rm = TRUE)
      sigma <- stats::sd(values, na.rm = TRUE)
      if (!is.finite(sigma) || sigma == 0) {
        rep(0, length(values))
      } else {
        out <- (values - mu) / sigma
        out[!is.finite(out)] <- 0
        out
      }
    },
    numeric(ncol(estimate))
  ))
  dimnames(z) <- dimnames(estimate)
  
  class_means <- sapply(cluster_order, function(cluster_id) {
    idx <- which(clusters == cluster_id)
    if (length(idx) == 0) {
      rep(NA_real_, nrow(z))
    } else {
      rowMeans(z[, idx, drop = FALSE], na.rm = TRUE)
    }
  })
  
  class_means <- matrix(
    class_means,
    nrow = nrow(z),
    dimnames = list(rownames(z), cluster_order)
  )
  
  pmat <- matrix(
    1,
    nrow = nrow(estimate),
    ncol = length(cluster_order),
    dimnames = list(rownames(estimate), cluster_order)
  )
  
  for (cluster_id in cluster_order) {
    inside <- which(clusters == cluster_id)
    outside <- which(clusters != cluster_id)
    if (length(inside) < 2 || length(outside) < 2) next
    
    pvalues <- vapply(
      seq_len(nrow(estimate)),
      function(i) {
        x <- as.numeric(estimate[i, inside])
        y <- as.numeric(estimate[i, outside])
        x <- x[is.finite(x)]
        y <- y[is.finite(y)]
        
        if (length(x) < 2 || length(y) < 2) return(NA_real_)
        if (length(unique(c(x, y))) < 2) return(1)
        
        tryCatch(
          suppressWarnings(stats::wilcox.test(x, y, exact = FALSE)$p.value),
          error = function(e) NA_real_
        )
      },
      numeric(1)
    )
    
    adjusted <- stats::p.adjust(pvalues, method = "BH")
    adjusted[is.na(adjusted)] <- 1
    pmat[, cluster_id] <- adjusted
  }
  
  list(mat = class_means, padj = pmat)
}

align_matrix_to_features <- function(mat, features, cluster_order, fill) {
  out <- matrix(
    fill,
    nrow = length(features),
    ncol = length(cluster_order),
    dimnames = list(features, cluster_order)
  )
  
  if (is.null(mat)) return(out)
  
  rr <- intersect(features, rownames(mat))
  cc <- intersect(cluster_order, colnames(mat))
  out[rr, cc] <- mat[rr, cc, drop = FALSE]
  out
}

display_z_matrix <- function(mat) {
  cap_matrix(row_z_score(mat), HEAT_Z_CAP)
}

safe_minus_log10 <- function(p) {
  p <- as.numeric(p)
  p[!is.finite(p) | is.na(p)] <- 1
  p <- pmax(p, .Machine$double.xmin)
  -log10(p)
}

unify_cohort_panels <- function(
    raw_by_cohort,
    cluster_order,
    collection,
    title,
    padj_cut,
    top_per_class = 0,
    top_n = 0,
    positive_blocks = FALSE,
    select_min_cohorts = UNIFY_SELECT_MIN_COHORTS,
    row_fontsize = ROW_FONTSIZE,
    row_wrap = ROW_WRAP
) {
  cohorts <- names(raw_by_cohort)
  out <- setNames(vector("list", length(raw_by_cohort)), cohorts)
  
  present_names <- cohorts[!vapply(raw_by_cohort, is.null, logical(1))]
  if (length(present_names) == 0) return(out)
  
  present <- raw_by_cohort[present_names]
  
  features <- Reduce(
    union,
    lapply(present, function(x) rownames(x$mat))
  )
  features <- unique(as.character(features))
  
  aligned_mat <- setNames(
    lapply(present_names, function(cohort_name) {
      align_matrix_to_features(
        present[[cohort_name]]$mat,
        features,
        cluster_order,
        NA_real_
      )
    }),
    present_names
  )
  
  aligned_padj <- setNames(
    lapply(present_names, function(cohort_name) {
      align_matrix_to_features(
        present[[cohort_name]]$padj,
        features,
        cluster_order,
        1
      )
    }),
    present_names
  )
  
  plotted_z <- setNames(
    lapply(present_names, function(cohort_name) {
      display_z_matrix(aligned_mat[[cohort_name]])
    }),
    present_names
  )
  
  # Feature-level significance is used ONLY for row selection.
  significance_evidence <- matrix(
    0,
    nrow = length(features),
    ncol = length(present_names),
    dimnames = list(features, present_names)
  )
  
  significant_in_cohort <- matrix(
    FALSE,
    nrow = length(features),
    ncol = length(present_names),
    dimnames = list(features, present_names)
  )
  
  for (cohort_name in present_names) {
    pj <- aligned_padj[[cohort_name]]
    
    this_best <- apply(pj, 1, function(x) {
      x <- x[is.finite(x)]
      if (length(x) == 0) 1 else min(x)
    })
    
    significance_evidence[, cohort_name] <- safe_minus_log10(this_best)
    significant_in_cohort[, cohort_name] <- this_best < padj_cut
  }
  
  n_sig_cohorts <- rowSums(significant_in_cohort)
  combined_significance <- rowSums(significance_evidence)
  
  keep <- n_sig_cohorts >= max(1L, as.integer(select_min_cohorts))
  if (!any(keep)) keep <- rep(TRUE, length(features))
  
  if (positive_blocks) {
    n_feature <- length(features)
    n_class <- length(cluster_order)
    
    red_count <- matrix(
      0,
      nrow = n_feature,
      ncol = n_class,
      dimnames = list(features, cluster_order)
    )
    
    significant_red_count <- matrix(
      0,
      nrow = n_feature,
      ncol = n_class,
      dimnames = list(features, cluster_order)
    )
    
    positive_significance <- matrix(
      0,
      nrow = n_feature,
      ncol = n_class,
      dimnames = list(features, cluster_order)
    )
    
    positive_red_strength <- matrix(
      0,
      nrow = n_feature,
      ncol = n_class,
      dimnames = list(features, cluster_order)
    )
    
    for (cohort_name in present_names) {
      zmat <- plotted_z[[cohort_name]]
      pmat <- aligned_padj[[cohort_name]]
      
      is_red <- is.finite(zmat) & zmat > 0
      is_sig_red <- is_red & pmat < padj_cut
      
      red_count <- red_count + (1L * is_red)
      significant_red_count <- significant_red_count + (1L * is_sig_red)
      
      sig_score <- matrix(
        safe_minus_log10(as.vector(pmat)),
        nrow = nrow(pmat),
        ncol = ncol(pmat),
        dimnames = dimnames(pmat)
      )
      sig_score[!is_sig_red] <- 0
      positive_significance <- positive_significance + sig_score
      
      zpos <- zmat
      zpos[!is.finite(zpos)] <- 0
      zpos <- pmax(zpos, 0)
      positive_red_strength <- positive_red_strength + zpos
    }
    
    # Shared DISPLAY owner. Concordant red across cohorts is the first priority.
    shared_owner <- vapply(
      seq_along(features),
      function(i) {
        n_red <- red_count[i, ]
        sig_red <- significant_red_count[i, ]
        sig_strength <- positive_significance[i, ]
        red_strength <- positive_red_strength[i, ]
        
        candidates <- which(n_red > 0 & red_strength > 0)
        if (length(candidates) == 0) return(NA_character_)
        
        ranked <- candidates[
          order(
            -n_red[candidates],
            -sig_red[candidates],
            -sig_strength[candidates],
            -red_strength[candidates],
            candidates
          )
        ]
        
        as.character(cluster_order[ranked[1]])
      },
      character(1)
    )
    names(shared_owner) <- features
    
    # Within an owner-class block: most concordantly red rows first.
    owner_rank_order <- function(indices, owner_class) {
      owner_col <- match(owner_class, cluster_order)
      indices[
        order(
          -red_count[indices, owner_col],
          -significant_red_count[indices, owner_col],
          -positive_significance[indices, owner_col],
          -positive_red_strength[indices, owner_col],
          -combined_significance[indices],
          features[indices]
        )
      ]
    }
    
    selected <- integer(0)
    
    for (owner_class in cluster_order) {
      idx <- which(
        keep &
          !is.na(shared_owner) &
          shared_owner == owner_class
      )
      
      if (length(idx) == 0) next
      
      idx <- owner_rank_order(idx, owner_class)
      
      if (
        is.finite(top_per_class) &&
        top_per_class > 0 &&
        length(idx) > top_per_class
      ) {
        idx <- idx[seq_len(top_per_class)]
      }
      
      selected <- c(selected, idx)
    }
    
    # Rare fallback rows with no positive owner are placed last and never boxed.
    unowned <- which(keep & is.na(shared_owner))
    if (length(unowned) > 0) {
      unowned <- unowned[
        order(
          -combined_significance[unowned],
          features[unowned]
        )
      ]
      selected <- c(selected, unowned)
    }
    
    if (is.finite(top_n) && top_n > 0 && length(selected) > top_n) {
      selected <- selected[seq_len(top_n)]
    }
    
    if (length(selected) == 0) {
      selected <- which(keep)
      selected <- selected[
        order(
          -combined_significance[selected],
          features[selected]
        )
      ]
    }
    
    final_features <- features[selected]
    final_owner <- shared_owner[final_features]
  } else {
    selected <- which(keep)
    selected <- selected[
      order(
        -combined_significance[selected],
        features[selected]
      )
    ]
    
    if (is.finite(top_n) && top_n > 0 && length(selected) > top_n) {
      selected <- selected[seq_len(top_n)]
    }
    
    final_features <- features[selected]
    final_owner <- setNames(rep(NA_character_, length(final_features)), final_features)
  }
  
  # ---------------------------------------------------------------------------
  # PROGENy display-only override: swap WNT and p53.
  #
  # Automatic selection and owner assignment above are unchanged.
  # Only the final shared row order changes, identically for Hanover and Canada.
  # ---------------------------------------------------------------------------
  if (
    PROGENY_SWAP_WNT_P53 &&
    identical(toupper(collection), "PROGENY")
  ) {
    final_features <- swap_two_display_rows(
      final_features,
      first_name = "WNT",
      second_name = "p53"
    )
    
    # Keep owner labels attached to the correct biological pathway after
    # changing the DISPLAY order.
    if (!is.null(final_owner) && !is.null(names(final_owner))) {
      final_owner <- final_owner[final_features]
    }
  }
  
  # ---------------------------------------------------------------------------
  # Hallmark display-only override: force a fixed row order.
  # Only the final shared row order changes, identically for Hanover and Canada.
  # Values, p-values, stars, owner assignment and analysis are unchanged.
  # Matching is case/punctuation-insensitive; any selected pathway not listed
  # is kept and appended after the specified order.
  # ---------------------------------------------------------------------------
  if (identical(toupper(collection), "HALLMARK GSEA")) {
    Hallmark_order <- c(
      "PROTEIN SECRETION", "INTERFERON ALPHA RESPONSE", "TGF BETA SIGNALING",
      "ANGIOGENESIS", "EPITHELIAL MESENCHYMAL TRANSITION",
      "P53 PATHWAY", "TNFA SIGNALING via NFKB", "MYC TARGETS V2",
      "UNFOLDED PROTEIN RESPONSE", "ESTROGEN RESPONSE EARLY",
      "INTERFERON GAMMA RESPONSE", "E2F TARGETS", "ALLOGRAFT REJECTION",
      "INFLAMMATORY RESPONSE", "XENOBIOTIC METABOLISM", "OXIDATIVE PHOSPHORYLATION",
      "NOTCH SIGNALING", "HYPOXIA", "APICAL JUNCTION", "MYOGENESIS",
      "KRAS SIGNALING DN", "COAGULATION", "BILE ACID METABOLISM"
    )
    
    desired_key <- normalise_feature_key(Hallmark_order)
    feature_key <- normalise_feature_key(final_features)
    
    ordered_idx <- integer(0)
    for (dk in desired_key) {
      hit <- which(feature_key == dk & !(seq_along(feature_key) %in% ordered_idx))
      if (length(hit) > 0) ordered_idx <- c(ordered_idx, hit[1])
    }
    remaining_idx <- setdiff(seq_along(final_features), ordered_idx)
    final_features <- final_features[c(ordered_idx, remaining_idx)]
    
    # Optional display-only removal of specific Hallmark pathways.
    if (DELETE_HALLMARK && length(delete_hallmark) > 0) {
      drop_key <- normalise_feature_key(delete_hallmark)
      keep_mask <- !(normalise_feature_key(final_features) %in% drop_key)
      final_features <- final_features[keep_mask]
    }
    
    if (!is.null(final_owner) && !is.null(names(final_owner))) {
      final_owner <- final_owner[final_features]
    }
  }
  
  for (cohort_name in present_names) {
    m <- aligned_mat[[cohort_name]][
      final_features,
      cluster_order,
      drop = FALSE
    ]
    
    pj <- aligned_padj[[cohort_name]][
      final_features,
      cluster_order,
      drop = FALSE
    ]
    
    out[[cohort_name]] <- list(
      mat = m,
      padj = pj,
      stars = ifelse(pj < padj_cut, "*", ""),
      owner = final_owner,
      collection = collection,
      title = title,
      block_highlight = positive_blocks,
      row_fontsize = row_fontsize,
      row_wrap = row_wrap
    )
  }
  
  out
}

# =============================================================================
# DRAWING (plain heatmaps) + PNG WRITER
# =============================================================================
make_class_header_unique <- function(
    cluster_order,
    class_sizes,
    annotation_name = "cls"
) {
  labels <- class_labels(cluster_order)
  
  if (length(labels) > length(CLUSTER_PALETTE)) {
    stop("More clusters than colours in CLUSTER_PALETTE.")
  }
  
  fills <- CLUSTER_PALETTE[seq_along(labels)]
  text_colours <- contrast_text_colours(fills)
  
  n_values <- as.integer(class_sizes[as.character(cluster_order)])
  n_values[is.na(n_values)] <- 0L
  
  # Header = one coloured block per cluster. By default we draw NO text in the
  # blocks (the vertical labels were ugly and the class identity is carried by
  # the cluster legend instead) and keep the strip short. Set
  # RNA_CLASS_HEADER_SHOW_LABELS=1 to bring the in-box "NAME (n=..)" text back.
  ann <- if (CLASS_HEADER_SHOW_LABELS) {
    header_labels <- paste0(labels, "\n(n=", n_values, ")")
    ComplexHeatmap::anno_block(
      gp = grid::gpar(fill = fills, col = "black", lwd = 0.8),
      labels = header_labels,
      labels_rot = CLASS_HEADER_ROT,
      labels_gp = grid::gpar(
        col = text_colours,
        fontface = "bold",
        fontsize = CLASS_HEADER_FONTSIZE,
        lineheight = 0.9
      )
    )
  } else {
    ComplexHeatmap::anno_block(
      gp = grid::gpar(fill = fills, col = "black", lwd = 0.8)
    )
  }
  
  args <- setNames(list(ann), annotation_name)
  args$show_annotation_name <- FALSE
  args$height <- grid::unit(CLASS_HEADER_HEIGHT_MM, "mm")
  
  do.call(ComplexHeatmap::HeatmapAnnotation, args)
}

# -----------------------------------------------------------------------------
# PLAIN cross-cohort heatmap: no owner-block rectangles, no inter-block gaps.
# Row ORDER is taken as-is from panel$mat (already in final display order).
# Only significance stars are overlaid.
# -----------------------------------------------------------------------------
make_panel_heatmap <- function(
    panel,
    panel_letter,
    cluster_order,
    class_sizes,
    show_header,
    show_legend = FALSE,
    show_row_names = TRUE,
    column_title_override = NULL,
    draw_owner_block = FALSE     # kept for call compatibility; ignored (plain)
) {
  mat <- display_z_matrix(panel$mat)
  
  labels <- class_labels(cluster_order)
  colnames(mat) <- labels
  
  stars <- panel$stars[, cluster_order, drop = FALSE]
  rownames(stars) <- rownames(panel$stars)
  colnames(stars) <- labels
  
  column_split <- factor(labels, levels = labels)
  
  colour_function <- circlize::colorRamp2(
    c(-HEAT_Z_CAP, 0, HEAT_Z_CAP),
    c("#2166AC", "#FFFFFF", "#B2182B")
  )
  
  # Overlay only the significance stars (fully cohort-specific).
  layer_overlay <- function(j, i, x, y, width, height, fill) {
    star_labels <- stars[cbind(i, j)]
    draw_star <- !is.na(star_labels) & nzchar(star_labels)
    if (any(draw_star)) {
      grid::grid.text(
        label = star_labels[draw_star],
        x = x[draw_star],
        y = y[draw_star],
        gp = grid::gpar(
          col = "black",
          fontsize = ifelse(nchar(star_labels[draw_star]) > 1, 9, 11),
          fontface = "bold"
        )
      )
    }
  }
  
  ComplexHeatmap::Heatmap(
    mat,
    name = paste0(
      "Row_Z_", panel_letter, "_",
      safe_name(column_title_override %||% panel$collection)
    ),
    col = colour_function,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_title = NULL,
    
    column_split = column_split,
    column_gap = grid::unit(0, "mm"),
    
    # Fix every cell to a physical square so cell size is identical across all
    # figures (the heatmap body no longer stretches to fill the canvas).
    width  = grid::unit(ncol(mat) * CELL_SIZE_MM, "mm"),
    height = grid::unit(nrow(mat) * CELL_SIZE_MM, "mm"),
    
    top_annotation = if (show_header) {
      make_class_header_unique(
        cluster_order = cluster_order,
        class_sizes = class_sizes,
        annotation_name = paste0(
          "class_header_", panel_letter, "_",
          safe_name(column_title_override %||% panel$collection)
        )
      )
    } else {
      NULL
    },
    
    column_title = column_title_override %||% panel$title %||% paste0(
      panel_letter, ": ", panel$collection
    ),
    column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    column_title_rot = 0,
    
    show_column_names = FALSE,
    show_row_names = show_row_names,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = panel$row_fontsize %||% ROW_FONTSIZE),
    row_labels = wrap_labels(rownames(mat), width = panel$row_wrap %||% ROW_WRAP),
    row_names_max_width = grid::unit(70, "mm"),
    
    na_col = "grey95",
    rect_gp = grid::gpar(col = "grey82", lwd = 0.35),
    border = TRUE,
    
    layer_fun = layer_overlay,
    
    show_heatmap_legend = isTRUE(show_legend),
    heatmap_legend_param = list(
      title = "Row Z score",
      at = c(-HEAT_Z_CAP, 0, HEAT_Z_CAP),
      title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 8)
    )
  )
}

# -----------------------------------------------------------------------------
# Draw a cross-cohort panel (Hanover next to Canada) for one analysis and save
# a single PNG. Plain style: no owner-block rectangles, no custom boxes, no PDF.
# `figure_title` and `stem` are supplied by the calling script.
# -----------------------------------------------------------------------------
write_cross_cohort_panel <- function(
    panel_letter,
    panels_by_cohort,
    computed,
    figure_title,
    stem,
    cohorts = c("Hanover", "Canada"),
    fixed_width  = NULL,   # override PNG width  (inches); NULL = CROSS_COHORT_WIDTH_IN
    fixed_height = NULL,   # override PNG height (inches); NULL = row-count driven
    show_class_legend = FALSE  # add a cluster colour legend (colour -> class name)
) {
  cohorts <- cohorts[cohorts %in% names(panels_by_cohort)]
  
  available <- cohorts[
    vapply(
      cohorts,
      function(cohort_name) {
        !is.null(panels_by_cohort[[cohort_name]][[panel_letter]])
      },
      logical(1)
    )
  ]
  if (length(available) == 0) {
    message("[", panel_letter, "] nothing to draw.")
    return(invisible(NULL))
  }
  
  reference_rows <- rownames(panels_by_cohort[[available[1]]][[panel_letter]]$mat)
  if (length(available) > 1) {
    for (cohort_name in available[-1]) {
      this_rows <- rownames(panels_by_cohort[[cohort_name]][[panel_letter]]$mat)
      if (!identical(reference_rows, this_rows)) {
        stop(
          "Cross-cohort panel ", panel_letter,
          ": Hanover/Canada rows are not identical. Set RNA_UNIFY_COHORTS=1."
        )
      }
    }
  }
  
  heatmaps <- lapply(
    seq_along(available),
    function(k) {
      cohort_name <- available[k]
      cc <- computed[[cohort_name]]
      make_panel_heatmap(
        panel = panels_by_cohort[[cohort_name]][[panel_letter]],
        panel_letter = panel_letter,
        cluster_order = cc$cluster_order,
        class_sizes = cc$class_sizes,
        show_header = TRUE,
        show_legend = FALSE,
        show_row_names = (k == 1),
        column_title_override = cohort_name
      )
    }
  )
  
  combined_ht <- heatmaps[[1]]
  if (length(heatmaps) > 1) {
    for (k in 2:length(heatmaps)) combined_ht <- combined_ht + heatmaps[[k]]
  }
  
  n_rows <- length(reference_rows)
  n_cols <- ncol(panels_by_cohort[[available[1]]][[panel_letter]]$mat)
  n_panels <- length(available)
  
  MM_PER_IN <- 25.4
  
  # Canvas is DERIVED from the fixed cell size so every coloured square is the
  # same physical size across all figures. If fixed_width/fixed_height are given
  # they still win (back-compat), but the default path now sizes from cells.
  if (!is.null(fixed_height)) {
    figure_height <- as.numeric(fixed_height)
  } else {
    body_h_mm  <- n_rows * CELL_SIZE_MM
    figure_height <- (CANVAS_TOP_MM + CANVAS_HEADER_MM + body_h_mm +
                        CANVAS_BOTTOM_MM) / MM_PER_IN
  }
  if (!is.null(fixed_width)) {
    figure_width <- as.numeric(fixed_width)
  } else {
    body_w_mm  <- n_panels * n_cols * CELL_SIZE_MM +
      (n_panels - 1) * CROSS_COHORT_GAP_MM
    figure_width <- (CANVAS_ROWLABEL_MM + body_w_mm + CANVAS_LEGEND_MM) / MM_PER_IN
  }
  
  common_legend <- ComplexHeatmap::Legend(
    title = "Row Z score",
    col_fun = circlize::colorRamp2(
      c(-HEAT_Z_CAP, 0, HEAT_Z_CAP),
      c("#2166AC", "#FFFFFF", "#B2182B")
    ),
    at = c(-HEAT_Z_CAP, 0, HEAT_Z_CAP),
    direction = "horizontal",
    title_position = "topcenter",
    title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 8),
    legend_width = grid::unit(45, "mm")
  )
  
  # Optional cluster legend (colour swatch -> class name). Needed when the
  # header blocks carry no text, so the reader can map colour to cluster.
  class_legend <- NULL
  if (isTRUE(show_class_legend)) {
    ref_order  <- computed[[available[1]]]$cluster_order
    class_labs <- class_labels(ref_order)
    # CLUSTER_PALETTE is an UNNAMED vector, so it must be indexed POSITIONALLY
    # (exactly like the header: CLUSTER_PALETTE[seq_along(labels)]). Indexing by
    # name (CLUSTER_PALETTE["1"]) returns NA -> blank swatches in the legend.
    class_cols <- unname(CLUSTER_PALETTE[seq_along(class_labs)])
    class_legend <- ComplexHeatmap::Legend(
      title    = "Cluster",
      labels   = class_labs,
      legend_gp = grid::gpar(fill = class_cols),
      title_gp  = grid::gpar(fontsize = 10, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 9)
    )
  }
  
  draw_cross_panel <- function() {
    grid::grid.newpage()
    layout <- grid::grid.layout(
      nrow = 3, ncol = 1,
      heights = grid::unit.c(
        grid::unit(9, "mm"),
        grid::unit(1, "null"),
        grid::unit(20, "mm")
      )
    )
    grid::pushViewport(grid::viewport(layout = layout))
    
    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    grid::grid.text(figure_title, gp = grid::gpar(fontsize = 14, fontface = "bold"))
    grid::upViewport()
    
    grid::pushViewport(grid::viewport(layout.pos.row = 2, clip = "off"))
    draw_args <- list(
      combined_ht,
      newpage = FALSE,
      merge_legends = TRUE,
      heatmap_legend_side = "right",
      annotation_legend_side = "right",
      ht_gap = grid::unit(CROSS_COHORT_GAP_MM, "mm"),
      padding = grid::unit(c(1, 2, 1, 2), "mm")
    )
    if (!is.null(class_legend)) {
      draw_args$annotation_legend_list <- list(class_legend)
    }
    do.call(ComplexHeatmap::draw, draw_args)
    grid::upViewport()
    
    grid::pushViewport(grid::viewport(layout.pos.row = 3))
    ComplexHeatmap::draw(
      common_legend,
      x = grid::unit(0.5, "npc"),
      y = grid::unit(0.67, "npc"),
      just = c("center", "center")
    )
    grid::grid.text(
      "* BH-adjusted p < 0.05.",
      x = grid::unit(0.5, "npc"),
      y = grid::unit(0.10, "npc"),
      gp = grid::gpar(fontsize = 8)
    )
    grid::upViewport(2)
  }
  
  png_path <- file.path(OUT_DIR, paste0(stem, ".png"))
  grDevices::png(
    png_path,
    width = figure_width,
    height = figure_height,
    units = "in", res = 240
  )
  draw_cross_panel()
  grDevices::dev.off()
  
  # same figure as vector EPS, next to the PNG
  eps_path <- save_eps_base(png_path, figure_width, figure_height,
                            draw_cross_panel)
  
  message("  [saved cross-cohort] ", png_path)
  message("  [saved cross-cohort] ", eps_path)
  invisible(list(png = png_path, eps = eps_path))
}


# =============================================================================
# SHARED PIPELINE HELPERS (added for the split scripts)
# -----------------------------------------------------------------------------
# load_cohorts()        -> per-cohort raw counts + sample<->cluster table
# run_de_expr()         -> one-vs-rest DESeq2 + log-normalised expression
# prepare_pipeline()    -> both cohorts prepared, ordered per UNIFY_COHORT_NAMES
# assemble_panels()     -> wrap unify_cohort_panels() for a single analysis
# Each thin figure script sources this file, calls prepare_pipeline(), runs its
# own analysis, then assemble_panels() + write_cross_cohort_panel().
# =============================================================================

load_cluster_assignments <- function() {
  message("Loading clusters: ", CLUSTER_FILE)
  ca <- readr::read_csv(CLUSTER_FILE, show_col_types = FALSE)
  stopifnot(all(c("PatientID", "Cluster") %in% colnames(ca)))
  ca |>
    dplyr::transmute(
      PatientID = as.character(PatientID),
      Cluster   = as.character(Cluster)
    ) |>
    dplyr::filter(!is.na(PatientID), PatientID != "",
                  !is.na(Cluster),   Cluster != "") |>
    dplyr::distinct(PatientID, .keep_all = TRUE)
}

load_cohorts <- function() {
  cluster_assignments <- load_cluster_assignments()
  
  # ---- Hanover ----
  message("\nLoading Hanover counts: ", HANOVER_COUNTS_RDS)
  hanover_counts <- prepare_count_matrix(
    readRDS(HANOVER_COUNTS_RDS), dataset_name = "Hanover"
  )
  message("Loading Hanover ID map: ", HANOVER_IDS_XLSX)
  hanover_ids <- readxl::read_excel(HANOVER_IDS_XLSX)
  stopifnot(all(c(COL_FMI, COL_RNASEQ) %in% colnames(hanover_ids)))
  hanover_sc <- hanover_ids |>
    dplyr::transmute(
      patient_id = as.character(.data[[COL_FMI]]),
      sample     = as.character(.data[[COL_RNASEQ]])
    ) |>
    dplyr::left_join(cluster_assignments, by = c("patient_id" = "PatientID")) |>
    dplyr::filter(!is.na(sample), sample != "",
                  !is.na(Cluster), Cluster != "",
                  sample %in% colnames(hanover_counts)) |>
    dplyr::transmute(sample = sample, patient_id = patient_id, cluster = Cluster) |>
    dplyr::distinct(sample, .keep_all = TRUE)
  
  # ---- Canada ----
  message("\nLoading Canada counts: ", CANADA_COUNTS_RDS)
  canada_counts <- prepare_count_matrix(
    readRDS(CANADA_COUNTS_RDS), dataset_name = "Canada"
  )
  canada_sc <- cluster_assignments |>
    dplyr::filter(PatientID %in% colnames(canada_counts)) |>
    dplyr::transmute(sample = PatientID, patient_id = PatientID, cluster = Cluster) |>
    dplyr::distinct(sample, .keep_all = TRUE)
  message("Canada matched patients: ", nrow(canada_sc))
  
  list(
    Hanover = list(counts = hanover_counts, sample_clusters = hanover_sc),
    Canada  = list(counts = canada_counts,  sample_clusters = canada_sc)
  )
}

# One-vs-rest DE + log-normalised expression for a single cohort. Both stages
# cache to CACHE_DIR, so re-running different figure scripts re-uses the cache.
run_de_expr <- function(dataset_name, counts, sample_clusters) {
  de_result <- run_one_vs_rest_de(counts, sample_clusters, dataset_name)
  cluster_order   <- de_result$cluster_order
  sample_clusters <- de_result$sample_clusters
  expr <- get_log_normalized_expression(
    de_result$filtered_counts, sample_clusters, dataset_name
  )
  class_sizes <- table(
    factor(as.character(sample_clusters$cluster), levels = cluster_order)
  )
  list(
    dataset_name    = dataset_name,
    counts          = counts,
    de_tables       = de_result$de_tables,
    cluster_order   = cluster_order,
    class_sizes     = class_sizes,
    sample_clusters = sample_clusters,
    expr            = expr
  )
}

prepare_pipeline <- function() {
  inputs <- load_cohorts()
  prep <- list()
  for (cn in names(inputs)) {
    prep[[cn]] <- run_de_expr(cn, inputs[[cn]]$counts, inputs[[cn]]$sample_clusters)
  }
  ord <- intersect(UNIFY_COHORT_NAMES, names(prep))
  if (length(ord) >= 1) prep <- prep[ord]
  prep
}

# Build panels_by_cohort for ONE analysis (single panel letter), reproducing
# build_all_panels()'s shared/independent logic for a single collection.
assemble_panels <- function(raw_by_cohort, panel_letter, collection, title,
                            padj_cut, positive_blocks,
                            top_per_class = 0, top_n = 0,
                            cluster_order_ref) {
  cohorts <- names(raw_by_cohort)
  
  if (UNIFY_COHORTS) {
    unified <- unify_cohort_panels(
      raw_by_cohort   = raw_by_cohort,
      cluster_order   = cluster_order_ref,
      collection      = collection,
      title           = title,
      padj_cut        = padj_cut,
      top_per_class   = top_per_class,
      top_n           = top_n,
      positive_blocks = positive_blocks,
      select_min_cohorts = UNIFY_SELECT_MIN_COHORTS
    )
  } else {
    unified <- setNames(
      lapply(cohorts, function(cn) {
        r <- raw_by_cohort[[cn]]
        if (is.null(r)) return(NULL)
        unify_cohort_panels(
          raw_by_cohort   = setNames(list(r), cn),
          cluster_order   = cluster_order_ref,
          collection      = collection,
          title           = title,
          padj_cut        = padj_cut,
          top_per_class   = top_per_class,
          top_n           = top_n,
          positive_blocks = positive_blocks,
          select_min_cohorts = 1
        )[[cn]]
      }),
      cohorts
    )
  }
  
  setNames(
    lapply(cohorts, function(cn) {
      x <- list()
      x[[panel_letter]] <- unified[[cn]]
      x
    }),
    cohorts
  )
}
