#!/usr/bin/env Rscript
# =============================================================================
# 05_stimpathways.R  --  STIM signatures (Martin-Serrano) cross-cohort heatmap
#
# Produces: Figure_STIM_Signatures_Hanover_Canada_<TAG>.png
# Sources 00_common_rnaseq.R for all shared machinery. Run from this folder,
# or set the path in source() below.
# =============================================================================

suppressWarnings(source(file.path(
  dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
  "00_common_rnaseq.R"
)))
if (!exists("prepare_pipeline")) source("00_common_rnaseq.R")

dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

prep <- prepare_pipeline()
cluster_order_ref <- prep[[1]]$cluster_order

# -----------------------------------------------------------------------------
# STIM-specific config + functions (only this script uses them).
# -----------------------------------------------------------------------------
################################################################################
##*** STIM Signatures ***##
################################################################################


STIM_XLSX <- .env(
  "STIM_SIGNATURES_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/signatures_iCCA_Martin-Serrano_STIM.xlsx"
)
STIM_SHEET        <- .env("STIM_SIGNATURES_SHEET", "Signatures")
STIM_SCORE_METHOD <- .env("STIM_SCORE_METHOD", "ssgsea")   # "ssgsea" or "gsva"
STIM_PADJ_CUT     <- as.numeric(.env("STIM_PADJ", as.character(SCORE_PADJ_CUT)))

# Fixed display order (verbatim workbook column names, incl. their spellings).
STIM_ORDER <- c(
  "Immune checkpoint Co-stimulatory",
  "Immune enrichment score",
  "Desmoplastic reaction",
  "ECM matrix index",
  "Myofibroblasts",
  "PD1 Signaling",
  "Activated Stroma",
  "Stromal enrichment score",
  "Complement",
  "Immune cell subsets B cells",
  "Immune cell subsets T cells",

  "Immune checkpoin Co-inhibitory",

  "Immune cell subsets NK cells",
  "Cytolytic Activity",
  
  "KRT19 signature",
  
  

  "iCCA with stem cell feautures",




  "Immune cell subsets Non-specific"
 



  

  


)

# =============================================================================
# STEP 1  --  LOAD + PARSE STIM SIGNATURES  (named list of gene-symbol vectors)
# =============================================================================

load_stim_signatures <- function(path, sheet = "Signatures") {
  if (!file.exists(path)) {
    stop("[STIM] signature workbook not found: ", path)
  }
  
  sig_tbl <- readxl::read_excel(path, sheet = sheet)
  
  # Each column is one signature; rows are gene symbols, NA/blank padded to the
  # length of the longest signature.
  signatures <- lapply(sig_tbl, function(col) {
    g <- as.character(col)
    g <- trimws(g)
    g <- g[!is.na(g) & g != "" & toupper(g) != "NA"]
    unique(g)
  })
  names(signatures) <- colnames(sig_tbl)
  
  keep <- vapply(signatures, length, integer(1)) > 0
  signatures[keep]
}

stim_log_norm_expression <- function(counts, sample_clusters, dataset_name) {
  samples <- intersect(sample_clusters$sample, colnames(counts))
  if (length(samples) < 4) {
    stop("[STIM] ", dataset_name, ": fewer than 4 matched samples.")
  }
  
  sub <- counts[, samples, drop = FALSE]
  mode(sub) <- "integer"
  
  col_data <- data.frame(
    row.names = colnames(sub),
    intercept = factor(rep("all", ncol(sub)))
  )
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = sub,
    colData   = col_data,
    design    = ~ 1
  )
  dds <- DESeq2::estimateSizeFactors(dds)
  expr <- log2(DESeq2::counts(dds, normalized = TRUE) + 1)
  storage.mode(expr) <- "double"
  expr
}

run_stim_ssgsea <- function(expr, signatures, dataset_name,
                            method = STIM_SCORE_METHOD) {
  if (!requireNamespace("GSVA", quietly = TRUE)) {
    stop(
      "[STIM] package 'GSVA' is required. Install with: ",
      "BiocManager::install('GSVA')"
    )
  }
  
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  
  # Restrict each gene set to symbols present in this cohort's expression.
  gene_sets <- lapply(signatures, function(g) intersect(unique(g), rownames(expr)))
  covered   <- vapply(gene_sets, length, integer(1))
  gene_sets <- gene_sets[covered >= 1L]
  if (length(gene_sets) == 0) {
    stop("[STIM] ", dataset_name, ": no signature genes matched the expression rows.")
  }
  for (nm in names(gene_sets)) {
    message(sprintf("  [STIM %s] %-34s %d/%d genes",
                    dataset_name, nm, length(gene_sets[[nm]]),
                    length(signatures[[nm]])))
  }
  
  key <- make_key("STIM", method, dataset_name, TAG,
                  matrix_fingerprint(expr),
                  names(gene_sets), unlist(gene_sets, use.names = FALSE))
  cache_path <- file.path(
    CACHE_DIR,
    sprintf("STIM_%s_%s_%s.rds", toupper(method), dataset_name, TAG)
  )
  cached <- cache_get(cache_path, key)
  if (!is.null(cached)) return(cached)
  
  message("  [STIM ssGSEA] ", dataset_name)
  
  # GSVA >= 1.50 uses parameter objects; earlier versions use method=.
  gsva_exports <- getNamespaceExports("GSVA")
  scores <- tryCatch(
    {
      if (method == "gsva") {
        if ("gsvaParam" %in% gsva_exports) {
          GSVA::gsva(GSVA::gsvaParam(expr, gene_sets), verbose = FALSE)
        } else {
          GSVA::gsva(expr, gene_sets, method = "gsva", verbose = FALSE)
        }
      } else {
        if ("ssgseaParam" %in% gsva_exports) {
          GSVA::gsva(GSVA::ssgseaParam(expr, gene_sets, normalize = TRUE),
                     verbose = FALSE)
        } else {
          GSVA::gsva(expr, gene_sets, method = "ssgsea",
                     ssgsea.norm = TRUE, verbose = FALSE)
        }
      }
    },
    error = function(e) {
      message("  [STIM ssGSEA] failed: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(scores)) return(NULL)
  scores <- as.matrix(scores)                      # gene sets x samples
  storage.mode(scores) <- "double"
  cache_put(cache_path, key, scores)
}

build_stim_panels <- function(raw_by_cohort, cluster_order, feature_order,
                              padj_cut = STIM_PADJ_CUT,
                              collection = "STIM signatures",
                              title = "STIM signatures") {
  cohorts <- names(raw_by_cohort)
  present <- cohorts[!vapply(raw_by_cohort, is.null, logical(1))]
  if (length(present) == 0) {
    stop("[STIM] no cohort produced STIM scores.")
  }
  
  # Signatures actually available in any cohort, kept in the requested order.
  available <- Reduce(
    union,
    lapply(raw_by_cohort[present], function(x) rownames(x$mat))
  )
  final_features <- feature_order[feature_order %in% available]
  
  missing <- setdiff(feature_order, available)
  if (length(missing) > 0) {
    warning("[STIM] signatures absent from the score matrices (dropped): ",
            paste(missing, collapse = ", "))
  }
  extra <- setdiff(available, feature_order)
  if (length(extra) > 0) {
    message("[STIM] signatures present but not in STIM_ORDER (omitted): ",
            paste(extra, collapse = ", "))
  }
  if (length(final_features) == 0) {
    stop("[STIM] none of STIM_ORDER matched the scored signatures.")
  }
  
  out <- setNames(vector("list", length(cohorts)), cohorts)
  for (cohort_name in present) {
    r <- raw_by_cohort[[cohort_name]]
    
    m  <- align_matrix_to_features(r$mat,  final_features, cluster_order, NA_real_)
    pj <- align_matrix_to_features(r$padj, final_features, cluster_order, 1)
    
    out[[cohort_name]] <- list(
      mat             = m,
      padj            = pj,
      stars           = ifelse(pj < padj_cut, "*", ""),
      owner           = setNames(rep(NA_character_, length(final_features)),
                                 final_features),
      collection      = collection,
      title           = title,
      block_highlight = FALSE,           # no DNA-class owner boxes for STIM
      row_fontsize    = ROW_FONTSIZE,
      row_wrap        = ROW_WRAP
    )
  }
  out
}

# -----------------------------------------------------------------------------
# Score each cohort independently on its own STIM ssGSEA, then draw together.
# -----------------------------------------------------------------------------
message("\nLoading STIM signatures: ", STIM_XLSX)
stim_signatures <- load_stim_signatures(STIM_XLSX, sheet = STIM_SHEET)
message("  STIM signatures loaded: ", length(stim_signatures),
        " (", paste(names(stim_signatures), collapse = ", "), ")")

stim_raw <- list()
for (cn in names(prep)) {
  p <- prep[[cn]]
  expr_stim <- stim_log_norm_expression(p$counts, p$sample_clusters, cn)
  estimate  <- run_stim_ssgsea(expr_stim, stim_signatures, cn)
  stim_raw[[cn]] <- score_full(estimate, p$sample_clusters, p$cluster_order,
                               tag = paste0("STIM-", cn))
}

stim_panels <- build_stim_panels(
  raw_by_cohort = stim_raw,
  cluster_order = cluster_order_ref,
  feature_order = STIM_ORDER,
  padj_cut      = STIM_PADJ_CUT
)

# Wrap into the panel_letter-keyed shape the plain writer expects.
panels_by_cohort <- setNames(
  lapply(names(stim_panels), function(cn) {
    x <- list(); x[["S"]] <- stim_panels[[cn]]; x
  }),
  names(stim_panels)
)

write_cross_cohort_panel(
  panel_letter = "S",
  panels_by_cohort = panels_by_cohort,
  computed = prep,
  figure_title = "STIM signatures",
  stem = sprintf("Figure_STIM_Signatures_Hanover_Canada_%s", TAG),
  cohorts = c("Hanover", "Canada"),
  # Canvas is sized automatically from the fixed cell size (RNA_CELL_SIZE_MM),
  # so every coloured square is identical across A / B / STIM.
  # Header blocks are textless now, so show a DNA-class colour legend here.
  show_class_legend = TRUE
)
message("\nSTIM signature figure: ",
        file.path(OUT_DIR, sprintf("Figure_STIM_Signatures_Hanover_Canada_%s.png", TAG)))
