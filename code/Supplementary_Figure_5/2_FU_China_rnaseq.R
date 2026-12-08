library(limma)
library(edgeR)
library(GSVA)
library(ggplot2)
library(ggpubr)

# =============================================================================
# FUNCTION-NAME CONFLICTS  (fixes the `conflicted` "union found in 3 packages"
# error, and any future clash like intersect/setdiff/filter).
# =============================================================================
if (requireNamespace("conflicted", quietly = TRUE)) {
  # --- set operations + base utilities masked by S4Vectors / Matrix / IRanges
  #     (all pulled in transitively by GSVA / edgeR / GenomicRanges). Every one
  #     of these is called on plain vectors / data.frames here, so BASE is the
  #     intended behaviour.
  conflicted::conflicts_prefer(
    base::intersect,
    base::setdiff,
    base::union,
    base::setequal,
    base::unname,
    base::as.data.frame,
    base::as.vector,
    base::table,
    base::tapply,
    base::colnames,
    base::rownames,
    base::ncol,
    base::nrow,
    base::cbind,
    base::rbind,
    base::order,
    base::sort,
    base::unique,
    base::paste,
    base::mean,
    base::t,
    base::which,
    base::match,
    .quiet = TRUE
  )
  # --- tidyverse verbs preferred over any Bioconductor same-name exports
  conflicted::conflicts_prefer(
    dplyr::filter,
    dplyr::select,
    dplyr::mutate,
    dplyr::rename,
    dplyr::slice,
    dplyr::count,
    dplyr::first,
    dplyr::last,
    .quiet = TRUE
  )
}


# =============================================================================
# FU-CHINA CONFIG  
# =============================================================================
COHORT <- "FU-China"

common_rnaseq_path <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_3/00_common_rnaseq.R"

.script_dir <- tryCatch({
  a <- grep("--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("--file=", "", a[1])) else getwd()
}, error = function(e) getwd())

.common_candidates <- c(
  Sys.getenv("FU_COMMON_RNASEQ", ""),
  common_rnaseq_path,
  file.path(.script_dir, "00_common_rnaseq.R"),
  "00_common_rnaseq.R"
)
.common_candidates <- .common_candidates[nzchar(.common_candidates)]
.common_file <- .common_candidates[file.exists(.common_candidates)][1]

if (is.na(.common_file) || !length(.common_file)) {
  stop("00_common_rnaseq.R not found. Looked in:\n  ",
       paste(.common_candidates, collapse = "\n  "),
       "\nSet FU_COMMON_RNASEQ or fix common_rnaseq_path.")
}
message("Sourcing shared machinery: ", .common_file)
source(.common_file)

# ---- verify the common file is CURRENT (not a stale copy) -------------------
# A stale 00_common_rnaseq.R can define .env() but predate later globals such as
# SCORE_PADJ_CUT, which fails cryptically ~40 lines into the analysis. Check up
# front and name the exact missing symbol(s).
.required_symbols <- c(
  ".env",
  "SCORE_PADJ_CUT",
  "PADJ_CUT",
  "TOP_PATHWAYS_PER_CLASS",
  "TOP_DECONV_CELLTYPES",
  "ROW_FONTSIZE",
  "ROW_WRAP",
  "CLUSTER_PALETTE",
  "assemble_panels",
  "write_cross_cohort_panel",
  "score_full",
  "gsea_full",
  "load_hallmark_sets",
  "run_hallmark_gsea",
  "run_progeny_estimate",
  "run_xcell2_estimate",
  "run_mcp_estimate",
  "run_one_vs_rest_de",
  "get_log_normalized_expression",
  "align_matrix_to_features"
)
.missing <- .required_symbols[!vapply(.required_symbols, exists, logical(1))]
if (length(.missing)) {
  stop("00_common_rnaseq.R is OUT OF DATE (or incomplete).\n",
       "  file sourced : ", .common_file, "\n",
       "  missing      : ", paste(.missing, collapse = ", "), "\n",
       "Update it from the current 00_common_rnaseq.R (the version that defines ",
       "SCORE_PADJ_CUT etc.) and re-run.")
}
message("Shared machinery OK (", length(.required_symbols), " required symbols present).")



# cross-cohort row-identity constraint is applied.
UNIFY_COHORTS <- FALSE

MMC2_XLSX <- .env(
  "FU_MMC2_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/mmc2.xlsx")

EXPR_SHEET <- .env("FU_EXPR_SHEET", "S1C. mRNA expression")
EXPR_SKIP  <- as.integer(.env("FU_EXPR_SKIP", "1"))

GLMNET_XLSX <- .env(
  "FU_GLMNET_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/GLMNET_FU_China_results.xlsx")

# >>> FDR cutoff for keeping classified samples (perm_FDR < FDR_CUT). <<<
# Replaces the old confidence-based filter. Env-overridable in the same style.
FDR_CUT           <- as.numeric(.env("FU_FDR_CUT", "0.05"))
FDR_COL           <- .env("FU_GLMNET_FDR_COL", "perm_FDR")
GLMNET_SAMPLE_COL <- .env("FU_GLMNET_SAMPLE_COL", "sample")
GLMNET_CLASS_COL  <- .env("FU_GLMNET_CLASS_COL",  "assigned_class")

# STIM ("immune scores") signature workbook (shared with Hanover/Canada).
STIM_XLSX <- .env(
  "STIM_SIGNATURES_XLSX",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/signatures_iCCA_Martin-Serrano_STIM.xlsx")

STIM_SHEET        <- .env("STIM_SIGNATURES_SHEET", "Signatures")
STIM_SCORE_METHOD <- .env("STIM_SCORE_METHOD", "ssgsea")
STIM_PADJ_CUT     <- as.numeric(.env("STIM_PADJ", as.character(SCORE_PADJ_CUT)))


# Data-type mode: auto | counts | normalized | lognormalized
DATA_MODE_REQ <- tolower(.env("RNA_DATA_MODE", "auto"))

# Redirect outputs to a FU-China folder and its own cache/tag.
OUT_DIR   <- ("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Supplementary_Figure_5/")


#CACHE_DIR <- file.path(OUT_DIR, "cache")
TAG       <- .env("RNA_TAG", "FU_China")


# ---- FU-China display names 

CLASS_NAMES <<- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_CCND3",
  "3" = "IDH1_NRTK1",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_ERRIFI1"
)
CLASS_LEVELS <- c("1", "2", "3", "4", "5", "6")

# Map the classifier's class column to canonical "1".."6" using CLASS_NAMES.
# Accepts: (a) bare integer 1..6, (b) a CLASS_NAMES label,
#          (c) a prefixed index ("Class_1", "ClassN", "cluster 3", "C2").
canonicalize_class <- function(x) {
  v <- trimws(as.character(x))
  out <- rep(NA_character_, length(v))
  is_int <- grepl("^[0-9]+$", v) & v %in% CLASS_LEVELS
  out[is_int] <- v[is_int]
  need <- is.na(out) & !is.na(v) & nzchar(v)
  out[need] <- names(CLASS_NAMES)[match(toupper(v[need]), toupper(CLASS_NAMES))]
  need <- is.na(out) & !is.na(v) & nzchar(v)
  pref <- sub("^(?:class|cluster|clust|grp|group|c)[ _.-]?([0-9]+)$", "\\1",
              v[need], ignore.case = TRUE)
  pref[!grepl("^[0-9]+$", pref) | !(pref %in% CLASS_LEVELS)] <- NA_character_
  out[need] <- pref
  out
}

# =============================================================================
# LOAD EXPRESSION + CLASS ASSIGNMENTS, THEN FILTER
# =============================================================================
message("Loading mRNA expression: ", MMC2_XLSX, " [", EXPR_SHEET, "]")
expr_raw <- readxl::read_excel(MMC2_XLSX, sheet = EXPR_SHEET, skip = EXPR_SKIP)
expr_raw <- as.data.frame(expr_raw, check.names = FALSE)

# First column = gene symbol; remaining columns = samples.
gene_col <- colnames(expr_raw)[1]
genes    <- make.unique(trimws(as.character(expr_raw[[1]])))
expr_mat <- as.matrix(expr_raw[, -1, drop = FALSE])
suppressWarnings(storage.mode(expr_mat) <- "double")
rownames(expr_mat) <- genes
colnames(expr_mat) <- trimws(colnames(expr_mat))
message("  raw expression: ", nrow(expr_mat), " genes x ", ncol(expr_mat), " samples")

message("\nLoading classifier results: ", GLMNET_XLSX)
GLMNET <- as.data.frame(readxl::read_excel(GLMNET_XLSX), check.names = FALSE)
stopifnot(GLMNET_SAMPLE_COL %in% colnames(GLMNET),
          GLMNET_CLASS_COL   %in% colnames(GLMNET))

# >>> FDR filter (perm_FDR < FDR_CUT) -- replaces the old confidence filter. <<<
# Rows with NA in the FDR column are dropped (NA comparison -> FALSE), matching
# `dplyr::filter(perm_FDR < 0.05)`.
if (FDR_COL %in% colnames(GLMNET)) {
  nb <- nrow(GLMNET)
  GLMNET <- GLMNET %>% dplyr::filter(.data[[FDR_COL]] < FDR_CUT)
  message("  ", FDR_COL, " < ", FDR_CUT, ": kept ", nrow(GLMNET), "/", nb)
} else {
  message("  NOTE: no '", FDR_COL, "' column found; using all classified samples.")
}

#  perm_FDR < 0.05: kept 241/246
class_df <- data.frame(
  sample   = trimws(as.character(GLMNET[[GLMNET_SAMPLE_COL]])),
  cluster  = canonicalize_class(GLMNET[[GLMNET_CLASS_COL]]),
  stringsAsFactors = FALSE
)
class_df <- class_df[!is.na(class_df$cluster) & class_df$sample != "", , drop = FALSE]
class_df <- class_df[!duplicated(class_df$sample), , drop = FALSE]

#[FILTER] classified samples: 241 | in expression matrix: 237
# ---- FILTER FIRST: keep only classified samples present in the expression ---
common_samples <- base::intersect(class_df$sample, colnames(expr_mat))
message("\n[FILTER] classified samples: ", nrow(class_df),
        " | in expression matrix: ", length(common_samples))
if (length(common_samples) < 6) stop("Fewer than 6 matched RNA-seq samples.")

sample_clusters <- class_df[class_df$sample %in% common_samples, , drop = FALSE]
sample_clusters$patient_id <- sample_clusters$sample
cluster_order <- base::intersect(CLASS_LEVELS, sort(unique(sample_clusters$cluster)))
sample_clusters$cluster <- factor(sample_clusters$cluster, levels = cluster_order)
sample_clusters <- sample_clusters[order(sample_clusters$cluster, sample_clusters$sample), ]

expr_mat <- expr_mat[, sample_clusters$sample, drop = FALSE]
# Drop all-NA / all-zero genes up front (keeps every analysis honest).
expr_mat <- expr_mat[rowSums(is.finite(expr_mat)) > 0, , drop = FALSE]
expr_mat <- expr_mat[rowSums(abs(expr_mat), na.rm = TRUE) > 0, , drop = FALSE]
message("[FILTER] expression after sample/gene filter: ",
        nrow(expr_mat), " genes x ", ncol(expr_mat), " samples")
message("[FILTER] class sizes: ",
        paste(names(table(sample_clusters$cluster)),
              as.integer(table(sample_clusters$cluster)),
              sep = "=", collapse = "  "))

#[FILTER] expression after sample/gene filter: 20052 genes x 237 samples
#[FILTER] class sizes: 1=63  2=73  3=17  4=23  5=18  6=43
# =============================================================================
# DATA-TYPE DIAGNOSTIC  ->  decide counts vs normalized vs lognormalized
# =============================================================================
vals <- as.numeric(expr_mat[is.finite(expr_mat)])
frac_int <- mean(abs(vals - round(vals)) < 1e-8)
mn <- min(vals); mx <- max(vals); md <- stats::median(vals)
q  <- stats::quantile(vals, c(0.5, 0.9, 0.99, 1), names = FALSE)
neg_frac <- mean(vals < 0)

message("\n================= [DATA-TYPE] S1C. mRNA expression =================")
message(sprintf("  values           : %s", format(length(vals), big.mark = ",")))
message(sprintf("  min / median / max: %.4g / %.4g / %.4g", mn, md, mx))
message(sprintf("  quantiles 50/90/99/100: %.4g / %.4g / %.4g / %.4g",
                q[1], q[2], q[3], q[4]))
message(sprintf("  fraction integer : %.3f", frac_int))
message(sprintf("  fraction < 0     : %.3f", neg_frac))

detected <-
  if (frac_int > 0.90 && neg_frac == 0 && mx > 50) {
    "counts"
  } else if (neg_frac == 0 && mx <= 30) {
    "lognormalized"      # e.g. log2(TPM+1), log2(FPKM+1)
  } else {
    "normalized"         # linear FPKM / TPM (or z-scored if neg present)
  }

DATA_MODE <- if (DATA_MODE_REQ == "auto") detected else DATA_MODE_REQ
message(sprintf("  detected mode    : %s", detected))
message(sprintf("  USING mode       : %s%s", DATA_MODE,
                if (DATA_MODE_REQ != "auto") "  (forced via RNA_DATA_MODE)" else ""))
if (neg_frac > 0)
  message("  NOTE: negative values present -> looks pre-standardised (z-scored); ",
          "GSEA/ssGSEA still valid; DESeq2 is NOT applicable.")
message("====================================================================\n")

# =============================================================================
# BUILD (a) log-expression for scoring tools, (b) one-vs-rest DE tables
# =============================================================================
# DE table shape expected by run_hallmark_gsea()/make_ranked_list():
#   columns: Cluster, Gene, baseMean, log2FoldChange, log2FoldChange_shrunk,
#            lfcSE, stat, pvalue, padj, shrink_method
run_de_limma <- function(logexpr, sample_clusters, dataset_name) {
  sc <- sample_clusters
  X  <- logexpr[, sc$sample, drop = FALSE]
  # keep expressed, non-constant genes
  keep <- (matrixStats::rowVars(X, na.rm = TRUE) > 0) &
    (rowMeans(is.finite(X)) == 1)
  X <- X[keep, , drop = FALSE]
  message("  [limma] genes tested: ", nrow(X))
  
  cl <- as.character(sc$cluster)
  cluster_order <- levels(sc$cluster)
  cluster_order <- cluster_order[cluster_order %in% cl]
  
  de_tables <- vector("list", length(cluster_order))
  names(de_tables) <- cluster_order
  for (cid in cluster_order) {
    grp <- factor(ifelse(cl == cid, "target", "rest"), levels = c("rest", "target"))
    if (sum(grp == "target") < 2 || sum(grp == "rest") < 2) {
      stop(dataset_name, ": class ", cid, " lacks enough target/rest samples.")
    }
    design <- stats::model.matrix(~ grp)
    fit <- limma::eBayes(limma::lmFit(X, design))
    tt  <- limma::topTable(fit, coef = "grptarget", number = Inf, sort.by = "none")
    df  <- data.frame(
      Cluster               = cid,
      Gene                  = rownames(tt),
      baseMean              = tt$AveExpr,
      log2FoldChange        = tt$logFC,
      log2FoldChange_shrunk = tt$logFC,
      lfcSE                 = NA_real_,
      stat                  = tt$t,
      pvalue                = tt$P.Value,
      padj                  = tt$adj.P.Val,
      shrink_method         = "limma",
      stringsAsFactors      = FALSE
    )
    de_tables[[cid]] <- df
    # readr::write_csv(
    #   df[order(df$padj), ],
    #   file.path(OUT_DIR, sprintf("DE_%s_class%s_%s.csv", dataset_name, cid, TAG))
    # )
  }
  list(de_tables = de_tables, cluster_order = cluster_order,
       sample_clusters = sc, filtered_counts = NULL)
}

if (DATA_MODE == "counts") {
  counts <- round(expr_mat); mode(counts) <- "integer"
  de <- run_one_vs_rest_de(counts, sample_clusters, COHORT)     # DESeq2 (00_common)
  cluster_order   <- de$cluster_order
  sample_clusters <- de$sample_clusters
  de_tables       <- de$de_tables
  expr <- get_log_normalized_expression(de$filtered_counts, sample_clusters, COHORT)
} else {
  logexpr <- if (DATA_MODE == "lognormalized") expr_mat else log2(expr_mat + 1)
  de <- run_de_limma(logexpr, sample_clusters, COHORT)
  cluster_order   <- de$cluster_order
  sample_clusters <- de$sample_clusters
  de_tables       <- de$de_tables
  expr <- logexpr[, sample_clusters$sample, drop = FALSE]
}
storage.mode(expr) <- "double"

class_sizes <- table(factor(as.character(sample_clusters$cluster), levels = cluster_order))

# `prep`/`computed` structure that assemble_panels()/write_cross_cohort_panel()
# expect (single cohort).
prep <- setNames(list(list(
  dataset_name = COHORT, counts = expr, de_tables = de_tables,
  cluster_order = cluster_order, class_sizes = class_sizes,
  sample_clusters = sample_clusters, expr = expr
)), COHORT)
cluster_order_ref <- cluster_order

# small helper to draw one single-cohort panel with the shared writer
draw_panel <- function(raw, panel_letter, collection, title, padj_cut,
                       positive_blocks, top_per_class = 0, top_n = 0,
                       stem, show_class_legend = FALSE) {
  panels <- assemble_panels(
    raw_by_cohort = setNames(list(raw), COHORT),
    panel_letter = panel_letter, collection = collection, title = title,
    padj_cut = padj_cut, positive_blocks = positive_blocks,
    top_per_class = top_per_class, top_n = top_n,
    cluster_order_ref = cluster_order_ref
  )
  write_cross_cohort_panel(
    panel_letter = panel_letter, panels_by_cohort = panels, computed = prep,
    figure_title = title, stem = stem, cohorts = COHORT,
    show_class_legend = show_class_legend
  )
}

# =============================================================================
# A -- HALLMARK GSEA
# =============================================================================
message("\n=== A: Hallmark GSEA ===")
hallmark_sets <- load_hallmark_sets()
res_hallmark  <- run_hallmark_gsea(de_tables, cluster_order, COHORT, hallmark_sets)
raw_hallmark  <- gsea_full(res_hallmark, cluster_order)
draw_panel(raw_hallmark, "A", "Hallmark GSEA", "A: Hallmark GSEA",
           padj_cut = PADJ_CUT, positive_blocks = TRUE,
           top_per_class = TOP_PATHWAYS_PER_CLASS,
           stem = sprintf("Figure_A_Hallmark_%s_%s", COHORT, TAG),
           show_class_legend = TRUE)

# =============================================================================
# B -- PROGENy
# =============================================================================
message("\n=== B: PROGENy ===")
est_progeny <- run_progeny_estimate(expr, COHORT)
raw_progeny <- score_full(est_progeny, sample_clusters, cluster_order, tag = "PROGENy")
draw_panel(raw_progeny, "B", "PROGENy", "B: PROGENy",
           padj_cut = SCORE_PADJ_CUT, positive_blocks = TRUE,
           stem = sprintf("Figure_B_PROGENy_%s_%s", COHORT, TAG),
           show_class_legend = TRUE)

# =============================================================================
# S -- STIM signatures  ("immune scores")
# =============================================================================
message("\n=== S: STIM signatures (immune scores) ===")
load_stim_signatures <- function(path, sheet = "Signatures") {
  if (!file.exists(path)) stop("[STIM] workbook not found: ", path)
  sig_tbl <- readxl::read_excel(path, sheet = sheet)
  signatures <- lapply(sig_tbl, function(col) {
    g <- trimws(as.character(col))
    unique(g[!is.na(g) & g != "" & toupper(g) != "NA"])
  })
  names(signatures) <- colnames(sig_tbl)
  signatures[vapply(signatures, length, integer(1)) > 0]
}

run_stim_ssgsea <- function(expr, signatures, dataset_name, method = STIM_SCORE_METHOD) {
  expr <- as.matrix(expr); storage.mode(expr) <- "double"
  gene_sets <- lapply(signatures, function(g) base::intersect(unique(g), rownames(expr)))
  gene_sets <- gene_sets[vapply(gene_sets, length, integer(1)) >= 1L]
  if (length(gene_sets) == 0) stop("[STIM] no signature genes matched expression rows.")
  for (nm in names(gene_sets))
    message(sprintf("  [STIM %s] %-34s %d/%d genes", dataset_name, nm,
                    length(gene_sets[[nm]]), length(signatures[[nm]])))
  gsva_exports <- getNamespaceExports("GSVA")
  scores <- tryCatch({
    if (method == "gsva") {
      if ("gsvaParam" %in% gsva_exports)
        GSVA::gsva(GSVA::gsvaParam(expr, gene_sets), verbose = FALSE)
      else GSVA::gsva(expr, gene_sets, method = "gsva", verbose = FALSE)
    } else {
      if ("ssgseaParam" %in% gsva_exports)
        GSVA::gsva(GSVA::ssgseaParam(expr, gene_sets, normalize = TRUE), verbose = FALSE)
      else GSVA::gsva(expr, gene_sets, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)
    }
  }, error = function(e) { message("  [STIM] failed: ", conditionMessage(e)); NULL })
  if (is.null(scores)) return(NULL)
  scores <- as.matrix(scores); storage.mode(scores) <- "double"; scores
}

# Fixed STIM display order (verbatim workbook names, incl. their spellings).
STIM_ORDER <- c(
  "Immune checkpoint Co-stimulatory", "Immune enrichment score",
  "Desmoplastic reaction", "ECM matrix index", "Myofibroblasts",
  "PD1 Signaling", "Activated Stroma", "Stromal enrichment score",
  "Complement", "Immune cell subsets B cells", "Immune cell subsets T cells",
  "Immune checkpoin Co-inhibitory", "Immune cell subsets NK cells",
  "Cytolytic Activity", "KRT19 signature", "iCCA with stem cell feautures",
  "Immune cell subsets Non-specific"
)

build_stim_panel <- function(raw, cluster_order, feature_order, padj_cut) {
  available <- rownames(raw$mat)
  final_features <- feature_order[feature_order %in% available]
  extra <- base::setdiff(available, feature_order)
  if (length(extra) > 0)
    message("[STIM] present but not in STIM_ORDER (appended): ",
            paste(extra, collapse = ", "))
  final_features <- c(final_features, extra)
  if (length(final_features) == 0) stop("[STIM] none of the signatures scored.")
  m  <- align_matrix_to_features(raw$mat,  final_features, cluster_order, NA_real_)
  pj <- align_matrix_to_features(raw$padj, final_features, cluster_order, 1)
  list(mat = m, padj = pj, stars = ifelse(pj < padj_cut, "*", ""),
       owner = setNames(rep(NA_character_, length(final_features)), final_features),
       collection = "STIM signatures", title = "STIM signatures",
       block_highlight = FALSE, row_fontsize = ROW_FONTSIZE, row_wrap = ROW_WRAP)
}

if (file.exists(STIM_XLSX)) {
  stim_signatures <- load_stim_signatures(STIM_XLSX, sheet = STIM_SHEET)
  message("  STIM signatures loaded: ", length(stim_signatures))
  est_stim <- run_stim_ssgsea(expr, stim_signatures, COHORT)
  raw_stim <- score_full(est_stim, sample_clusters, cluster_order, tag = "STIM")
  if (!is.null(raw_stim)) {
    stim_panel <- build_stim_panel(raw_stim, cluster_order, STIM_ORDER, STIM_PADJ_CUT)
    panels_stim <- setNames(list(list(S = stim_panel)), COHORT)
    write_cross_cohort_panel(
      panel_letter = "S", panels_by_cohort = panels_stim, computed = prep,
      figure_title = "STIM signatures (immune scores)",
      stem = sprintf("Figure_STIM_Signatures_%s_%s", COHORT, TAG),
      cohorts = COHORT, show_class_legend = TRUE
    )
  }
} else {
  warning("[STIM] workbook missing; skipping the immune-score panel: ", STIM_XLSX)
}

# =============================================================================
# C -- xCell2 (LM22)
# =============================================================================
message("\n=== C: xCell2 (LM22) ===")
est_xcell <- run_xcell2_estimate(expr, COHORT)
raw_xcell <- score_full(est_xcell, sample_clusters, cluster_order, tag = "xCell2")
if (!is.null(raw_xcell)) {
  draw_panel(raw_xcell, "C", "xCell2 (LM22)", "C: xCell2 (LM22)",
             padj_cut = SCORE_PADJ_CUT, positive_blocks = FALSE,
             top_n = TOP_DECONV_CELLTYPES,
             stem = sprintf("Figure_C_xCell2_LM22_%s_%s", COHORT, TAG),
             show_class_legend = TRUE)
} else {
  message("  xCell2 unavailable (package/reference); panel skipped.")
}

# =============================================================================
# D -- MCP-counter
# =============================================================================
message("\n=== D: MCP-counter ===")
est_mcp <- run_mcp_estimate(expr, COHORT)
raw_mcp <- score_full(est_mcp, sample_clusters, cluster_order, tag = "MCP-counter")
if (!is.null(raw_mcp)) {
  draw_panel(raw_mcp, "D", "MCP-counter", "D: MCP counter",
             padj_cut = SCORE_PADJ_CUT, positive_blocks = FALSE,
             top_n = TOP_DECONV_CELLTYPES,
             stem = sprintf("Figure_D_MCP_counter_%s_%s", COHORT, TAG),
             show_class_legend = TRUE)
} else {
  message("  MCP-counter unavailable (package absent); panel skipped.")
}

# =============================================================================
# CAF SUBTYPES  (ssGSEA boxplot, same look as 06_caf_subtypes_v2.R)
# =============================================================================
message("\n=== CAF subtypes ssGSEA ===")
caf_markers <- list(
  vCAF = c("ADIRF","RGS5","SPARCL1","CRIP1","NDUFA4L2","MYH11","MCAM","PDK4","FABP4","TINAGL1"),
  mCAF = c("POSTN","CTHRC1","COL1A1","COL6A3","FN1","COL3A1","MMP14","LUM","SPON2","COL5A1","IGFBP3"),
  apCAF = c("CXCL12","HLA-DRB1","CD74","HLA-DRA","RBP1","HLA-DPB1","COLEC11","TMEM56"),
  imCAF = c("CCL2","CCDC80","C3","SERPINF1","PTGDS","FBLN1","IGF1","CRABP2","MMP2","CTGF")
)
any_marker_gene <- unique(unlist(caf_markers))

CAF_OUT_DIR <- file.path(OUT_DIR)

CAF_PADJ_CUT   <- as.numeric(.env("CAF_PADJ", "0.05"))
CAF_P_CUT      <- as.numeric(.env("CAF_P", "0.01"))
CAF_BOX_WIDTH  <- as.numeric(.env("CAF_BOX_WIDTH", "0.6"))
CAF_BRACKET_GAP <- as.numeric(.env("CAF_BRACKET_GAP", "0.24"))
CAF_FIG_WIDTH  <- as.numeric(.env("CAF_FIG_WIDTH", "5"))
CAF_FIG_HEIGHT <- as.numeric(.env("CAF_FIG_HEIGHT", "8"))
CAF_MIN_CPM     <- as.numeric(.env("CAF_MIN_CPM", "1"))
CAF_MIN_SAMPLES <- as.integer(.env("CAF_MIN_SAMPLES", "10"))

# ---- CAF figure output formats ---------------------------------------------
# PNG (raster) and EPS (vector) are written side by side from the same ggplot.
# EPS goes through the Cairo PostScript device (grDevices::cairo_ps); if this R
# build has no Cairo we fall back to grDevices::postscript.
CAF_FIG_DPI  <- as.numeric(.env("CAF_FIG_DPI", "300"))
CAF_SAVE_PNG <- tolower(.env("CAF_SAVE_PNG", "1")) %in% c("1","true","yes","y")
CAF_SAVE_EPS <- tolower(.env("CAF_SAVE_EPS", "1")) %in% c("1","true","yes","y")
CAF_HAVE_CAIRO <- isTRUE(unname(base::capabilities("cairo")))

# PostScript has no alpha channel. The boxplots were drawn with alpha = 0.85,
# which Cairo would have to rasterise, turning the EPS into an embedded bitmap.
# Instead we pre-blend each cluster colour with the (white) panel background at
# the same 0.85 and draw with alpha = 1: pixel-identical output, fully vector.
CAF_FILL_ALPHA <- as.numeric(.env("CAF_FILL_ALPHA", "0.85"))
blend_with_white <- function(col, alpha) {
  rgbm <- grDevices::col2rgb(col)
  mixed <- alpha * rgbm + (1 - alpha) * 255
  out <- grDevices::rgb(mixed[1, ], mixed[2, ], mixed[3, ], maxColorValue = 255)
  stats::setNames(out, names(col))
}

# Save one assembled CAF figure as PNG and/or EPS; returns the paths written.
save_caf_figure <- function(plot, dir, stem, width, height) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- character(0)
  if (CAF_SAVE_PNG) {
    f <- file.path(dir, paste0(stem, ".png"))
    ggplot2::ggsave(f, plot = plot, width = width, height = height,
                    dpi = CAF_FIG_DPI, bg = "white")
    out <- c(out, f)
  }
  if (CAF_SAVE_EPS) {
    f <- file.path(dir, paste0(stem, ".eps"))
    ok <- tryCatch({
      if (CAF_HAVE_CAIRO) {
        ggplot2::ggsave(f, plot = plot, width = width, height = height,
                        device = grDevices::cairo_ps,
                        fallback_resolution = CAF_FIG_DPI, bg = "white")
      } else {
        ggplot2::ggsave(f, plot = plot, width = width, height = height,
                        device = function(filename, ...)
                          grDevices::postscript(file = filename, onefile = FALSE,
                                                horizontal = FALSE, paper = "special",
                                                bg = "white", ...))
      }
      TRUE
    }, error = function(e) { warning("[CAF] EPS export failed: ",
                                     conditionMessage(e)); FALSE })
    if (ok) out <- c(out, f)
  }
  out
}

fmt_padj <- function(p) ifelse(is.na(p), "",
                               ifelse(p < 0.001, "p_adj<0.001",
                                      paste0("p_adj=", formatC(p, format = "f", digits = 3))))

# Build a log-expression matrix appropriate for ssGSEA from whatever mode we're
# in: counts -> edgeR TMM logCPM; else -> reuse the log2 `expr`.
if (DATA_MODE == "counts") {
  dge  <- edgeR::DGEList(counts = round(expr_mat))
  keep <- rowSums(edgeR::cpm(dge) > CAF_MIN_CPM) >= CAF_MIN_SAMPLES
  keep[rownames(dge) %in% any_marker_gene] <- TRUE
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  dge  <- edgeR::calcNormFactors(dge, method = "TMM")
  caf_expr <- edgeR::cpm(dge, log = TRUE, prior.count = 1)
} else {
  caf_expr <- expr
}
missing_markers <- base::setdiff(any_marker_gene, rownames(caf_expr))
if (length(missing_markers) > 0)
  warning("[CAF] markers absent (skipped by GSVA): ",
          paste(missing_markers, collapse = ", "))

caf_scores <- GSVA::gsva(GSVA::ssgseaParam(expr = as.matrix(caf_expr),
                                           geneSets = caf_markers, normalize = TRUE))
caf_df <- as.data.frame(t(caf_scores)); caf_df$sample <- rownames(caf_df)
caf_df <- merge(caf_df, as.data.frame(sample_clusters)[, c("sample", "cluster")], by = "sample")
caf_df$Cohort <- COHORT

plot_df <- caf_df %>%
  tidyr::pivot_longer(cols = dplyr::all_of(names(caf_markers)),
                      names_to = "CAF_subtype", values_to = "ssGSEA_score") %>%
  dplyr::mutate(
    cluster     = as.character(cluster),
    Cluster     = ifelse(cluster %in% names(CLASS_NAMES), CLASS_NAMES[cluster], cluster),
    CAF_subtype = factor(CAF_subtype, levels = names(caf_markers))
  )
cluster_level_order <- c(base::unname(CLASS_NAMES),
                         base::setdiff(unique(plot_df$Cluster), base::unname(CLASS_NAMES)))
cluster_level_order <- cluster_level_order[cluster_level_order %in% plot_df$Cluster]
plot_df$Cluster <- factor(plot_df$Cluster, levels = cluster_level_order)
#readr::write_csv(plot_df, file.path(CAF_OUT_DIR, "caf_ssgsea_scores_by_cluster.csv"))

# One-vs-rest Wilcoxon + BH stars per CAF subtype.
star_df <- plot_df %>%
  dplyr::group_by(CAF_subtype) %>%
  dplyr::group_modify(function(.x, .key) {
    cl <- as.character(.x$Cluster); lv <- levels(plot_df$Cluster); lv <- lv[lv %in% cl]
    pvals <- setNames(rep(NA_real_, length(lv)), lv)
    for (g in lv) {
      inside  <- .x$ssGSEA_score[cl == g]; outside <- .x$ssGSEA_score[cl != g]
      inside  <- inside[is.finite(inside)]; outside <- outside[is.finite(outside)]
      if (length(inside) < 2 || length(outside) < 2) next
      if (length(unique(c(inside, outside))) < 2) { pvals[g] <- 1; next }
      pvals[g] <- tryCatch(
        suppressWarnings(stats::wilcox.test(inside, outside, exact = FALSE)$p.value),
        error = function(e) NA_real_)
    }
    padj <- stats::p.adjust(pvals, method = "BH")
    ymax <- tapply(.x$ssGSEA_score, factor(cl, levels = lv), max, na.rm = TRUE)
    span <- diff(range(.x$ssGSEA_score, na.rm = TRUE))
    data.frame(Cluster = factor(lv, levels = levels(plot_df$Cluster)),
               p = base::unname(pvals[lv]), padj = base::unname(padj[lv]),
               y = as.numeric(ymax[lv]) + 0.04 * span, stringsAsFactors = FALSE)
  }) %>% dplyr::ungroup() %>%
  dplyr::mutate(star = ifelse(!is.na(padj) & padj < CAF_PADJ_CUT,
                              paste0("*\n", fmt_padj(padj)), ""))
#readr::write_csv(star_df, file.path(CAF_OUT_DIR, "caf_ssgsea_onevsrest_wilcox_BH.csv"))

# Pairwise Wilcoxon + BH per subtype (drawn as brackets where raw p < CAF_P_CUT).
pairwise_df <- plot_df %>%
  dplyr::group_by(CAF_subtype) %>%
  dplyr::group_modify(function(.x, .key) {
    cl <- as.character(.x$Cluster); lv <- levels(plot_df$Cluster); lv <- lv[lv %in% cl]
    if (length(lv) < 2) return(data.frame())
    combos <- utils::combn(lv, 2)
    pvals <- apply(combos, 2, function(pair) {
      a <- .x$ssGSEA_score[cl == pair[1]]; b <- .x$ssGSEA_score[cl == pair[2]]
      a <- a[is.finite(a)]; b <- b[is.finite(b)]
      if (length(a) < 2 || length(b) < 2) return(NA_real_)
      if (length(unique(c(a, b))) < 2) return(1)
      tryCatch(suppressWarnings(stats::wilcox.test(a, b, exact = FALSE)$p.value),
               error = function(e) NA_real_)
    })
    padj <- stats::p.adjust(pvals, method = "BH")
    data.frame(group1 = combos[1, ], group2 = combos[2, ],
               p = pvals, padj = padj, stringsAsFactors = FALSE)
  }) %>% dplyr::ungroup() %>%
  dplyr::mutate(
    fdr_sig = !is.na(padj) & padj < CAF_PADJ_CUT,
    drawn   = !is.na(p) & p < CAF_P_CUT,
    label   = ifelse(drawn, paste0("*\n", fmt_padj(padj)), "")
  )
pairwise_df$significant <- pairwise_df$drawn
# readr::write_csv(
#   pairwise_df %>% dplyr::select(CAF_subtype, group1, group2, p, padj, fdr_sig, drawn),
#   file.path(CAF_OUT_DIR, "caf_ssgsea_pairwise_wilcox_BH.csv")
# )

n_clusters_present <- nlevels(plot_df$Cluster)
cluster_colors <- setNames(base::unname(CLUSTER_PALETTE[
  base::match(levels(plot_df$Cluster), CLASS_NAMES)]), levels(plot_df$Cluster))
cluster_colors[is.na(cluster_colors)] <- "grey60"
# Opaque equivalents of the alpha-0.85 fills, for a vector-safe EPS (see above).
cluster_fills <- blend_with_white(cluster_colors, CAF_FILL_ALPHA)

pairwise_layer <- NULL
if (any(pairwise_df$significant)) {
  panel_top  <- tapply(plot_df$ssGSEA_score, plot_df$CAF_subtype, max, na.rm = TRUE)
  panel_span <- tapply(plot_df$ssGSEA_score, plot_df$CAF_subtype,
                       function(v) diff(range(v, na.rm = TRUE)))
  bracket_df <- pairwise_df %>%
    dplyr::filter(significant) %>%
    dplyr::group_by(CAF_subtype) %>%
    dplyr::mutate(
      .top  = panel_top[as.character(CAF_subtype)],
      .span = panel_span[as.character(CAF_subtype)],
      y.position = .top + .span * (0.12 + CAF_BRACKET_GAP * (dplyr::row_number() - 1))
    ) %>% dplyr::ungroup()
  pairwise_layer <- ggpubr::stat_pvalue_manual(
    bracket_df, label = "label", tip.length = 0.01, bracket.size = 0.3,
    size = 2.6, lineheight = 0.85, inherit.aes = FALSE)
}
if (any(pairwise_df$significant)) {
  max_brackets <- max(table(droplevels(
    pairwise_df$CAF_subtype[pairwise_df$significant])))
  top_expand <- 0.15 + (CAF_BRACKET_GAP - 0.06) * max_brackets
} else top_expand <- 0.12

p_caf <- ggplot(plot_df, aes(x = Cluster, y = ssGSEA_score, fill = Cluster)) +
  geom_boxplot(width = CAF_BOX_WIDTH, outlier.size = 0.6, lwd = 0.35, alpha = 1) +
  facet_grid(CAF_subtype ~ Cohort, scales = "free_y", switch = "y") +
  geom_text(data = star_df, aes(x = Cluster, y = y, label = star),
            inherit.aes = FALSE, vjust = 0, size = 2.6, lineheight = 0.85,
            fontface = "bold") +
  pairwise_layer +
  scale_fill_manual(values = cluster_fills) +
  scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, top_expand))) +
  labs(title = "CAF subtype ssGSEA across DNA classes",
       subtitle = sprintf(paste0("brackets: pairwise Wilcoxon drawn at raw p < %.2g ",
                                 "(* significant); label shows p_adj (BH). ",
                                 "Below each cluster: one-vs-rest Wilcoxon."), CAF_P_CUT),
       x = "DNA class", y = "ssGSEA score") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7),
        plot.subtitle = element_text(size = 7, colour = "grey30"),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(size = 8, face = "bold"),
        strip.placement = "outside",
        panel.grid.minor = element_blank(),
        panel.spacing = grid::unit(4, "mm"))

caf_files <- save_caf_figure(p_caf, CAF_OUT_DIR, "caf_ssgsea_by_cluster_box",
                             width = CAF_FIG_WIDTH, height = CAF_FIG_HEIGHT)
message("  CAF figure: ", paste(caf_files, collapse = "\n              "))

message("\nDone. All FU-China RNA figures written to: ", OUT_DIR)