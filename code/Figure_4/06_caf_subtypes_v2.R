#!/usr/bin/env Rscript
# =============================================================================
# 06_caf_subtypes.R  --  CAF subtype ssGSEA across genetic clusters
#                        Hanover and Canada, side by side.
#
# 1. Load both cohorts (counts + sample<->cluster) from 00_common_rnaseq.R,
#    so the clustering (alpha_0_5_K_6) and ID mapping match every other figure.
# 2. Per cohort: TMM + log2-CPM (edgeR), then ssGSEA per CAF subtype
#    (vCAF / mCAF / apCAF / imCAF), each cohort normalised on its own data.
# 3. Boxplot of ssGSEA score per CAF subtype x cluster, faceted with the two
#    cohorts as adjacent columns (Hanover | Canada).
#
# Output (same folder as before): OUT_DIR/caf_ssgsea/
#   -> caf_ssgsea_scores_by_cluster.csv   (now carries a Cohort column)
#   -> caf_ssgsea_by_cluster_boxplot.png  (Hanover + Canada side by side)
# =============================================================================

suppressWarnings(source(file.path(
  dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
  "00_common_rnaseq.R"
)))
if (!exists("load_cohorts")) source("00_common_rnaseq.R")

suppressPackageStartupMessages({
  library(edgeR)
  library(GSVA)
  library(ggplot2)
  library(ggpubr)   # stat_compare_means for boxplot p-values
})

set.seed(42)

# -----------------------------------------------------------------------------
# CAF MARKER GENE SETS
# -----------------------------------------------------------------------------
caf_markers <- list(
  vCAF = c("ADIRF", "RGS5", "SPARCL1", "CRIP1", "NDUFA4L2",
           "MYH11", "MCAM", "PDK4", "FABP4", "TINAGL1"),
  mCAF = c("POSTN", "CTHRC1", "COL1A1", "COL6A3", "FN1",
           "COL3A1", "MMP14", "LUM", "SPON2", "COL5A1", "IGFBP3"),
  apCAF = c("CXCL12", "HLA-DRB1", "CD74", "HLA-DRA",
            "RBP1", "HLA-DPB1", "COLEC11", "TMEM56"),
  imCAF = c("CCL2", "CCDC80", "C3", "SERPINF1", "PTGDS",
            "FBLN1", "IGF1", "CRABP2", "MMP2", "CTGF")
)
any_marker_gene <- unique(unlist(caf_markers))

# -----------------------------------------------------------------------------
# CAF-specific parameters
# -----------------------------------------------------------------------------
min_lib_size_cpm <- as.numeric(.env("CAF_MIN_CPM", "1"))    # CPM threshold
min_samples_expr <- as.integer(.env("CAF_MIN_SAMPLES", "10")) # in >= N samples

# same output folder as before
out_dir <- .env("CAF_OUT_DIR", OUT_DIR)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# figure size -- landscape by default (wide and short). The panel grid is
# 2 cohorts (columns) x 4 CAF subtypes (rows), so a wide/low canvas reads best.
# Override via env if a panel gets cramped (e.g. taller when brackets stack).
FIG_WIDTH_IN  <- as.numeric(.env("CAF_FIG_WIDTH",  "6"))
FIG_HEIGHT_IN <- as.numeric(.env("CAF_FIG_HEIGHT", "8"))

# -----------------------------------------------------------------------------
# PLOT STYLE
#   CAF_PLOT_TYPE = "box" (default) or "violin"
#   CAF_BOX_WIDTH < 1 leaves a gap BETWEEN the per-cluster boxes/violins;
#     smaller -> more space. 0.6 gives a clear gap; 1.0 = touching.
#   CAF_PADJ = star cutoff for the on-plot 1-vs-rest Wilcoxon+BH test.
# -----------------------------------------------------------------------------
CAF_PLOT_TYPE <- tolower(.env("CAF_PLOT_TYPE", "box"))     # "box" | "violin"
if (!CAF_PLOT_TYPE %in% c("box", "violin")) {
  warning("CAF_PLOT_TYPE must be 'box' or 'violin'; falling back to 'box'.")
  CAF_PLOT_TYPE <- "box"
}
CAF_BOX_WIDTH <- as.numeric(.env("CAF_BOX_WIDTH", "0.6"))  # <1 => gaps between
CAF_PADJ_CUT  <- as.numeric(.env("CAF_PADJ", "0.05"))      # star / FDR cutoff

# Which p-value decides whether a pairwise bracket is DRAWN:
#   "p"    -> nominal: draw every pair with RAW p < CAF_P_CUT (no MT correction)
#   "padj" -> FDR:     draw only pairs with BH-adjusted p < CAF_PADJ_CUT
# Either way the label shows BOTH p and p_adj so nominal vs FDR-significant is
# always visible. Default is "p" (show all nominally significant pairs).
CAF_BRACKET_METRIC <- tolower(.env("CAF_BRACKET_METRIC", "p"))  # "p" | "padj"
if (!CAF_BRACKET_METRIC %in% c("p", "padj")) {
  warning("CAF_BRACKET_METRIC must be 'p' or 'padj'; falling back to 'p'.")
  CAF_BRACKET_METRIC <- "p"
}
CAF_P_CUT <- as.numeric(.env("CAF_P", "0.01"))            # raw-p cutoff for "p"

# Vertical gap between stacked pairwise brackets, as a fraction of each panel's
# score range. Bigger = more space between the p_adj lines. Raise this if the
# labels look cramped in the busy panels. Default 0.26 (was 0.20).
CAF_BRACKET_GAP <- as.numeric(.env("CAF_BRACKET_GAP", "0.24"))

# Pairwise comparisons drawn as brackets. "none" (default) keeps only the
# one-vs-rest * stars; "brackets" ADDS a bracket for every cluster pair whose
# pairwise Wilcoxon BH-adjusted p < CAF_PADJ_CUT (within each Cohort x subtype).
CAF_PAIRWISE <- tolower(.env("CAF_PAIRWISE", "brackets"))  # "none" | "brackets"
if (!CAF_PAIRWISE %in% c("none", "brackets")) {
  warning("CAF_PAIRWISE must be 'none' or 'brackets'; falling back to 'none'.")
  CAF_PAIRWISE <- "none"
}

# -----------------------------------------------------------------------------
# ssGSEA for CAF subtypes on one cohort (independent normalisation)
# -----------------------------------------------------------------------------
caf_ssgsea_cohort <- function(counts, sample_clusters, cohort_name) {
  # keep only matched samples, oriented gene x sample by load_cohorts()
  counts <- counts[, sample_clusters$sample, drop = FALSE]
  stopifnot(any(rownames(counts) %in% any_marker_gene))
  storage.mode(counts) <- "double"

  message(sprintf("  [%s] %d genes x %d samples",
                  cohort_name, nrow(counts), ncol(counts)))

  dge  <- DGEList(counts = counts)
  keep <- rowSums(cpm(dge) > min_lib_size_cpm) >= min_samples_expr
  keep[rownames(dge) %in% any_marker_gene] <- TRUE   # never drop a marker
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  dge  <- calcNormFactors(dge, method = "TMM")
  log_cpm <- cpm(dge, log = TRUE, prior.count = 1)   # genes x samples

  missing_markers <- setdiff(any_marker_gene, rownames(log_cpm))
  if (length(missing_markers) > 0) {
    warning(sprintf("[%s] markers absent (skipped by GSVA): %s",
                    cohort_name, paste(missing_markers, collapse = ", ")))
  }

  # GSVA >= 1.50 param-object interface. For older GSVA replace with:
  #   gsva(log_cpm, caf_markers, method = "ssgsea", ssgsea.norm = TRUE)
  scores <- gsva(ssgseaParam(expr = log_cpm, geneSets = caf_markers,
                             normalize = TRUE))          # subtypes x samples

  df <- as.data.frame(t(scores))
  df$sample <- rownames(df)
  df <- merge(df,
              sample_clusters[, c("sample", "cluster")],
              by = "sample")
  df$Cohort <- cohort_name
  df
}

# -----------------------------------------------------------------------------
# RUN both cohorts
# -----------------------------------------------------------------------------
message("Loading cohorts (counts + cluster assignments)...")
inputs <- load_cohorts()

message("Running CAF ssGSEA per cohort...")
per_cohort <- lapply(names(inputs), function(cn) {
  caf_ssgsea_cohort(inputs[[cn]]$counts, inputs[[cn]]$sample_clusters, cn)
})
scores_wide <- do.call(rbind, per_cohort)

# -----------------------------------------------------------------------------
# RESHAPE LONG + label clusters / cohorts
# -----------------------------------------------------------------------------
plot_df <- scores_wide |>
  tidyr::pivot_longer(cols = dplyr::all_of(names(caf_markers)),
                      names_to = "CAF_subtype", values_to = "ssGSEA_score") |>
  dplyr::mutate(
    cluster     = as.character(cluster),
    Cluster     = ifelse(cluster %in% names(CLASS_NAMES),
                         CLASS_NAMES[cluster], cluster),
    CAF_subtype = factor(CAF_subtype, levels = names(caf_markers)),
    Cohort      = factor(Cohort, levels = intersect(UNIFY_COHORT_NAMES, unique(Cohort)))
  )

cluster_level_order <- c(unname(CLASS_NAMES),
                         setdiff(unique(plot_df$Cluster), unname(CLASS_NAMES)))
plot_df$Cluster <- factor(plot_df$Cluster, levels = cluster_level_order)

readr::write_csv(plot_df, file.path(out_dir, "caf_ssgsea_scores_by_cluster.csv"))

# -----------------------------------------------------------------------------
# ON-PLOT SIGNIFICANCE: one-vs-rest, exactly like the heatmap panels.
#   For each Cohort x CAF_subtype x Cluster: two-sided Wilcoxon rank-sum of
#   that cluster's scores vs ALL other clusters (one-vs-rest), then BH-adjust
#   across the clusters WITHIN each Cohort x CAF_subtype panel. A cluster gets
#   a "*" when its BH-adjusted p < CAF_PADJ_CUT.
# -----------------------------------------------------------------------------
star_df <- plot_df |>
  dplyr::group_by(Cohort, CAF_subtype) |>
  dplyr::group_modify(function(.x, .key) {
    cl <- as.character(.x$Cluster)
    lv <- levels(plot_df$Cluster)
    lv <- lv[lv %in% cl]
    pvals <- setNames(rep(NA_real_, length(lv)), lv)
    for (g in lv) {
      inside  <- .x$ssGSEA_score[cl == g]
      outside <- .x$ssGSEA_score[cl != g]
      inside  <- inside[is.finite(inside)]
      outside <- outside[is.finite(outside)]
      if (length(inside) < 2 || length(outside) < 2) next
      if (length(unique(c(inside, outside))) < 2) { pvals[g] <- 1; next }
      pvals[g] <- tryCatch(
        suppressWarnings(stats::wilcox.test(inside, outside, exact = FALSE)$p.value),
        error = function(e) NA_real_
      )
    }
    padj <- stats::p.adjust(pvals, method = "BH")
    # star y-position: just above the top of each cluster's data in this panel
    ymax <- tapply(.x$ssGSEA_score, factor(cl, levels = lv), max, na.rm = TRUE)
    span <- diff(range(.x$ssGSEA_score, na.rm = TRUE))
    data.frame(
      Cluster = factor(lv, levels = levels(plot_df$Cluster)),
      p = unname(pvals[lv]),
      padj = unname(padj[lv]),
      y = as.numeric(ymax[lv]) + 0.04 * span,
      stringsAsFactors = FALSE
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    # star + numeric adjusted-p on a second line, e.g. "*\np_adj=0.033"
    star = ifelse(!is.na(padj) & padj < CAF_PADJ_CUT,
                  paste0("*\n", fmt_padj(padj)), "")
  )

# Persist the exact numbers behind the stars.
readr::write_csv(
  star_df |> dplyr::select(Cohort, CAF_subtype, Cluster, p, padj, star),
  file.path(out_dir, "caf_ssgsea_onevsrest_wilcox_BH.csv")
)

# -----------------------------------------------------------------------------
# PAIRWISE COMPARISONS (cluster A vs cluster B), for the bracket overlay.
#   For each Cohort x CAF_subtype: two-sided Wilcoxon rank-sum for every pair
#   of clusters, BH-adjusted across all pairs WITHIN that panel. Always
#   computed and written to CSV; only DRAWN when CAF_PAIRWISE == "brackets",
#   and then only for pairs with padj < CAF_PADJ_CUT.
# -----------------------------------------------------------------------------
pw_sig_to_star <- function(p) ifelse(p < 0.001, "***",
                             ifelse(p < 0.01,  "**",
                             ifelse(p < 0.05,  "*", "ns")))

# Numeric adjusted-p shown next to each star, e.g. "p_adj=0.033" (or the very
# small values as "p_adj<0.001"). Two significant digits after the point keeps
# the bracket labels compact while staying defensible for the thesis.
fmt_padj <- function(p) ifelse(is.na(p), "",
                        ifelse(p < 0.001, "p_adj<0.001",
                               paste0("p_adj=", formatC(p, format = "f", digits = 3))))
fmt_p <- function(p) ifelse(is.na(p), "",
                     ifelse(p < 0.001, "p<0.001",
                            paste0("p=", formatC(p, format = "f", digits = 3))))

pairwise_df <- plot_df |>
  dplyr::group_by(Cohort, CAF_subtype) |>
  dplyr::group_modify(function(.x, .key) {
    cl <- as.character(.x$Cluster)
    lv <- levels(plot_df$Cluster); lv <- lv[lv %in% cl]
    if (length(lv) < 2) return(data.frame())
    combos <- utils::combn(lv, 2)
    pvals <- apply(combos, 2, function(pair) {
      a <- .x$ssGSEA_score[cl == pair[1]]
      b <- .x$ssGSEA_score[cl == pair[2]]
      a <- a[is.finite(a)]; b <- b[is.finite(b)]
      if (length(a) < 2 || length(b) < 2) return(NA_real_)
      if (length(unique(c(a, b))) < 2) return(1)
      tryCatch(
        suppressWarnings(stats::wilcox.test(a, b, exact = FALSE)$p.value),
        error = function(e) NA_real_
      )
    })
    padj <- stats::p.adjust(pvals, method = "BH")
    data.frame(
      group1 = combos[1, ],
      group2 = combos[2, ],
      p = pvals,
      padj = padj,
      stringsAsFactors = FALSE
    )
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    fdr_sig = !is.na(padj) & padj < CAF_PADJ_CUT,
    # which pairs get a bracket, per CAF_BRACKET_METRIC
    drawn = if (CAF_BRACKET_METRIC == "padj") fdr_sig
            else !is.na(p) & p < CAF_P_CUT,
    # label: stars from raw p, then both p and p_adj on their own lines. A pair
    # that also clears FDR gets a dagger so nominal vs FDR-significant is clear.
    # brackets are only drawn for pairs with raw p < cutoff, so every drawn pair
    # gets a single "*" (no ** / *** gradation) and its p_adj below it.
    label = ifelse(drawn, paste0("*\n", fmt_padj(padj)), "")
  )
# keep `significant` as an alias for the drawn set (used downstream)
pairwise_df$significant <- pairwise_df$drawn

readr::write_csv(
  pairwise_df |> dplyr::select(Cohort, CAF_subtype, group1, group2,
                               p, padj, fdr_sig, drawn),
  file.path(out_dir, "caf_ssgsea_pairwise_wilcox_BH.csv")
)

# -----------------------------------------------------------------------------
# BOXPLOT: ssGSEA per CAF subtype x cluster; cohorts as adjacent columns
# -----------------------------------------------------------------------------
n_clusters_present <- nlevels(plot_df$Cluster)
if (n_clusters_present > length(CLUSTER_PALETTE)) {
  warning(sprintf("%d clusters but CLUSTER_PALETTE has %d colours -- extend it.",
                  n_clusters_present, length(CLUSTER_PALETTE)))
}
cluster_colors <- setNames(CLUSTER_PALETTE[seq_len(n_clusters_present)],
                           levels(plot_df$Cluster))

# Geometry layer: box or violin, both narrowed (width<1) so gaps open between
# the per-cluster shapes. A violin gets a slim inner boxplot for the median/IQR.
geom_layer <- if (CAF_PLOT_TYPE == "violin") {
  list(
    geom_violin(width = CAF_BOX_WIDTH, alpha = 0.85, lwd = 0.35,
                scale = "width", trim = TRUE),
    geom_boxplot(width = CAF_BOX_WIDTH * 0.18, outlier.shape = NA,
                 lwd = 0.3, fill = "white", alpha = 0.9)
  )
} else {
  list(
    geom_boxplot(width = CAF_BOX_WIDTH, outlier.size = 0.6,
                 lwd = 0.35, alpha = 0.85)
  )
}

# Bracket overlay for significant pairs. Only the pairs that passed BH within
# their panel are drawn; y.position is STACKED above each panel's data so the
# brackets ladder upward without overlapping the shapes or each other.
pairwise_layer <- NULL
if (CAF_PAIRWISE == "brackets" && any(pairwise_df$significant)) {
  panel_top  <- tapply(plot_df$ssGSEA_score,
                       list(plot_df$Cohort, plot_df$CAF_subtype), max, na.rm = TRUE)
  panel_span <- tapply(plot_df$ssGSEA_score,
                       list(plot_df$Cohort, plot_df$CAF_subtype),
                       function(v) diff(range(v, na.rm = TRUE)))
  bracket_df <- pairwise_df |>
    dplyr::filter(significant) |>
    dplyr::group_by(Cohort, CAF_subtype) |>
    dplyr::mutate(
      .top  = panel_top[cbind(as.character(Cohort), as.character(CAF_subtype))],
      .span = panel_span[cbind(as.character(Cohort), as.character(CAF_subtype))],
      # two-line label (star / "p_adj=...") -> gap set by CAF_BRACKET_GAP
      y.position = .top + .span * (0.12 + CAF_BRACKET_GAP * (dplyr::row_number() - 1))
    ) |>
    dplyr::ungroup()
  pairwise_layer <- ggpubr::stat_pvalue_manual(
    bracket_df, label = "label",
    tip.length = 0.01, bracket.size = 0.3, size = 2.6, lineheight = 0.85,
    inherit.aes = FALSE
  )
}

# Top headroom: scale with the BUSIEST panel so a single bracket doesn't leave a
# huge empty band, while a 5-6 bracket ladder still clears. Each stacked bracket
# needs ~0.20 of the span (set above) plus room for its two-line label.
if (CAF_PAIRWISE == "brackets" && any(pairwise_df$significant)) {
  max_brackets <- max(table(interaction(
    pairwise_df$Cohort[pairwise_df$significant],
    pairwise_df$CAF_subtype[pairwise_df$significant], drop = TRUE)))
  # headroom tracks the gap so a wider CAF_BRACKET_GAP still clears the ceiling
  top_expand <- 0.15 + (CAF_BRACKET_GAP - 0.06) * max_brackets
} else {
  top_expand <- 0.12
}

p <- ggplot(plot_df, aes(x = Cluster, y = ssGSEA_score, fill = Cluster)) +
  geom_layer +
  facet_grid(CAF_subtype ~ Cohort, scales = "free_y", switch = "y") +
  # one-vs-rest Wilcoxon+BH stars, one per cluster, above its shape
  geom_text(data = star_df, aes(x = Cluster, y = y, label = star),
            inherit.aes = FALSE, vjust = 0, size = 2.6, lineheight = 0.85,
            fontface = "bold") +
  pairwise_layer +
  scale_fill_manual(values = cluster_colors) +
  # extra headroom at the top so stars / brackets are never clipped
  scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, top_expand))) +
  labs(
    title = sprintf("CAF subtype ssGSEA across genetic clusters (%s)", CAF_PLOT_TYPE),
    subtitle = if (CAF_PAIRWISE == "brackets")
      sprintf(paste0("brackets: pairwise Wilcoxon drawn at %s < %.2g ",
                     "(* = significant); label shows p_adj (BH). ",
                     "Below each cluster: one-vs-rest Wilcoxon."),
              ifelse(CAF_BRACKET_METRIC == "padj", "BH-adjusted p", "raw p"),
              ifelse(CAF_BRACKET_METRIC == "padj", CAF_PADJ_CUT, CAF_P_CUT))
    else
      "* : one-vs-rest Wilcoxon, BH-adjusted p < cutoff (within cohort x subtype)",
    x = "Genetic cluster",
    y = "ssGSEA score"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    plot.subtitle = element_text(size = 7, colour = "grey30"),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(size = 8, face = "bold"),
    strip.placement = "outside",
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(4, "mm")
  )

out_png <- file.path(out_dir, sprintf("caf_ssgsea_by_cluster_%s.png", CAF_PLOT_TYPE))
ggsave_both(out_png, plot = p, width = FIG_WIDTH_IN, height = FIG_HEIGHT_IN, dpi = 300)

message("\nDone. Outputs written to: ", out_dir)
message(" -> caf_ssgsea_scores_by_cluster.csv")
message(" -> caf_ssgsea_onevsrest_wilcox_BH.csv   (numbers behind the * stars)")
message(" -> caf_ssgsea_pairwise_wilcox_BH.csv    (all cluster-pair comparisons)")
message(" -> ", basename(out_png), "  (Hanover + Canada side by side, ", CAF_PLOT_TYPE, ")")
