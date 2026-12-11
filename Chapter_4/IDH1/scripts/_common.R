# =============================================================================
# _common.R -- shared theme, palette and gene-set definitions.
# Sourced by 01..07. Keeps figure styling and set membership in ONE place.
# =============================================================================

suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

# ----- figure style: large readable text, outward ticks, no legend box --------
theme_icca <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey94", colour = NA),
      strip.text   = element_text(size = base_size * 0.95, face = "bold"),
      plot.title   = element_text(size = base_size * 1.25, face = "bold"),
      plot.subtitle= element_text(size = base_size * 0.95, colour = "grey30"),
      plot.caption = element_text(size = base_size * 0.8, colour = "grey40", hjust = 0),
      axis.ticks.length = unit(-0.12, "cm"),
      legend.key = element_blank(),
      legend.background = element_blank()
    )
}
# cluster colours chosen to match the existing deck (C1 blue .. C5 cyan)
CLUST_COL <- c(C1 = "#7C9FD4", C2 = "#4C9A52", C3 = "#D4B93C",
               C4 = "#C9437E", C5 = "#6FCBE8")
RESP_COL  <- c(DC = "#1B7837", PD = "#B2182B")

# ----- gene sets --------------------------------------------------------------
# Hallmark programmes carried through the analysis (slide 20 list).
HALLMARK_SETS <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_BILE_ACID_METABOLISM",
  "HALLMARK_XENOBIOTIC_METABOLISM", "HALLMARK_FATTY_ACID_METABOLISM"
)

# Curated sets. MHC-I is the classical antigen-processing-and-presentation axis;
# CAF/ECM is the activated-fibroblast programme; HEPATOCYTE is the normal-liver
# admixture probe used as the critical control in 02_admixture_control.R.
CUSTOM_SETS <- list(
  MHC_I_ANTIGEN_PRESENTATION = c("HLA-A","HLA-B","HLA-C","HLA-E","B2M","TAP1","TAP2",
                                 "TAPBP","PSMB8","PSMB9","NLRC5","CALR","CANX","ERAP1"),
  MHC_II                     = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1",
                                 "HLA-DQB1","HLA-DMA","HLA-DMB","CD74","CIITA"),
  CAF_ECM                    = c("FAP","PDGFRB","ACTA2","THY1","COL1A1","COL1A2","COL3A1",
                                 "COL5A1","FN1","POSTN","LUM","DCN","SPARC","TAGLN","MMP2"),
  HEPATOCYTE                 = c("ALB","APOA1","APOA2","APOB","APOC3","SERPINA1","TF","TTR",
                                 "FGA","FGB","FGG","CYP2E1","CYP3A4","HP","AHSG","HNF4A",
                                 "ASGR1","CPS1","TAT","F2"),
  CYTOTOXIC_T                = c("CD8A","CD8B","GZMA","GZMB","GZMK","PRF1","IFNG","CXCL9",
                                 "CXCL10","CXCL13"),
  MAPK_OUTPUT                = c("DUSP4","DUSP6","SPRY2","SPRY4","ETV4","ETV5","PHLDA1",
                                 "EPHA2","CCND1")
)

MAPK_GENES <- c("KRAS","NRAS","HRAS","BRAF","MAP2K1","NF1")

# ----- scoring ----------------------------------------------------------------
# Mean standardized expression across set members. Genes shared by >1 of the
# selected panel are dropped first, so the programmes are as near-orthogonal as
# the annotation allows. Reported coverage makes the cost of that explicit.
# `protect` names sets that are kept verbatim. The curated readouts (MHC-I,
# CAF/ECM, cytotoxic T) deliberately share genes with the Hallmark IFN sets --
# that overlap IS the biology -- so trimming them to unique genes would delete
# the measurement. They are excluded from the de-duplication on both sides and
# their residual overlap is reported by set_overlap() instead of being hidden.
build_orthogonal_sets <- function(set_list, min_genes = 5, protect = character()) {
  free <- setdiff(names(set_list), protect)
  tab  <- table(unlist(set_list[free], use.names = FALSE))
  unique_genes <- names(tab)[tab == 1]
  orth <- set_list
  orth[free] <- lapply(set_list[free], function(g) intersect(g, unique_genes))
  keep <- vapply(orth, length, integer(1)) >= min_genes
  if (any(!keep)) warning("dropped (too few unique genes): ",
                          paste(names(orth)[!keep], collapse = ", "))
  orth[keep]
}

# Jaccard overlap between every pair of scored sets -- the honest accompaniment
# to any "orthogonal programmes" claim.
set_overlap <- function(set_list) {
  n <- names(set_list)
  g <- expand.grid(a = n, b = n, stringsAsFactors = FALSE)
  g <- g[g$a < g$b, ]
  g$shared  <- mapply(function(x, y) length(intersect(set_list[[x]], set_list[[y]])), g$a, g$b)
  g$jaccard <- mapply(function(x, y) {
    length(intersect(set_list[[x]], set_list[[y]])) / length(union(set_list[[x]], set_list[[y]]))
  }, g$a, g$b)
  tibble::as_tibble(g) |> dplyr::filter(shared > 0) |> dplyr::arrange(dplyr::desc(jaccard))
}

score_sets <- function(expr, set_list, min_hits = 5) {
  z <- t(scale(t(expr))); z[!is.finite(z)] <- 0
  out <- vapply(set_list, function(g) {
    hits <- intersect(g, rownames(z))
    if (length(hits) < min_hits) rep(NA_real_, ncol(z)) else colMeans(z[hits, , drop = FALSE])
  }, numeric(ncol(z)))
  as.data.frame(out) |> tibble::rownames_to_column("PatID") |> tibble::as_tibble()
}

# Kruskal-Wallis across clusters with BH and epsilon-squared effect size.
kw_tests <- function(df, features, group = "Cluster", min_n = 3L) {
  res <- lapply(features, function(f) {
    sub <- df[, c(group, f)]; names(sub) <- c("g", "v")
    sub <- sub[!is.na(sub$g) & is.finite(sub$v), ]
    valid <- names(which(table(sub$g) >= min_n)); sub <- sub[sub$g %in% valid, ]
    if (length(unique(sub$g)) < 2 || length(unique(sub$v)) < 2) return(NULL)
    kt <- kruskal.test(v ~ factor(g), data = sub)
    tibble::tibble(feature = f, n = nrow(sub), n_groups = length(unique(sub$g)),
                   p_value = kt$p.value,
                   epsilon2 = as.numeric(kt$statistic) / (nrow(sub) - 1))
  })
  dplyr::bind_rows(res) |>
    dplyr::mutate(p_adj_BH = p.adjust(p_value, "BH")) |>
    dplyr::arrange(p_adj_BH)
}

# Wilcoxon with rank-biserial correlation (effect size that does not depend on n).
wilcox_effect <- function(x, y) {
  ok_x <- x[is.finite(x)]; ok_y <- y[is.finite(y)]
  if (length(ok_x) < 2 || length(ok_y) < 2) return(NULL)
  wt <- suppressWarnings(wilcox.test(ok_x, ok_y, exact = FALSE))
  U  <- as.numeric(wt$statistic)
  tibble::tibble(n1 = length(ok_x), n2 = length(ok_y),
                 median_diff = median(ok_x) - median(ok_y),
                 rank_biserial = 2 * U / (length(ok_x) * length(ok_y)) - 1,
                 p_value = wt$p.value)
}
