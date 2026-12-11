# =============================================================================
# 03_dna_landscape.R  --  Analysis 2 (slide 21)
#
# Two scopes, deliberately kept apart:
#   (a) the FULL FMI cohort (n = 8,915) -- a well-powered reference landscape of
#       what co-occurs with IDH1 alteration. Nothing here depends on clustering.
#   (b) the 183 clustered patients -- per-subtype one-vs-rest enrichment.
#
# NOTE ON THE INPUT: Combined_binary_matrix.csv is a single 0/1 "altered" call
# per gene. Short variants and copy-number events are NOT distinguishable, so
# CDKN2A/B + MTAP co-deletion appears as three independent "alterations".
# Treat gene-level counts accordingly; do not call anything a point mutation.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(ComplexHeatmap); library(circlize); library(ggrepel)
})
source("scripts/_common.R")

dat    <- readRDS("results/icca_analysis_set.rds")
dna    <- dat$dna
scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE)
pheno  <- dat$pheno
MIN_ALT <- 5L

# ============ (a) FULL FMI COHORT: what co-occurs with IDH1? =================
idh1 <- dna[, "IDH1"]
keep <- !is.na(idh1)
cat("full cohort:", sum(keep), "patients |", sum(idh1[keep] == 1), "IDH1-altered\n")

co <- bind_rows(lapply(setdiff(colnames(dna), "IDH1"), function(g) {
  v <- dna[keep, g]; ok <- !is.na(v)
  if (sum(v[ok] == 1) < 20) return(NULL)          # 20 in a cohort this size
  tab <- table(factor(idh1[keep][ok] == 1, c(FALSE, TRUE)),
               factor(v[ok] == 1,          c(FALSE, TRUE)))
  ft <- fisher.test(tab)
  tibble(Gene = g,
         n_IDH1mut = sum(idh1[keep][ok] == 1), n_IDH1wt = sum(idh1[keep][ok] == 0),
         freq_IDH1mut = mean(v[ok][idh1[keep][ok] == 1] == 1),
         freq_IDH1wt  = mean(v[ok][idh1[keep][ok] == 0] == 1),
         odds_ratio = unname(ft$estimate),
         ci_lo = ft$conf.int[1], ci_hi = ft$conf.int[2], p_value = ft$p.value)
})) %>%
  mutate(p_adj_BH = p.adjust(p_value, "BH"),
         direction = ifelse(odds_ratio > 1, "co-occurring", "mutually exclusive")) %>%
  arrange(p_adj_BH)
write_csv(co, "results/03_IDH1_coalteration_FMI_cohort.csv")

cat("\nco-alterations with IDH1 at BH<0.05:", sum(co$p_adj_BH < 0.05), "of", nrow(co), "\n")
print(co %>% filter(p_adj_BH < 0.05) %>%
        transmute(Gene, direction, OR = signif(odds_ratio, 3),
                  pct_IDH1mut = round(100 * freq_IDH1mut, 1),
                  pct_IDH1wt  = round(100 * freq_IDH1wt, 1),
                  q = signif(p_adj_BH, 2)), n = 40)

# MAPK pathway specifically -- the Wan et al. axis, at full cohort power
mapk_any <- apply(dna[keep, intersect(MAPK_GENES, colnames(dna)), drop = FALSE], 1,
                  function(x) as.integer(any(x == 1, na.rm = TRUE)))
tab_mapk <- table(IDH1 = factor(idh1[keep] == 1, c(FALSE, TRUE)),
                  MAPK = factor(mapk_any == 1,   c(FALSE, TRUE)))
ft_mapk <- fisher.test(tab_mapk)
cat(sprintf("\nMAPK-pathway alteration: %.1f%% of IDH1-mutant vs %.1f%% of IDH1-wt; OR = %.2f, p = %.2g\n",
            100 * mean(mapk_any[idh1[keep] == 1]), 100 * mean(mapk_any[idh1[keep] == 0]),
            ft_mapk$estimate, ft_mapk$p.value))
write_csv(as.data.frame(tab_mapk), "results/03_IDH1_vs_MAPK_contingency.csv")

# ============ (b) 183 CLUSTERED PATIENTS: subtype enrichment =================
cl_pat <- pheno$PatID[pheno$has_DNA]
d183   <- dna[cl_pat, , drop = FALSE]
clus   <- setNames(as.character(pheno$Cluster[match(cl_pat, pheno$PatID)]), cl_pat)
cat("\nclustered patients with DNA:", length(cl_pat), "\n")

enr <- bind_rows(lapply(colnames(d183), function(g) {
  v <- d183[, g]; ok <- !is.na(v)
  if (sum(v[ok] == 1) < MIN_ALT) return(NULL)
  bind_rows(lapply(sort(unique(clus)), function(k) {
    is_k <- clus[ok] == k; alt <- v[ok] == 1
    if (sum(is_k) < 3) return(NULL)
    ft <- fisher.test(table(factor(is_k, c(FALSE, TRUE)), factor(alt, c(FALSE, TRUE))))
    tibble(Gene = g, Cluster = k, n_cluster = sum(is_k),
           altered_cluster = sum(alt & is_k), altered_rest = sum(alt & !is_k),
           freq_cluster = mean(alt[is_k]), freq_rest = mean(alt[!is_k]),
           odds_ratio = unname(ft$estimate), p_value = ft$p.value)
  }))
})) %>%
  mutate(p_adj_BH = p.adjust(p_value, "BH"),
         direction = ifelse(freq_cluster > freq_rest, "enriched", "depleted")) %>%
  arrange(p_adj_BH)
write_csv(enr, "results/03_cluster_enrichment_Fisher_BH.csv")
cat("subtype-enriched genes at BH<0.05:", sum(enr$p_adj_BH < 0.05), "\n")
print(enr %>% filter(p_adj_BH < 0.05) %>%
        transmute(Gene, Cluster, direction, n_cluster, altered_cluster,
                  pct_cluster = round(100 * freq_cluster), pct_rest = round(100 * freq_rest),
                  q = signif(p_adj_BH, 2)), n = 40)

# -------------------------- FIGURE 3a: oncoprint ----------------------------
top_genes <- names(sort(colSums(d183, na.rm = TRUE), decreasing = TRUE))[1:25]
# always show the genes the story is about, even if not top-25 by frequency
story <- intersect(c("IDH1", MAPK_GENES, "BAP1", "ARID1A", "PBRM1", "TP53",
                     "CDKN2A", "CDKN2B", "MTAP", "FGFR2"), colnames(d183))
onco_genes <- unique(c(story, top_genes))
om <- t(d183[, onco_genes, drop = FALSE])
om[] <- ifelse(om == 1, "ALT", "")
om[is.na(om)] <- ""

ifn <- scores$HALLMARK_INTERFERON_ALPHA_RESPONSE[match(colnames(om), scores$PatID)]
os  <- pheno$OS_MONTHS[match(colnames(om), pheno$PatID)]
cl  <- factor(clus[colnames(om)])

ha <- HeatmapAnnotation(
  `IFN-alpha` = ifn,
  `OS (mo)`   = os,
  col = list(`IFN-alpha` = colorRamp2(c(-1.5, 0, 1.5), c("#2166AC", "white", "#B2182B")),
             `OS (mo)`   = colorRamp2(c(0, 60), c("white", "grey20"))),
  annotation_name_gp = gpar(fontsize = 9), simple_anno_size = unit(4, "mm"), na_col = "grey95"
)

png("figures/fig03_oncoprint.png", width = 13, height = 8.5, units = "in", res = 220)
draw(oncoPrint(om,
  alter_fun = list(
    background = function(x, y, w, h) grid.rect(x, y, w*0.95, h*0.9, gp = gpar(fill = "#EFEFEF", col = NA)),
    ALT        = function(x, y, w, h) grid.rect(x, y, w*0.95, h*0.9, gp = gpar(fill = "#2B5D8C", col = NA))),
  col = c(ALT = "#2B5D8C"), show_column_names = FALSE,
  column_split = cl, column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  top_annotation = ha, row_names_gp = gpar(fontsize = 9),
  pct_gp = gpar(fontsize = 8),
  heatmap_legend_param = list(title = "", at = "ALT", labels = "altered"),
  remove_empty_columns = FALSE),
  column_title = sprintf("Alteration landscape across MultiNBS subtypes (n = %d)", ncol(om)),
  column_title_gp = gpar(fontsize = 13, fontface = "bold"))
dev.off()

# ----------------------- FIGURE 3b: IDH1 co-alteration ----------------------
lab <- co %>% filter(p_adj_BH < 0.05) %>% slice_min(p_adj_BH, n = 18)
p <- ggplot(co, aes(log2(odds_ratio), -log10(p_adj_BH))) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_point(aes(size = n_IDH1mut * freq_IDH1mut,
                 colour = ifelse(p_adj_BH < 0.05, direction, "ns")), alpha = 0.8) +
  geom_text_repel(data = lab, aes(label = Gene), size = 3, max.overlaps = 25,
                  min.segment.length = 0, segment.colour = "grey65") +
  scale_colour_manual(values = c(`co-occurring` = "#B2182B",
                                 `mutually exclusive` = "#2166AC", ns = "grey78"),
                      name = NULL) +
  scale_size_continuous(name = "IDH1-mutant patients\ncarrying the alteration", range = c(1, 6)) +
  labs(title = "What travels with IDH1 alteration in iCCA",
       subtitle = sprintf("Fisher exact, IDH1-mutant (n = %d) vs IDH1-wild-type (n = %d) across the full FMI cohort; BH-adjusted",
                          sum(idh1[keep] == 1), sum(idh1[keep] == 0)),
       x = expression(log[2]~"odds ratio  (left: exclusive with IDH1   right: co-occurring)"),
       y = expression(-log[10]~"BH q")) +
  theme_icca(11)
ggsave("figures/fig03b_IDH1_coalteration.png", p, width = 10, height = 7, dpi = 220)

cat("\nDone -> results/03_*.csv, figures/fig03*.png\n")
