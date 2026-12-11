# =============================================================================
# 01_rna_programmes.R  --  Analysis 1 (slide 20)
# Quantify orthogonal RNA programmes per patient, test them across MultiNBS
# subtypes, and run limma one-vs-rest -> fgsea (Hallmark + Reactome).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(limma); library(fgsea); library(msigdbr); library(ComplexHeatmap); library(circlize)
})
source("scripts/_common.R")
set.seed(1)

dat   <- readRDS("results/icca_analysis_set.rds")
expr  <- dat$expr
pheno <- dat$pheno %>% filter(has_RNA)
expr  <- expr[, pheno$PatID, drop = FALSE]
stopifnot(identical(colnames(expr), pheno$PatID))
cat("patients scored:", ncol(expr), "\n")

# ----------------------- 1. assemble and orthogonalise sets ------------------
hm <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  select(gs_name, gene_symbol) %>% distinct()
sets <- split(hm$gene_symbol, hm$gs_name)[HALLMARK_SETS]
sets <- c(sets, CUSTOM_SETS)

sets_orth <- build_orthogonal_sets(sets, min_genes = 5, protect = names(CUSTOM_SETS))
coverage <- tibble(
  Programme   = names(sets_orth),
  protected   = names(sets_orth) %in% names(CUSTOM_SETS),
  n_original  = vapply(sets[names(sets_orth)], length, integer(1)),
  n_unique    = vapply(sets_orth, length, integer(1)),
  n_measured  = vapply(sets_orth, function(g) length(intersect(g, rownames(expr))), integer(1))
) %>% mutate(pct_retained = round(100 * n_unique / n_original, 1)) %>% arrange(n_measured)
write_csv(coverage, "results/01_programme_gene_coverage.csv")
print(coverage, n = 25)

# residual overlap between scored sets -- the caveat that must travel with the
# word "orthogonal". MHC-I and the IFN programmes are expected to share genes.
ov <- set_overlap(sets_orth)
write_csv(ov, "results/01_programme_set_overlap.csv")
cat("\nlargest residual set overlaps:\n"); print(head(ov, 8))

# ----------------------------- 2. score patients -----------------------------
scores <- score_sets(expr, sets_orth)
scores <- pheno %>% select(PatID, Cluster, Cohort, IDH1, OS_MONTHS, OS_STATUS, Response) %>%
  left_join(scores, by = "PatID")
write_csv(scores, "results/01_programme_scores.csv")

prog_feats <- names(sets_orth)

# -------------------- 3. Kruskal-Wallis across subtypes ----------------------
kw <- kw_tests(as.data.frame(scores), prog_feats)
write_csv(kw, "results/01_programme_cluster_KW_BH.csv")
cat("\nprogrammes differing across subtypes (BH < 0.05):",
    sum(kw$p_adj_BH < 0.05), "of", nrow(kw), "\n")
print(kw %>% filter(p_adj_BH < 0.05) %>% mutate(across(where(is.numeric), ~signif(.x, 3))), n = 30)

# ----------------- 4. limma one-vs-rest + fgsea (extends slide 13) -----------
clus   <- droplevels(pheno$Cluster)
design <- model.matrix(~ 0 + clus); colnames(design) <- levels(clus)
fit    <- lmFit(expr, design)
# one cluster vs the average of the others
ctr <- sapply(levels(clus), function(k) {
  v <- setNames(rep(-1 / (nlevels(clus) - 1), nlevels(clus)), levels(clus)); v[k] <- 1; v
})
fit2 <- eBayes(contrasts.fit(fit, ctr), trend = TRUE)

limma_tab <- bind_rows(lapply(levels(clus), function(k) {
  topTable(fit2, coef = k, number = Inf, sort.by = "none") %>%
    rownames_to_column("gene") %>% mutate(Cluster = k)
}))
write_csv(limma_tab, "results/01_limma_one_vs_rest.csv")

gs_fgsea <- c(split(hm$gene_symbol, hm$gs_name),
              { re <- msigdbr(species = "Homo sapiens", collection = "C2",
                              subcollection = "CP:REACTOME") %>%
                  select(gs_name, gene_symbol) %>% distinct()
                split(re$gene_symbol, re$gs_name) })
gs_fgsea <- gs_fgsea[vapply(gs_fgsea, length, integer(1)) >= 10]

fg <- bind_rows(lapply(levels(clus), function(k) {
  st <- limma_tab %>% filter(Cluster == k)
  stat <- setNames(st$t, st$gene)
  fgseaMultilevel(gs_fgsea, stat, minSize = 10, maxSize = 500, nPermSimple = 10000) %>%
    as_tibble() %>% mutate(Cluster = k,
                           Collection = ifelse(grepl("^HALLMARK", pathway), "HALLMARK", "REACTOME"))
})) %>% select(-leadingEdge) %>% arrange(padj)
write_csv(fg, "results/01_fgsea_one_vs_rest.csv")
cat("\nfgsea pathways FDR<0.05:", sum(fg$padj < 0.05, na.rm = TRUE), "\n")

# ------------------------- 5. FIGURE: programme heatmap ----------------------
m <- as.matrix(scores[, prog_feats]); rownames(m) <- scores$PatID
m <- t(m)                                   # programmes x patients
rownames(m) <- gsub("HALLMARK_", "", rownames(m))
m <- m[order(rownames(m)), ]
# cap colour scale at the 2nd/98th percentile so a few outliers do not flatten it
lim <- quantile(abs(m), 0.98, na.rm = TRUE)

ha <- HeatmapAnnotation(
  IDH1 = factor(ifelse(is.na(scores$IDH1), "n/a", ifelse(scores$IDH1 == 1, "altered", "wt")),
                levels = c("altered", "wt", "n/a")),
  Cohort = scores$Cohort,
  col = list(IDH1 = c(altered = "#B2182B", wt = "grey85", `n/a` = "white"),
             Cohort = c(Hanover = "#8C8C8C", Canada = "#CFCFCF")),
  annotation_name_gp = gpar(fontsize = 9), simple_anno_size = unit(3.5, "mm")
)

png("figures/fig01_programme_heatmap.png", width = 12, height = 6.2, units = "in", res = 220)
draw(Heatmap(m,
  name = "programme\nscore (z)",
  col = colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B")),
  column_split = scores$Cluster, cluster_column_slices = FALSE,
  show_column_names = FALSE, row_names_gp = gpar(fontsize = 9),
  row_names_max_width = unit(7, "cm"),
  top_annotation = ha, border = TRUE,
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  heatmap_legend_param = list(direction = "horizontal")),
  heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
  column_title = paste0("Orthogonal RNA programmes across MultiNBS subtypes (n = ",
                        ncol(m), ")"),
  column_title_gp = gpar(fontsize = 13, fontface = "bold"))
dev.off()

# ------------- 6. FIGURE: programme distributions, BH-ranked -----------------
top_feats <- kw %>% slice_head(n = 12) %>% pull(feature)
pl <- scores %>% select(PatID, Cluster, all_of(top_feats)) %>%
  pivot_longer(all_of(top_feats), names_to = "Programme", values_to = "Score") %>%
  left_join(kw %>% select(Programme = feature, p_adj_BH), by = "Programme") %>%
  mutate(Programme = factor(Programme, levels = top_feats),
         lab = sprintf("%s\nBH q = %.2g", gsub("HALLMARK_", "", Programme), p_adj_BH),
         lab = factor(lab, levels = unique(lab[order(match(Programme, top_feats))])))

p <- ggplot(pl, aes(Cluster, Score, fill = Cluster)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.5) +
  facet_wrap(~ lab, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = CLUST_COL) +
  labs(title = "Subtype-associated RNA programmes",
       subtitle = "Kruskal-Wallis across subtypes, BH-adjusted; twelve strongest effects",
       y = "mean z-score across cohort", x = NULL) +
  theme_icca(10) + theme(legend.position = "none")
ggsave("figures/fig01b_programme_boxplots.png", p, width = 11, height = 7.5, dpi = 220)

cat("\nDone -> results/01_*.csv, figures/fig01*.png\n")
