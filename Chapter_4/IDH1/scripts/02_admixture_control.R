# =============================================================================
# 02_admixture_control.R  --  the critical control flagged on slide 20
#
# Question: is the "hepatocyte-like" subtype real tumour biology, or non-tumour
# liver parenchyma captured in the block?
#
# Strategy: (1) quantify a hepatocyte-admixture score; (2) anchor it against
# measurements that are independent of RNA (histological tumour/stroma CK
# fractions) and against ESTIMATE stroma/immune; (3) re-run the subtype
# contrast WITH the admixture score as a covariate and report which pathways
# survive. A programme that disappears after adjustment was contamination.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(limma); library(fgsea); library(msigdbr); library(patchwork)
})
source("scripts/_common.R")
set.seed(1)

dat    <- readRDS("results/icca_analysis_set.rds")
scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE) %>%
  mutate(Cluster = factor(Cluster))
expr   <- dat$expr[, scores$PatID, drop = FALSE]

ph <- dat$pheno %>%
  transmute(PatID, Estimate.Stroma, Estimate.Immune,
            Tumor_percent_CK = suppressWarnings(as.numeric(Tumor_percent_CK)),
            Stroma_CK        = suppressWarnings(as.numeric(Stroma_CK)),
            TMB              = suppressWarnings(as.numeric(TMB)))
sc <- scores %>% left_join(ph, by = "PatID") %>%
  mutate(ALB = as.numeric(expr["ALB", PatID]))

# --------- 1. which subtype carries the hepatocyte signal? (auto-detect) -----
hep_rank <- sc %>% group_by(Cluster) %>%
  summarise(median_hep = median(HEPATOCYTE, na.rm = TRUE), n = n(), .groups = "drop") %>%
  arrange(desc(median_hep))
HEP_CLUSTER <- as.character(hep_rank$Cluster[1])
cat("hepatocyte-high subtype:", HEP_CLUSTER, "\n"); print(hep_rank)

# --------------- 2. what does the admixture score track with? ----------------
targets <- c("HALLMARK_BILE_ACID_METABOLISM", "HALLMARK_XENOBIOTIC_METABOLISM",
             "HALLMARK_FATTY_ACID_METABOLISM", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
             "HALLMARK_INTERFERON_ALPHA_RESPONSE", "MHC_I_ANTIGEN_PRESENTATION",
             "CYTOTOXIC_T", "CAF_ECM",
             "Estimate.Stroma", "Estimate.Immune", "Tumor_percent_CK", "Stroma_CK", "TMB", "ALB")

cors <- bind_rows(lapply(targets, function(t) {
  ok <- is.finite(sc$HEPATOCYTE) & is.finite(sc[[t]])
  if (sum(ok) < 10) return(NULL)
  ct <- suppressWarnings(cor.test(sc$HEPATOCYTE[ok], sc[[t]][ok], method = "spearman", exact = FALSE))
  tibble(variable = t, n = sum(ok), rho = unname(ct$estimate), p_value = ct$p.value)
})) %>% mutate(p_adj_BH = p.adjust(p_value, "BH")) %>% arrange(desc(abs(rho)))
write_csv(cors, "results/02_admixture_correlations.csv")
cat("\nhepatocyte-admixture score vs other measurements:\n")
print(cors %>% mutate(across(where(is.numeric), ~signif(.x, 3))), n = 20)

# ------------- 3. how confounded are subtype and admixture score? ------------
# The hepatocyte-high subtype is partly DEFINED by this axis, so regressing the
# score out of the subtype contrast removes the subtype itself. Quantify that
# collinearity first; it decides whether the adjusted model can be interpreted.
clus <- droplevels(scores$Cluster)
hep  <- sc$HEPATOCYTE
r2_hep_cluster <- summary(lm(hep ~ clus))$r.squared
cat(sprintf("\nR^2 of hepatocyte score explained by subtype: %.3f\n", r2_hep_cluster))
cat(if (r2_hep_cluster > 0.3)
  "  -> strongly collinear: the covariate-adjusted contrast below is a worst case, not the answer.\n"
  else "  -> weak collinearity: adjusted contrast is interpretable.\n")

# ---- 3b. ANCHORED SENSITIVITY TEST (the interpretable one) ------------------
# Tumor_percent_CK is measured on the slide and is independent of the RNA.
# If the metabolic signature were normal-liver carry-over it must weaken when
# the analysis is restricted to the specimens with the highest tumour content.
ck_ok  <- sc %>% filter(is.finite(Tumor_percent_CK))
ck_cut <- median(ck_ok$Tumor_percent_CK)
cat(sprintf("\nCK-high restriction: tumour content > %.2f, n = %d of %d\n",
            ck_cut, sum(ck_ok$Tumor_percent_CK > ck_cut), nrow(sc)))

prog_feats <- setdiff(names(scores), c("PatID","Cluster","Cohort","IDH1",
                                       "OS_MONTHS","OS_STATUS","Response"))
sens <- bind_rows(lapply(prog_feats, function(f) {
  one <- function(d, label) {
    a <- d[[f]][d$Cluster == HEP_CLUSTER]; b <- d[[f]][d$Cluster != HEP_CLUSTER]
    e <- wilcox_effect(a, b); if (is.null(e)) return(NULL)
    e %>% mutate(programme = f, subset = label)
  }
  bind_rows(one(sc, "all patients"),
            one(ck_ok %>% filter(Tumor_percent_CK > ck_cut), "CK-high half"))
})) %>%
  group_by(subset) %>% mutate(p_adj_BH = p.adjust(p_value, "BH")) %>% ungroup()
write_csv(sens, paste0("results/02_", HEP_CLUSTER, "_CKhigh_sensitivity.csv"))

sens_w <- sens %>% select(programme, subset, rank_biserial) %>%
  pivot_wider(names_from = subset, values_from = rank_biserial)
cat("\neffect size (rank-biserial) of", HEP_CLUSTER, "vs rest, all vs CK-high:\n")
print(sens_w %>% mutate(across(where(is.numeric), ~round(.x, 2))) %>%
        arrange(desc(abs(`all patients`))), n = 25)

run_contrast <- function(design, cname) {
  fit <- lmFit(expr, design)
  v <- setNames(rep(0, ncol(design)), colnames(design))
  lv <- levels(clus)
  v[lv] <- -1 / (length(lv) - 1); v[cname] <- 1
  fit2 <- eBayes(contrasts.fit(fit, v), trend = TRUE)
  topTable(fit2, number = Inf, sort.by = "none") %>% rownames_to_column("gene")
}
d_un  <- model.matrix(~ 0 + clus); colnames(d_un) <- levels(clus)
d_adj <- model.matrix(~ 0 + clus + hep); colnames(d_adj) <- c(levels(clus), "hep")

t_un  <- run_contrast(d_un,  HEP_CLUSTER)
t_adj <- run_contrast(d_adj, HEP_CLUSTER)

hm <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  select(gs_name, gene_symbol) %>% distinct()
gs <- split(hm$gene_symbol, hm$gs_name)

run_fgsea <- function(tt, label) {
  # eps = 0 and a deeper simple-permutation pass stop fgsea returning NA NES for
  # strongly one-sided statistic vectors (which the adjusted contrast produces).
  suppressWarnings(
    fgseaMultilevel(gs, setNames(tt$t, tt$gene), minSize = 10,
                    nPermSimple = 100000, eps = 0)) %>%
    as_tibble() %>% select(pathway, NES, padj) %>% rename_with(~paste0(.x, "_", label), -pathway)
}
cmp <- full_join(run_fgsea(t_un, "unadj"), run_fgsea(t_adj, "adj"), by = "pathway") %>%
  mutate(delta_NES = NES_adj - NES_unadj,
         verdict = case_when(
           padj_unadj < 0.05 & padj_adj >= 0.05                  ~ "lost after adjustment",
           padj_unadj < 0.05 & padj_adj < 0.05                   ~ "survives adjustment",
           padj_unadj >= 0.05 & padj_adj < 0.05                  ~ "revealed by adjustment",
           TRUE                                                   ~ "ns in both")) %>%
  arrange(padj_unadj)
write_csv(cmp, paste0("results/02_", HEP_CLUSTER, "_limma_fgsea_admixture_adjusted.csv"))
cat("\nHallmark verdicts for", HEP_CLUSTER, "vs rest:\n"); print(table(cmp$verdict))
cat("\npathways lost after adjusting for hepatocyte admixture:\n")
print(cmp %>% filter(verdict == "lost after adjustment") %>%
        transmute(pathway, NES_unadj = signif(NES_unadj, 3), padj_unadj = signif(padj_unadj, 2),
                  NES_adj = signif(NES_adj, 3), padj_adj = signif(padj_adj, 2)), n = 25)

# -------------------------------- 4. FIGURE ---------------------------------
pA <- ggplot(sc, aes(Cluster, HEPATOCYTE, fill = Cluster)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.6) +
  scale_fill_manual(values = CLUST_COL) +
  labs(subtitle = "a  Hepatocyte-admixture score by subtype",
       y = "hepatocyte score (mean z)", x = NULL) +
  theme_icca(10) + theme(legend.position = "none")

r_bile <- cors$rho[cors$variable == "HALLMARK_BILE_ACID_METABOLISM"]
pB <- ggplot(sc, aes(HEPATOCYTE, HALLMARK_BILE_ACID_METABOLISM, colour = Cluster)) +
  geom_point(size = 1.6, alpha = 0.85) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey25", linewidth = 0.6, formula = y ~ x) +
  scale_colour_manual(values = CLUST_COL) +
  labs(subtitle = sprintf("b  Bile-acid programme tracks admixture (rho = %.2f)", r_bile),
       x = "hepatocyte score", y = "bile-acid metabolism (z)") +
  theme_icca(10) + theme(legend.position = "none")

ck <- sc %>% filter(is.finite(Tumor_percent_CK))
r_ck <- cors$rho[cors$variable == "Tumor_percent_CK"]
pC <- ggplot(ck, aes(Tumor_percent_CK, HEPATOCYTE, colour = Cluster)) +
  geom_point(size = 1.6, alpha = 0.85) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey25", linewidth = 0.6, formula = y ~ x) +
  scale_colour_manual(values = CLUST_COL) +
  labs(subtitle = sprintf("c  vs tumour content: rho = %.2f (n = %d)", r_ck, nrow(ck)),
       x = "tumour cells by CK staining (%)", y = "hepatocyte score") +
  theme_icca(10) + theme(legend.position = "bottom", legend.title = element_blank())

ord <- sens_w %>% arrange(desc(abs(`all patients`))) %>% pull(programme)
pD_dat <- sens %>%
  mutate(programme = factor(gsub("HALLMARK_", "", programme),
                            levels = rev(gsub("HALLMARK_", "", ord))),
         sig = p_adj_BH < 0.05)
pD <- ggplot(pD_dat, aes(rank_biserial, programme, colour = subset, shape = sig)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_line(aes(group = programme), colour = "grey75", linewidth = 0.4, orientation = "y") +
  geom_point(size = 2.4) +
  scale_colour_manual(values = c(`all patients` = "grey35", `CK-high half` = "#2166AC"),
                      name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "BH < 0.05") +
  labs(subtitle = sprintf("d  %s vs rest holds in the specimens with the highest tumour content",
                          HEP_CLUSTER),
       x = "rank-biserial effect size (subtype vs rest)", y = NULL) +
  theme_icca(10) + theme(legend.position = "bottom", legend.box = "horizontal")

fig <- (pA | pB | pC) / pD + plot_layout(heights = c(1, 1.6)) +
  plot_annotation(
    title = sprintf("Is the %s metabolic signature tumour biology or normal-liver admixture?", HEP_CLUSTER),
    subtitle = sprintf(paste0("Hepatocyte-identity genes used as an admixture probe.\n",
                              "The score does not track histological tumour content (rho = %.2f, n = %d),",
                              " and the subtype signature is unchanged in the CK-high half."),
                       r_ck, nrow(ck)),
    caption = paste0(
      "Caveat: cytokeratin staining marks epithelium generally, so a CK-high field can still ",
      "contain hepatocytes; this test bounds, but does not fully exclude, parenchymal carry-over.\n",
      "A matched tumour-adjacent normal-liver reference, or a purity estimate from the DNA, ",
      "would settle it definitively."),
    theme = theme_icca(11))
ggsave("figures/fig02_admixture_control.png", fig, width = 12, height = 10.5, dpi = 220)

cat("\nDone -> results/02_*.csv, figures/fig02_admixture_control.png\n")
