# =============================================================================
# 06_mihc_integration.R  --  Analysis 3 (slide 22): is IFN signalling functional?
#
# RNA tells you a tumour is transcribing interferon-response and antigen-
# presentation genes. It does not tell you whether T cells arrived, or whether
# they were kept out of the tumour core. That separation needs the protein data.
#
# Runs automatically once panel_one_raw_data_prop.rds and
# panel_two_raw_data_prop.rds are wired into 00_build_dataset.R.
#
# Compartment convention assumed from the slide-14 column names:
#   Core_*   tumour core      Margin_*  invasive margin      Stroma_*  stroma
# If your panels use different prefixes, edit COMPARTMENTS below.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(patchwork)
})
source("scripts/_common.R")

COMPARTMENTS <- c(Core = "^P[12]__Core", Margin = "^P[12]__Margin", Stroma = "^P[12]__Stroma")
RNA_AXES <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
              "MHC_I_ANTIGEN_PRESENTATION", "MHC_II", "CYTOTOXIC_T",
              "HALLMARK_TGF_BETA_SIGNALING", "CAF_ECM")
MIN_N <- 10L

dat <- readRDS("results/icca_analysis_set.rds")
if (is.null(dat$mihc)) {
  message("mIHC panels are not in the analysis object.\n",
          "Set PANEL_ONE_RDS / PANEL_TWO_RDS in scripts/00_build_dataset.R, re-run it, ",
          "then re-run this script.")
  quit(save = "no", status = 0)
}

scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE)
m <- dat$mihc %>% inner_join(scores, by = "PatID") %>% mutate(Cluster = factor(Cluster))
mfeat <- intersect(names(dat$mihc), names(m)); mfeat <- setdiff(mfeat, "PatID")
cat("mIHC patients matched to clusters:", nrow(m), "| features:", length(mfeat), "\n")
print(table(m$Cluster))

# --------------------- 1. do the panels differ across subtypes? --------------
kw <- kw_tests(as.data.frame(m), mfeat, min_n = 3L)
write_csv(kw, "results/06_mIHC_cluster_KW_BH.csv")
cat("\nmIHC features differing across subtypes (BH<0.05):", sum(kw$p_adj_BH < 0.05),
    "of", nrow(kw), "\n")
print(head(kw, 10))

# ------------- 2. does transcriptional IFN predict measured infiltrate? ------
cors <- bind_rows(lapply(intersect(RNA_AXES, names(m)), function(r) {
  bind_rows(lapply(mfeat, function(f) {
    ok <- is.finite(m[[r]]) & is.finite(m[[f]])
    if (sum(ok) < MIN_N || length(unique(m[[f]][ok])) < 3) return(NULL)
    ct <- suppressWarnings(cor.test(m[[r]][ok], m[[f]][ok], method = "spearman", exact = FALSE))
    tibble(RNA_axis = r, mIHC_feature = f, n = sum(ok),
           rho = unname(ct$estimate), p_value = ct$p.value)
  }))
})) %>% mutate(p_adj_BH = p.adjust(p_value, "BH"),
               Compartment = case_when(
                 grepl(COMPARTMENTS["Core"],   mIHC_feature) ~ "Core",
                 grepl(COMPARTMENTS["Margin"], mIHC_feature) ~ "Margin",
                 grepl(COMPARTMENTS["Stroma"], mIHC_feature) ~ "Stroma",
                 TRUE ~ "other")) %>%
  arrange(p_adj_BH)
write_csv(cors, "results/06_RNA_mIHC_Spearman_BH.csv")
cat("\nRNA-mIHC associations at BH<0.05:", sum(cors$p_adj_BH < 0.05), "of", nrow(cors), "\n")
print(head(cors, 15))

# ------- 3. the discordant quadrant: IFN-high transcription, CD8-low tissue --
# This is the cell of the table that matters: tumours transcribing the IFN
# programme that nonetheless have no cytotoxic infiltrate. Tumour-intrinsic
# IFN signalling without an effector response is a different clinical state
# from an inflamed tumour, and the RNA score alone cannot distinguish them.
cd8 <- grep("CD8", mfeat, value = TRUE)
core_cd8 <- grep(COMPARTMENTS["Core"], cd8, value = TRUE)
CD8_FEATURE <- if (length(core_cd8)) core_cd8[1] else if (length(cd8)) cd8[1] else NA_character_

if (!is.na(CD8_FEATURE)) {
  ifn_axis <- "HALLMARK_INTERFERON_ALPHA_RESPONSE"
  q <- m %>% select(PatID, Cluster, ifn = all_of(ifn_axis), cd8 = all_of(CD8_FEATURE)) %>%
    filter(is.finite(ifn), is.finite(cd8)) %>%
    mutate(quadrant = paste0("IFN-", ifelse(ifn > median(ifn), "high", "low"), " / CD8-",
                             ifelse(cd8 > median(cd8), "high", "low")))
  write_csv(q, "results/06_IFN_CD8_quadrants.csv")
  cat("\n--- IFN / CD8 quadrants (feature used:", CD8_FEATURE, ") ---\n")
  print(table(q$quadrant, q$Cluster))
  rho_q <- suppressWarnings(cor.test(q$ifn, q$cd8, method = "spearman", exact = FALSE))

  pA <- ggplot(q, aes(ifn, cd8, colour = Cluster)) +
    geom_hline(yintercept = median(q$cd8), linetype = 2, colour = "grey60", linewidth = 0.4) +
    geom_vline(xintercept = median(q$ifn), linetype = 2, colour = "grey60", linewidth = 0.4) +
    geom_point(size = 2.3, alpha = 0.9) +
    scale_colour_manual(values = CLUST_COL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.7, size = 3.2,
             colour = "grey25", label = "IFN-high but CD8-low:\ntumour-intrinsic signalling") +
    labs(subtitle = sprintf("a  Transcriptional IFN vs measured CD8 (rho = %.2f, p = %.2g, n = %d)",
                            rho_q$estimate, rho_q$p.value, nrow(q)),
         x = "Hallmark IFN-alpha score (mean z)", y = CD8_FEATURE) +
    theme_icca(10)
} else {
  pA <- ggplot() + annotate("text", 0, 0, label = "no CD8 feature found in the panels",
                            size = 4, colour = "grey30") + theme_void()
}

# ----------------- 4. heatmap of every RNA x mIHC association ----------------
pB <- cors %>%
  mutate(RNA_axis = gsub("HALLMARK_", "", RNA_axis),
         mIHC_feature = gsub("^P[12]__", "", mIHC_feature),
         star = ifelse(p_adj_BH < 0.05, "*", "")) %>%
  ggplot(aes(RNA_axis, mIHC_feature, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = star), size = 4, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Spearman rho") +
  facet_grid(Compartment ~ ., scales = "free_y", space = "free_y") +
  labs(subtitle = "b  RNA programme vs measured cell proportion (* BH < 0.05)",
       x = NULL, y = NULL) +
  theme_icca(9) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())

# ------------- 5. stromal exclusion: TGF-beta / CAF vs stromal CD8 -----------
strom_cd8 <- grep("CD8", grep(COMPARTMENTS["Stroma"], mfeat, value = TRUE), value = TRUE)
pC <- if (length(strom_cd8) && "HALLMARK_TGF_BETA_SIGNALING" %in% names(m)) {
  sx <- m %>% select(PatID, Cluster, tgf = HALLMARK_TGF_BETA_SIGNALING,
                     scd8 = all_of(strom_cd8[1])) %>% filter(is.finite(tgf), is.finite(scd8))
  r <- suppressWarnings(cor.test(sx$tgf, sx$scd8, method = "spearman", exact = FALSE))
  ggplot(sx, aes(tgf, scd8, colour = Cluster)) +
    geom_point(size = 2.3, alpha = 0.9) +
    geom_smooth(method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6, formula = y ~ x) +
    scale_colour_manual(values = CLUST_COL) +
    labs(subtitle = sprintf("c  TGF-beta vs stromal CD8 (rho = %.2f, p = %.2g)",
                            r$estimate, r$p.value),
         x = "Hallmark TGF-beta score", y = strom_cd8[1]) +
    theme_icca(10)
} else {
  ggplot() + annotate("text", 0, 0, size = 3.6, colour = "grey30",
    label = "c  no stromal CD8 feature in the panels") + theme_void()
}

fig <- (pA | pC) / pB + plot_layout(heights = c(1, 1.5)) +
  plot_annotation(
    title = "Is the interferon programme functional, or transcription without an infiltrate?",
    subtitle = "Measured cell proportions tested against RNA programmes, by tissue compartment",
    caption = paste0("Proportions show infiltration and phenotype; they do not prove IFN pathway ",
                     "function. Only markers actually present in the panels are\nreported -- the ",
                     "script never assumes a marker was stained."),
    theme = theme_icca(11))
ggsave("figures/fig06_mihc_integration.png", fig, width = 12, height = 11, dpi = 220)

cat("\nDone -> results/06_*.csv, figures/fig06_mihc_integration.png\n")
