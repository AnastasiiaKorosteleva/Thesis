# =============================================================================
# 07_added_value.R  --  Analysis 4 (slides 19 and 23)
#     "Does the integrated subtype add information beyond the IFN score?"
#
# Slide 23 proposes answering this by comparing models A-E for outcome in the
# eight treated patients. With 3 DC and 5 PD that comparison cannot distinguish
# any of the five models; whichever wins, it wins by noise.
#
# This script asks the SAME question where there is power: in all 183 patients,
# does subtype explain variation in DNA and mIHC features that the IFN score
# does not? Nested models, likelihood-ratio tests, BH across features.
# Both directions are tested, so the comparison cannot favour subtype by design.
#
# The n = 8 treated patients appear only as a descriptive overlay at the end.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(patchwork)
})
source("scripts/_common.R")

IFN <- "HALLMARK_INTERFERON_ALPHA_RESPONSE"
MIN_ALT <- 10L

dat    <- readRDS("results/icca_analysis_set.rds")
scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE)
dna    <- dat$dna
pheno  <- dat$pheno

base <- scores %>% select(PatID, Cluster, ifn = all_of(IFN)) %>%
  mutate(Cluster = factor(Cluster)) %>% filter(is.finite(ifn))
cat("patients:", nrow(base), "\n")

# ------------------------- assemble the outcome features ---------------------
feat <- list()

# (i) binary DNA alterations, recurrent enough to model
d <- dna[base$PatID, , drop = FALSE]
keep_g <- names(which(colSums(d == 1, na.rm = TRUE) >= MIN_ALT))
for (g in keep_g) feat[[paste0("DNA:", g)]] <- list(y = as.numeric(d[, g]), type = "binary")
cat("DNA features (>=", MIN_ALT, "altered):", length(keep_g), "\n")

# (ii) RNA-independent immune/stromal quantities already in the clinical table
for (v in c("Estimate.Stroma", "Estimate.Immune", "TMB")) {
  y <- suppressWarnings(as.numeric(pheno[[v]][match(base$PatID, pheno$PatID)]))
  if (sum(is.finite(y)) >= 30) feat[[paste0("CLIN:", v)]] <- list(y = y, type = "gaussian")
}

# (iii) mIHC, when available
if (!is.null(dat$mihc)) {
  mh <- dat$mihc[match(base$PatID, dat$mihc$PatID), , drop = FALSE]
  for (v in setdiff(names(mh), "PatID")) {
    y <- suppressWarnings(as.numeric(mh[[v]]))
    if (sum(is.finite(y)) >= 30) feat[[paste0("mIHC:", v)]] <- list(y = y, type = "gaussian")
  }
  cat("mIHC features:", sum(grepl("^mIHC:", names(feat))), "\n")
} else cat("mIHC not available -- added-value test runs on DNA and clinical features.\n")

cat("total features modelled:", length(feat), "\n")

# ------------------------------ nested model tests ---------------------------
# Direction 1: does Cluster add to IFN?   Direction 2: does IFN add to Cluster?
fit_pair <- function(y, type, x1, x2) {
  ok <- is.finite(y) & is.finite(x1$ifn)
  y <- y[ok]; dd <- data.frame(y = y, ifn = x1$ifn[ok], Cluster = droplevels(x1$Cluster[ok]))
  if (nlevels(dd$Cluster) < 2) return(NULL)
  if (type == "binary" && (sum(dd$y == 1) < 5 || sum(dd$y == 0) < 5)) return(NULL)
  fam <- if (type == "binary") binomial() else gaussian()
  m_ifn  <- glm(y ~ ifn,            data = dd, family = fam)
  m_clu  <- glm(y ~ Cluster,        data = dd, family = fam)
  m_both <- glm(y ~ ifn + Cluster,  data = dd, family = fam)
  lrt <- function(small, big) {
    a <- anova(small, big, test = if (type == "binary") "LRT" else "F")
    as.numeric(a[[ncol(a)]][2])
  }
  # pseudo-R2 (McFadden) for binary, ordinary R2 for gaussian
  r2 <- function(m) if (type == "binary") 1 - m$deviance / m$null.deviance
                    else 1 - m$deviance / sum((dd$y - mean(dd$y))^2)
  # Complete separation: subtype predicts the alteration perfectly (e.g. a gene
  # altered in 100% of one cluster and nowhere else). The logistic fit is then
  # degenerate -- pseudo-R2 goes to 1, standard errors explode, and q = 1e-28
  # reflects the degeneracy, not evidence. A single cluster at 0% for a rare
  # gene is NOT this, so the threshold is on the fit, not on any empty cell.
  sep <- type == "binary" && r2(m_clu) > 0.95

  tibble(n = nrow(dd), separation = sep,
         r2_ifn = r2(m_ifn), r2_cluster = r2(m_clu), r2_both = r2(m_both),
         added_by_cluster = r2(m_both) - r2(m_ifn),
         added_by_ifn     = r2(m_both) - r2(m_clu),
         p_cluster_given_ifn = lrt(m_ifn, m_both),
         p_ifn_given_cluster = lrt(m_clu, m_both))
}

res <- bind_rows(lapply(names(feat), function(f) {
  out <- try(fit_pair(feat[[f]]$y, feat[[f]]$type, base), silent = TRUE)
  if (inherits(out, "try-error") || is.null(out)) return(NULL)
  out %>% mutate(feature = f, type = feat[[f]]$type, .before = 1)
})) %>%
  mutate(q_cluster_given_ifn = p.adjust(p_cluster_given_ifn, "BH"),
         q_ifn_given_cluster = p.adjust(p_ifn_given_cluster, "BH")) %>%
  arrange(q_cluster_given_ifn)
write_csv(res, "results/07_added_value_nested_models.csv")

cat("\n=== does subtype add beyond the IFN score? ===\n")
cat("features where subtype adds (BH<0.05):", sum(res$q_cluster_given_ifn < 0.05),
    "of", nrow(res), "\n")
cat("features where IFN adds beyond subtype (BH<0.05):", sum(res$q_ifn_given_cluster < 0.05),
    "of", nrow(res), "\n\n")

# The headline counts mix modalities with very different relationships to IFN:
# immune-cell proportions are expected to track an interferon score, somatic
# alterations are not. Split them, otherwise the two numbers cancel out and
# hide the actual pattern.
by_block <- res %>%
  mutate(modality = sub(":.*$", "", feature)) %>%
  group_by(modality) %>%
  summarise(n_features = n(),
            subtype_adds = sum(q_cluster_given_ifn < 0.05),
            ifn_adds     = sum(q_ifn_given_cluster < 0.05),
            median_R2_IFN     = round(median(r2_ifn), 3),
            median_R2_cluster = round(median(r2_cluster), 3),
            .groups = "drop")
write_csv(by_block, "results/07_added_value_by_modality.csv")
cat("=== breakdown by modality ===\n"); print(by_block)

if (any(res$separation)) {
  cat("\n!! complete separation -- q values below are NOT interpretable:\n")
  print(res %>% filter(separation) %>%
          transmute(feature, n, R2_cluster = round(r2_cluster, 3),
                    q = signif(q_cluster_given_ifn, 2)))
  cat("   (a subtype is 100% or 0% altered for these genes; the logistic fit is degenerate.\n",
      "    Report them as defining alterations of that subtype, not as model comparisons.)\n")
}
cat("\n")
print(res %>% slice_head(n = 15) %>%
        transmute(feature, n, R2_IFN = round(r2_ifn, 3), R2_cluster = round(r2_cluster, 3),
                  added_by_cluster = round(added_by_cluster, 3),
                  q = signif(q_cluster_given_ifn, 2)), n = 15)

# --------------------------------- FIGURE ------------------------------------
top <- res %>% slice_min(q_cluster_given_ifn, n = 18) %>%
  mutate(feature = factor(feature, levels = rev(feature)))
pA <- top %>% select(feature, `IFN score alone` = r2_ifn, `IFN + subtype` = r2_both) %>%
  pivot_longer(-feature, names_to = "model", values_to = "r2") %>%
  ggplot(aes(r2, feature, colour = model)) +
  geom_line(aes(group = feature), colour = "grey75", linewidth = 0.45, orientation = "y") +
  geom_point(size = 2.4) +
  scale_colour_manual(values = c(`IFN score alone` = "grey45", `IFN + subtype` = "#B2182B"),
                      name = NULL) +
  labs(subtitle = "a  Variance explained: IFN score alone vs IFN score plus subtype",
       x = expression("explained variation ("*R^2*", McFadden pseudo-"*R^2*" for binary features)"),
       y = NULL) +
  theme_icca(10)

pB <- ggplot(res, aes(added_by_cluster, added_by_ifn)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.4) +
  geom_point(aes(colour = q_cluster_given_ifn < 0.05), size = 2, alpha = 0.85) +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey70"),
                      labels = c("ns", "subtype adds, BH < 0.05"), name = NULL) +
  labs(subtitle = "b  Which modality carries the unique information?",
       x = "gained by adding subtype to IFN", y = "gained by adding IFN to subtype") +
  theme_icca(10)

fig <- (pA | pB) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(
    title = "Does the integrated subtype carry information the IFN score does not?",
    subtitle = sprintf(paste0("Nested models across all %d patients. Points above the diagonal in b ",
                              "are features better explained by IFN; below, by subtype."), nrow(base)),
    caption = paste0("Tested in both directions so the comparison cannot favour subtype by construction. ",
                     "This replaces the model A-E comparison proposed for the\neight treated patients, ",
                     "where 3 DC vs 5 PD cannot separate any of the candidate models."),
    theme = theme_icca(11))
ggsave("figures/fig07_added_value.png", fig, width = 13, height = 7.5, dpi = 220)

# ---------------- descriptive overlay for the treated patients ---------------
if ("Response" %in% names(scores) && any(!is.na(scores$Response))) {
  # scores already carries Response (written by 01_rna_programmes.R). Joining
  # pheno again would create Response.x / Response.y and break the select below.
  tr <- scores %>% filter(!is.na(Response))
  prog <- setdiff(names(scores), c("PatID","Cluster","Cohort","IDH1","OS_MONTHS","OS_STATUS","Response"))
  pdat <- tr %>% select(PatID, Cluster, Response, all_of(prog)) %>%
    pivot_longer(all_of(prog), names_to = "Programme", values_to = "score") %>%
    mutate(Programme = gsub("HALLMARK_", "", Programme))
  p <- ggplot(pdat, aes(score, Programme, colour = Response, shape = Cluster)) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.4) +
    geom_point(size = 2.6, alpha = 0.9) +
    scale_colour_manual(values = RESP_COL) +
    labs(title = sprintf("Pre-treatment molecular profile of the %d ivosidenib-treated patients", nrow(tr)),
         subtitle = sprintf("Individual patients, no group statistics: %d disease control vs %d progressive disease",
                            sum(tr$Response == "DC"), sum(tr$Response == "PD")),
         x = "programme score (mean z across cohort)", y = NULL,
         caption = "Descriptive only. No threshold, no classifier, no p-value from this panel.") +
    theme_icca(10)
  ggsave("figures/fig07b_treated_patient_profiles.png", p, width = 9, height = 7, dpi = 220)
  write_csv(tr, "results/07_treated_patient_overlay.csv")
  cat("\ntreated-patient overlay written (n =", nrow(tr), ")\n")
} else cat("\nNo response labels -- treated-patient overlay skipped.\n")

cat("\nDone -> results/07_*.csv, figures/fig07*.png\n")
