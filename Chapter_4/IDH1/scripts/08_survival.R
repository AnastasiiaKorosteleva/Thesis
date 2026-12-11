# =============================================================================
# 08_survival.R  --  is the taxonomy prognostic, and is it new?
#
# Two questions a reviewer will ask about any new subtyping:
#   1. Does it separate survival, and does it survive adjustment for stage/age?
#   2. Is it just a relabelling of an existing iCCA classifier?
# Combined_clinical.csv already carries the Bao / Sia / Serrano / Sulpice /
# Anderson calls, so (2) costs nothing to answer.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(survival); library(survminer); library(patchwork)
})
source("scripts/_common.R")

dat   <- readRDS("results/icca_analysis_set.rds")
pheno <- dat$pheno %>%
  mutate(OS_MONTHS = as.numeric(OS_MONTHS), OS_STATUS = as.numeric(OS_STATUS),
         AGE = as.numeric(AGE), Stage = factor(Tumor_stage), Cluster = factor(Cluster)) %>%
  filter(is.finite(OS_MONTHS), is.finite(OS_STATUS))
cat("patients with survival:", nrow(pheno), "| events:", sum(pheno$OS_STATUS == 1), "\n")

# ------------------------------ 1. Kaplan-Meier ------------------------------
fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ Cluster, data = pheno)
lr  <- survdiff(Surv(OS_MONTHS, OS_STATUS) ~ Cluster, data = pheno)
p_lr <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
cat(sprintf("log-rank across subtypes: p = %.4g\n", p_lr))

km <- ggsurvplot(fit, data = pheno, risk.table = TRUE, conf.int = FALSE,
                 palette = unname(CLUST_COL[levels(pheno$Cluster)]),
                 xlab = "Overall survival (months)", ylab = "Survival probability",
                 legend.title = "Subtype", legend.labs = levels(pheno$Cluster),
                 risk.table.height = 0.26, pval = sprintf("log-rank p = %.3g", p_lr),
                 pval.coord = c(5, 0.08), ggtheme = theme_icca(11), censor.size = 3)
png("figures/fig08_survival_KM.png", width = 8.5, height = 7.5, units = "in", res = 220)
print(km); dev.off()

# ------------------------- 2. multivariable Cox ------------------------------
cox_dat <- pheno %>% select(OS_MONTHS, OS_STATUS, Cluster, AGE, Gender, Stage, Cohort) %>%
  filter(complete.cases(.)) %>% mutate(across(where(is.character), factor))
cat("\nCox model n =", nrow(cox_dat), "| events:", sum(cox_dat$OS_STATUS == 1), "\n")
# Stage is recorded for one cohort only, so Cohort can collapse to a single level
# after complete-case filtering. Keep only covariates that still vary.
cox_dat <- droplevels(cox_dat)
covars <- c("AGE", "Gender", "Stage", "Cohort")
covars <- covars[vapply(covars, function(v) {
  x <- cox_dat[[v]]; if (is.factor(x)) nlevels(x) >= 2 else length(unique(x)) > 1
}, logical(1))]
cat("covariates retained:", paste(covars, collapse = ", "), "\n")
f_full <- reformulate(c("Cluster", covars), response = "Surv(OS_MONTHS, OS_STATUS)")
f_red  <- reformulate(covars,              response = "Surv(OS_MONTHS, OS_STATUS)")
cox <- coxph(f_full, data = cox_dat)
print(summary(cox)$coefficients)

cox_tab <- broom_like <- as.data.frame(summary(cox)$coefficients) %>%
  rownames_to_column("term") %>%
  transmute(term, HR = `exp(coef)`, se = `se(coef)`, z, p = `Pr(>|z|)`,
            CI_lo = exp(coef - 1.96 * se), CI_hi = exp(coef + 1.96 * se))
write_csv(cox_tab, "results/08_cox_model.csv")
# Does subtype contribute once stage and age are in the model?
cox_red <- coxph(f_red, data = cox_dat)
lrt <- anova(cox_red, cox)
cat(sprintf("\nLRT, subtype added to age/sex/stage/cohort: p = %.4g\n", lrt$`Pr(>|Chi|)`[2]))
write_csv(tibble(test = "subtype | age+sex+stage+cohort", n = nrow(cox_dat),
                 df = lrt$Df[2], p_value = lrt$`Pr(>|Chi|)`[2]),
          "results/08_cox_subtype_LRT.csv")

# ------------------ 3. is this just an existing classifier? ------------------
adj_rand <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- factor(a[ok]); b <- factor(b[ok])
  n <- length(a); if (n < 10) return(NA_real_)
  tb <- table(a, b); ch2 <- function(x) x * (x - 1) / 2
  idx <- sum(ch2(tb)); ea <- sum(ch2(rowSums(tb))); eb <- sum(ch2(colSums(tb)))
  exp_idx <- ea * eb / ch2(n); max_idx <- (ea + eb) / 2
  (idx - exp_idx) / (max_idx - exp_idx)
}
CLASSIFIERS <- c("Bao iCCA class", "Sia iCCA class", "Serrano iCCA class",
                 "Sulpice iCCA class", "Anderson CCA class")
cmp <- bind_rows(lapply(CLASSIFIERS, function(cc) {
  v <- pheno[[cc]]; v[v %in% c("N.a.", "NA", "")] <- NA      # N.a. is "not assigned"
  ok <- !is.na(v) & !is.na(pheno$Cluster)
  if (sum(ok) < 20 || length(unique(v[ok])) < 2) return(NULL)
  # does the published classifier separate survival in this cohort?
  dd <- data.frame(OS_MONTHS = pheno$OS_MONTHS[ok], OS_STATUS = pheno$OS_STATUS[ok],
                   grp = factor(v[ok]))
  sd_cc <- survdiff(Surv(OS_MONTHS, OS_STATUS) ~ grp, data = dd)
  tibble(classifier = cc, n_assigned = sum(ok), n_classes = nlevels(dd$grp),
         adjusted_rand = adj_rand(pheno$Cluster, v),
         logrank_p_classifier = 1 - pchisq(sd_cc$chisq, length(sd_cc$n) - 1))
})) %>% arrange(desc(adjusted_rand))
write_csv(cmp, "results/08_classifier_concordance.csv")
cat("\n=== concordance with published iCCA classifiers ===\n")
print(cmp %>% mutate(adjusted_rand = round(adjusted_rand, 3),
                     logrank_p_classifier = signif(logrank_p_classifier, 3)))
cat("\n(adjusted Rand = 0 is chance agreement, 1 is identical partitions)\n")

# Cross-tabulate against the best-agreeing classifier that was actually called on
# enough patients -- a high ARI on 23 patients is not worth plotting.
best <- cmp %>% filter(n_assigned >= 50) %>% slice_max(adjusted_rand, n = 1) %>% pull(classifier)
if (length(best) == 0) best <- cmp$classifier[1]
cat("\ncross-tabulating against:", best, "\n")
ct <- pheno %>% mutate(v = .data[[best]]) %>% filter(!v %in% c("N.a.", NA)) %>%
  count(Cluster, v)
write_csv(ct, "results/08_crosstab_best_classifier.csv")

# --------------------------------- FIGURE ------------------------------------
pA <- ggplot(cmp, aes(adjusted_rand, reorder(gsub(" class", "", classifier), adjusted_rand))) +
  geom_col(fill = "#2B5D8C", width = 0.62) +
  geom_text(aes(label = sprintf("ARI %.2f  (n = %d)", adjusted_rand, n_assigned)),
            hjust = -0.08, size = 3) +
  scale_x_continuous(limits = c(0, max(cmp$adjusted_rand, na.rm = TRUE) * 1.9),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(subtitle = "a  Agreement with published iCCA classifiers",
       x = "adjusted Rand index (0 = chance, 1 = identical)", y = NULL) +
  theme_icca(10)

pB <- ggplot(ct, aes(v, Cluster, fill = n)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = n), size = 3.4,
            colour = ifelse(ct$n > max(ct$n) * 0.6, "white", "grey15")) +
  scale_fill_gradient(low = "#EAF0F6", high = "#2B5D8C", name = "patients") +
  labs(subtitle = sprintf("b  Cross-tabulation against %s", gsub(" class", "", best)),
       x = NULL, y = NULL) +
  theme_icca(10) + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                         panel.grid = element_blank())

cf <- cox_tab %>% filter(grepl("^Cluster", term)) %>%
  mutate(term = gsub("^Cluster", "", term))
pC <- ggplot(cf, aes(HR, term)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.16,
                 colour = "grey45", linewidth = 0.5) +
  geom_point(size = 2.6, colour = "#B2182B") +
  scale_x_log10() +
  labs(subtitle = sprintf("c  Subtype hazard ratios vs %s, adjusted for %s",
                          levels(cox_dat$Cluster)[1], paste(tolower(covars), collapse = ", ")),
       x = "hazard ratio (log scale)", y = NULL) +
  theme_icca(10)

fig <- (pA | pB) / pC + plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    title = "Is the MultiNBS taxonomy prognostic, and is it new?",
    subtitle = sprintf("Log-rank across subtypes p = %.3g (n = %d); subtype added to %s: p = %.3g (n = %d)",
                       p_lr, nrow(pheno), paste(tolower(covars), collapse = "/"),
                       lrt$`Pr(>|Chi|)`[2], nrow(cox_dat)),
    caption = paste0("Published classifiers were called on the Hanover subset only, so n is smaller ",
                     "than the clustered cohort. A low adjusted Rand index means\nthe MultiNBS partition ",
                     "is not a relabelling of that classifier -- it does not by itself make the new ",
                     "partition more useful."),
    theme = theme_icca(11))
ggsave("figures/fig08b_classifier_novelty.png", fig, width = 12, height = 8.5, dpi = 220)

cat("\nDone -> results/08_*.csv, figures/fig08*.png\n")
