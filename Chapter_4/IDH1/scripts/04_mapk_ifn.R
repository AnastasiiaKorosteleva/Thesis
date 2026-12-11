# =============================================================================
# 04_mapk_ifn.R  --  the Wan et al. hypothesis, tested at cohort scale
#
# Slide 16 rests on a single NF1-altered, PD, IFN-low patient. n = 1 is an
# anecdote. The same hypothesis -- MAPK pathway alteration attenuates the IFN
# response -- is testable in all 183 DNA+RNA patients, where it has power.
#
# POSITIVE CONTROL: a transcriptional MAPK-output score (DUSP4/6, SPRY2/4,
# ETV4/5, PHLDA1, EPHA2, CCND1). If genomic MAPK alteration does not raise it,
# the alteration calls are not capturing functional pathway activation and any
# null result on IFN is uninterpretable. That control is reported FIRST.
#
# Note: these are PRE-TREATMENT specimens. Wan et al. describe alterations that
# EMERGE under ivosidenib. A null result here does not contradict them.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(patchwork)
})
source("scripts/_common.R")

dat    <- readRDS("results/icca_analysis_set.rds")
dna    <- dat$dna
scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE)

pat <- scores$PatID[scores$PatID %in% rownames(dna)]
sc  <- scores %>% filter(PatID %in% pat)
dm  <- dna[sc$PatID, , drop = FALSE]
mapk_present <- intersect(MAPK_GENES, colnames(dm))
sc$MAPK_alt <- apply(dm[, mapk_present, drop = FALSE], 1,
                     function(x) as.integer(any(x == 1, na.rm = TRUE)))
sc$IDH1_alt <- dm[, "IDH1"]

cat("patients with DNA + RNA:", nrow(sc), "\n")
cat("MAPK-altered:", sum(sc$MAPK_alt == 1), "| IDH1-altered:", sum(sc$IDH1_alt == 1), "\n")
cat("MAPK-altered among IDH1-mutant:", sum(sc$MAPK_alt == 1 & sc$IDH1_alt == 1), "\n\n")
print(sapply(mapk_present, function(g) sum(dm[, g] == 1, na.rm = TRUE)))

READOUTS <- c("MAPK_OUTPUT",                         # positive control, listed first
              "HALLMARK_INTERFERON_ALPHA_RESPONSE",
              "HALLMARK_INTERFERON_GAMMA_RESPONSE",
              "MHC_I_ANTIGEN_PRESENTATION", "MHC_II", "CYTOTOXIC_T")

# ---------------------- 1. MAPK-altered vs wild-type -------------------------
run_set <- function(d, label) {
  bind_rows(lapply(READOUTS, function(f) {
    e <- wilcox_effect(d[[f]][d$MAPK_alt == 1], d[[f]][d$MAPK_alt == 0])
    if (is.null(e)) return(NULL)
    e %>% mutate(readout = f, subset = label, .before = 1)
  }))
}
res <- bind_rows(
  run_set(sc, sprintf("all patients (n = %d)", nrow(sc))),
  run_set(filter(sc, IDH1_alt == 1), sprintf("IDH1-mutant only (n = %d)", sum(sc$IDH1_alt == 1)))
) %>% group_by(subset) %>% mutate(p_adj_BH = p.adjust(p_value, "BH")) %>% ungroup()
write_csv(res, "results/04_MAPK_IFN_tests.csv")

cat("\n--- MAPK-altered vs wild-type ---\n")
print(res %>% transmute(subset, readout, n1, n2,
                        median_diff = round(median_diff, 3),
                        rank_biserial = round(rank_biserial, 3),
                        p = signif(p_value, 3), q = signif(p_adj_BH, 3)), n = 20)

# ------------------------ 2. how much power is there? ------------------------
# Smallest rank-biserial effect detectable at 80% power, two-sided alpha 0.05,
# via the Wilcoxon ARE approximation to a two-sample t-test on ranks.
min_detectable <- function(n1, n2) {
  d <- (qnorm(0.975) + qnorm(0.80)) * sqrt(1 / n1 + 1 / n2)   # Cohen's d
  out <- 2 * pnorm(d / sqrt(2)) - 1                            # -> rank-biserial
  ifelse(n1 < 2 | n2 < 2, NA_real_, out)
}
pw <- res %>% distinct(subset, n1, n2) %>%
  mutate(min_detectable_rank_biserial = round(min_detectable(n1, n2), 2))
write_csv(pw, "results/04_power.csv")
cat("\n--- detectable effect at 80% power ---\n"); print(pw)

# ------------------------- 3. per-gene breakdown -----------------------------
per_gene <- bind_rows(lapply(mapk_present, function(g) {
  v <- dm[, g]
  if (sum(v == 1, na.rm = TRUE) < 5) return(NULL)
  bind_rows(lapply(READOUTS, function(f) {
    e <- wilcox_effect(sc[[f]][v == 1], sc[[f]][v == 0])
    if (is.null(e)) return(NULL)
    e %>% mutate(Gene = g, readout = f, .before = 1)
  }))
})) %>% mutate(p_adj_BH = p.adjust(p_value, "BH"))
write_csv(per_gene, "results/04_MAPK_per_gene.csv")
cat("\n--- per-gene, IFN-alpha ---\n")
print(per_gene %>% filter(readout == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
        transmute(Gene, n_altered = n1, rank_biserial = round(rank_biserial, 2),
                  p = signif(p_value, 3), q = signif(p_adj_BH, 3)))

# ------------------------------- 4. FIGURE -----------------------------------
lab_map <- c(MAPK_OUTPUT = "MAPK output\n(positive control)",
             HALLMARK_INTERFERON_ALPHA_RESPONSE = "IFN-alpha",
             HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN-gamma",
             MHC_I_ANTIGEN_PRESENTATION = "MHC-I", MHC_II = "MHC-II",
             CYTOTOXIC_T = "cytotoxic T")

pdat <- sc %>% select(PatID, MAPK_alt, IDH1_alt, all_of(READOUTS)) %>%
  pivot_longer(all_of(READOUTS), names_to = "readout", values_to = "score") %>%
  mutate(Readout = factor(lab_map[readout], levels = lab_map),
         MAPK = factor(ifelse(MAPK_alt == 1, "altered", "wild-type"),
                       levels = c("wild-type", "altered")))
ann <- res %>% filter(grepl("^all", subset)) %>%
  mutate(Readout = factor(lab_map[readout], levels = lab_map),
         lab = sprintf("r = %+.2f\np = %.2g", rank_biserial, p_value))

pA <- ggplot(pdat, aes(MAPK, score, fill = MAPK)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.55, linewidth = 0.3, width = 0.62) +
  geom_jitter(width = 0.14, size = 0.6, alpha = 0.5) +
  geom_text(data = ann, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.15, size = 2.9, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~ Readout, nrow = 1) +
  scale_fill_manual(values = c(`wild-type` = "grey78", altered = "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.28))) +
  labs(subtitle = sprintf("a  All %d patients with DNA and RNA", nrow(sc)),
       y = "programme score (mean z)", x = "MAPK-pathway alteration") +
  theme_icca(10) + theme(legend.position = "none")

idh <- pdat %>% filter(IDH1_alt == 1)
ann2 <- res %>% filter(grepl("^IDH1", subset)) %>%
  mutate(Readout = factor(lab_map[readout], levels = lab_map),
         lab = sprintf("r = %+.2f\np = %.2g", rank_biserial, p_value))
pB <- ggplot(idh, aes(MAPK, score, fill = MAPK)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.55, linewidth = 0.3, width = 0.62) +
  geom_jitter(width = 0.14, size = 0.9, alpha = 0.7) +
  geom_text(data = ann2, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
            vjust = 1.15, size = 2.9, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~ Readout, nrow = 1) +
  scale_fill_manual(values = c(`wild-type` = "grey78", altered = "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.28))) +
  labs(subtitle = sprintf("b  IDH1-mutant patients only (n = %d; %d MAPK-altered)",
                          sum(sc$IDH1_alt == 1), sum(sc$IDH1_alt == 1 & sc$MAPK_alt == 1)),
       y = "programme score (mean z)", x = "MAPK-pathway alteration") +
  theme_icca(10) + theme(legend.position = "none")

pg <- per_gene %>% filter(readout == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  mutate(Gene = sprintf("%s (n = %d)", Gene, n1)) %>% arrange(rank_biserial) %>%
  mutate(Gene = factor(Gene, levels = Gene),
         lo = rank_biserial - 1.96 * sqrt((1 - rank_biserial^2) / (n1 + n2 - 2)),
         hi = rank_biserial + 1.96 * sqrt((1 - rank_biserial^2) / (n1 + n2 - 2)))
pC <- ggplot(pg, aes(rank_biserial, Gene)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, colour = "grey45", linewidth = 0.45) +
  geom_point(size = 2.6, colour = "#B2182B") +
  labs(subtitle = "c  IFN-alpha effect per MAPK gene (altered vs wild-type)",
       x = "rank-biserial effect size on IFN-alpha", y = NULL) +
  theme_icca(10)

fig <- (pA / pB / pC) + plot_layout(heights = c(1, 1, 0.85)) +
  plot_annotation(
    title = "Does MAPK-pathway alteration attenuate the IFN response before treatment?",
    subtitle = paste0("Testing the Wan et al. mechanism across the whole cohort rather than in the single ",
                      "NF1-altered patient on slide 16"),
    caption = paste0(
      "Read the positive control first: if genomic MAPK alteration does not raise the MAPK ",
      "transcriptional output score, the alteration calls are not\ncapturing pathway activation and the IFN ",
      "comparison cannot be interpreted. These are pre-treatment specimens; Wan et al. describe ",
      "alterations that\nEMERGE under ivosidenib, so a null result here is not evidence against that model."),
    theme = theme_icca(11))
ggsave("figures/fig04_mapk_vs_ifn.png", fig, width = 12, height = 11, dpi = 220)

cat("\nDone -> results/04_*.csv, figures/fig04_mapk_vs_ifn.png\n")
