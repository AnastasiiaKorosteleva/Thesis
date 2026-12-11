# =============================================================================
# 05_restricted_contrasts.R  --  answers the slide-14 TODO
#     "Can we only compare cl2/3 and cl5?"
#
# Short answer: yes, and it buys real power -- but ONLY if the restriction is
# pre-specified. Dropping clusters after seeing the five-group result and then
# re-correcting over the same features is a post-hoc subset, which inflates the
# false-discovery rate rather than controlling it.
#
# This script quantifies exactly what the restriction buys, by running three
# testing strategies over the same features and comparing how many discoveries
# each yields. The BH family is defined by WHAT WAS TESTED in each strategy.
#
# It runs on the RNA programmes now and automatically includes the mIHC panels
# as soon as they are present in the analysis object.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(ggplot2)
  library(patchwork)
})
source("scripts/_common.R")

# ----------------------------- CONFIGURATION ---------------------------------
# The restricted contrast, pre-specified. Slide 14 proposes C2/C3 vs C5 under
# the deck's beta=0.80 labels. Edit these two lines, not the code below.
GROUP_A <- c("C2", "C3")
GROUP_B <- c("C5")

# Features you would pre-register as the hypothesis-driven subset (strategy C).
PRESPECIFIED <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                  "MHC_I_ANTIGEN_PRESENTATION", "CYTOTOXIC_T", "HALLMARK_TGF_BETA_SIGNALING")

dat    <- readRDS("results/icca_analysis_set.rds")
scores <- read_csv("results/01_programme_scores.csv", show_col_types = FALSE)

blocks <- list(`RNA programmes` = list(
  data = scores,
  features = setdiff(names(scores), c("PatID","Cluster","Cohort","IDH1",
                                      "OS_MONTHS","OS_STATUS","Response"))))
if (!is.null(dat$mihc)) {
  md <- dat$mihc %>% inner_join(dat$pheno %>% select(PatID, Cluster), by = "PatID")
  blocks[["mIHC"]] <- list(data = md, features = setdiff(names(md), c("PatID", "Cluster")))
  cat("mIHC block included:", length(blocks$mIHC$features), "features,", nrow(md), "patients\n")
} else cat("mIHC not in the analysis object -- running on RNA programmes only.\n")

# ------------------------------ the three strategies -------------------------
strategy_A <- function(d, feats) {                      # all five clusters, KW
  kw_tests(as.data.frame(d), feats) %>%
    transmute(feature, n, p_value, p_adj_BH, effect = epsilon2,
              strategy = "A  all 5 clusters (Kruskal-Wallis)")
}
strategy_B <- function(d, feats, sub) {                 # restricted, all features
  bind_rows(lapply(feats, function(f) {
    e <- wilcox_effect(sub[[f]][sub$grp == "A"], sub[[f]][sub$grp == "B"])
    if (is.null(e)) return(NULL)
    e %>% mutate(feature = f, n = n1 + n2, effect = abs(rank_biserial))
  })) %>% mutate(p_adj_BH = p.adjust(p_value, "BH"),
                 strategy = sprintf("B  %s vs %s, all features",
                                    paste(GROUP_A, collapse = "/"), paste(GROUP_B, collapse = "/"))) %>%
    select(feature, n, p_value, p_adj_BH, effect, strategy)
}
strategy_C <- function(res_B, feats_pre) {              # restricted, pre-specified subset
  res_B %>% filter(feature %in% feats_pre) %>%
    mutate(p_adj_BH = p.adjust(p_value, "BH"),
           strategy = sprintf("C  %s vs %s, %d pre-specified features",
                              paste(GROUP_A, collapse = "/"), paste(GROUP_B, collapse = "/"),
                              length(intersect(feats_pre, res_B$feature))))
}

all_res <- bind_rows(lapply(names(blocks), function(bn) {
  d <- blocks[[bn]]$data; feats <- blocks[[bn]]$features
  d$Cluster <- as.character(d$Cluster)
  sub <- d %>% mutate(grp = case_when(Cluster %in% GROUP_A ~ "A",
                                      Cluster %in% GROUP_B ~ "B", TRUE ~ NA_character_)) %>%
    filter(!is.na(grp))
  cat(sprintf("\n[%s] restricted contrast: %d vs %d patients (of %d)\n", bn,
              sum(sub$grp == "A"), sum(sub$grp == "B"), nrow(d)))
  rB <- strategy_B(d, feats, sub)
  bind_rows(strategy_A(d, feats), rB, strategy_C(rB, PRESPECIFIED)) %>% mutate(block = bn)
}))
write_csv(all_res, "results/05_restricted_contrast_strategies.csv")

# ------------------------------- what it buys --------------------------------
summ <- all_res %>% group_by(block, strategy) %>%
  summarise(n_features_tested = n(),
            n_nominal_p05 = sum(p_value < 0.05),
            n_BH_q05      = sum(p_adj_BH < 0.05),
            min_q         = min(p_adj_BH), .groups = "drop")
write_csv(summ, "results/05_restricted_contrast_summary.csv")
cat("\n=== what the restriction buys ===\n")
print(summ %>% mutate(min_q = signif(min_q, 3)), n = 30)

# features whose verdict changes between strategies A and B
flip <- all_res %>% filter(grepl("^A", strategy) | grepl("^B", strategy)) %>%
  select(block, feature, strategy, p_adj_BH) %>%
  mutate(s = ifelse(grepl("^A", strategy), "A", "B")) %>%
  select(-strategy) %>% pivot_wider(names_from = s, values_from = p_adj_BH,
                                    names_prefix = "q_") %>%
  mutate(verdict = case_when(q_A < 0.05 & q_B >= 0.05 ~ "only with all 5 clusters",
                             q_A >= 0.05 & q_B < 0.05 ~ "only in the restricted contrast",
                             q_A < 0.05 & q_B < 0.05  ~ "both",
                             TRUE                      ~ "neither"))
write_csv(flip, "results/05_strategy_verdict_per_feature.csv")
cat("\n=== verdict per feature ===\n"); print(table(flip$block, flip$verdict))

# --------------------------------- FIGURE ------------------------------------
pA <- ggplot(summ, aes(x = strategy, y = n_BH_q05, fill = block)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%d / %d", n_BH_q05, n_features_tested)),
            position = position_dodge(0.8), vjust = -0.4, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c(`RNA programmes` = "#2B5D8C", mIHC = "#C97B2B"), name = NULL) +
  scale_x_discrete(labels = function(x) gsub("  ", "\n", x)) +
  labs(subtitle = "a  Discoveries surviving BH < 0.05 under each testing strategy",
       y = "features with q < 0.05", x = NULL) +
  theme_icca(10)

pB <- all_res %>%
  mutate(strategy_short = substr(strategy, 1, 1)) %>%
  ggplot(aes(effect, -log10(p_adj_BH), colour = strategy_short)) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_point(size = 1.9, alpha = 0.85) +
  facet_wrap(~ block, scales = "free_x") +
  scale_colour_manual(values = c(A = "grey45", B = "#2166AC", C = "#B2182B"),
                      name = "strategy") +
  labs(subtitle = "b  Effect size vs adjusted significance",
       x = "effect size (epsilon-squared for A; |rank-biserial| for B and C)",
       y = expression(-log[10]~"BH q")) +
  theme_icca(10)

chg <- flip %>% filter(verdict == "only in the restricted contrast")
pC <- if (nrow(chg) > 0) {
  chg %>% mutate(feature = gsub("HALLMARK_", "", feature)) %>%
    pivot_longer(c(q_A, q_B), names_to = "strategy", values_to = "q") %>%
    ggplot(aes(-log10(q), reorder(feature, -log10(q)), colour = strategy)) +
    geom_vline(xintercept = -log10(0.05), linetype = 2, colour = "grey55", linewidth = 0.4) +
    geom_line(aes(group = feature), colour = "grey75", linewidth = 0.4, orientation = "y") +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c(q_A = "grey45", q_B = "#2166AC"),
                        labels = c("all 5 clusters", "restricted"), name = NULL) +
    labs(subtitle = "c  Features that only reach significance once the contrast is restricted",
         x = expression(-log[10]~"BH q"), y = NULL) + theme_icca(10)
} else {
  ggplot() + annotate("text", 0, 0, size = 3.6, colour = "grey30",
    label = "c  No feature changed verdict:\nthe restriction did not rescue anything") +
    theme_void()
}

h_c <- if (nrow(chg) > 0) 0.9 else 0.18   # collapse panel c when nothing flipped
fig <- (pA / pB / pC) + plot_layout(heights = c(1, 1, h_c)) +
  plot_annotation(
    title = sprintf("Should we restrict the comparison to %s vs %s?",
                    paste(GROUP_A, collapse = "/"), paste(GROUP_B, collapse = "/")),
    subtitle = paste0("Restricting to two groups raises power per test and shrinks the ",
                      "correction family, but is only valid if decided in advance"),
    caption = paste0(
      "Strategy A tests all five clusters at once; B tests the restricted contrast over the same ",
      "feature list; C tests it over a pre-registered feature subset.\n",
      "If the restriction is chosen AFTER inspecting A, the reported q values from B or C no longer ",
      "control the false-discovery rate -- report them as exploratory."),
    theme = theme_icca(11))
ggsave("figures/fig05_restricted_contrasts.png", fig, width = 11,
       height = if (nrow(chg) > 0) 11 else 8, dpi = 220)

cat("\nDone -> results/05_*.csv, figures/fig05_restricted_contrasts.png\n")
