library(readr); library(dplyr); library(tidyr); library(survival)
library(survminer); library(ggplot2); library(ggalluvial)

## ---- 0. settings ----------------------------------------------------------
BASE <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main"

CLIN_FILE <- file.path(BASE, "pyNBS_development/Combined/input/Combined_clinical.csv")
ALT_FILE  <- file.path(BASE, "pyNBS_development/Combined/input/Combined_binary_matrix.csv")
models <- c(
  genomic   = file.path(BASE, "pyNBS_development/Combined/8915/best_models/Combined",
                        "Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv"),
  multiomic = file.path(BASE, "MultiNBS/results",
                        "sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct",
                        "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv"))
OUT_DIR <- file.path(BASE, "MultiNBS/code/Compare_clusters_genomicVSmultiOmic")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

TOP_N    <- 4      # genes per cluster entering the primary test family
MIN_GRP  <- 5      # minimum patients per side of any test
XMAX     <- 200    # shared x-axis for panels A and B
N_PERM   <- 1000   # subsampling draws for panel G
set.seed(1)

# Panel E: which multi-omic cluster each genomic cluster is compared against.
# "best" = the multi-omic cluster with the highest Jaccard overlap.
PAIRING <- c("1" = "1", "2" = "4", "3" = "2", "4" = "2", "5" = "5", "6" = "best")
E_LABEL_SIZE <- 3.0

# comparisons displayed in panels A and B
SHOW <- list(
  genomic   = data.frame(Cluster = c("2","2","5","5"),
                         term    = c("TERT","TP53","TP53","CDKN2A+TP53"),
                         stringsAsFactors = FALSE),
  multiomic = NULL)          # NULL = every cluster, same terms, where evaluable
SHOW_TERMS <- c("TERT","TP53","CDKN2A+TP53")

## ---- 1. load --------------------------------------------------------------
clin_full <- read_csv(CLIN_FILE, show_col_types = FALSE) %>%
  distinct(PatID, .keep_all = TRUE) %>% mutate(PatientID = as.character(PatID))
surv <- clin_full %>%
  transmute(PatientID, time = OS_MONTHS, event = OS_STATUS) %>%
  filter(!is.na(time), !is.na(event), time > 0)

alt <- read_csv(ALT_FILE, show_col_types = FALSE)
names(alt)[1] <- "PatientID"; alt$PatientID <- as.character(alt$PatientID)
genes <- setdiff(names(alt), "PatientID")

cl_list <- lapply(models, function(p)
  read_csv(p, show_col_types = FALSE) %>% distinct(PatientID, .keep_all = TRUE) %>%
    mutate(PatientID = as.character(PatientID), Cluster = factor(Cluster)))
names(cl_list) <- names(models)
A_list <- lapply(cl_list, function(x) inner_join(x, alt, by = "PatientID"))

## ---- 2. one two-group survival test ---------------------------------------
run_test <- function(D, hit) {
  D$status <- factor(ifelse(hit, "alt", "wt"), levels = c("wt", "alt"))
  n_alt <- sum(D$status == "alt"); n_wt <- sum(D$status == "wt")
  if (min(n_alt, n_wt) < MIN_GRP)
    return(list(stat = data.frame(n_alt = n_alt, n_wt = n_wt, med_alt = NA,
                                  med_wt = NA, HR = NA, p = NA), dat = NULL))
  md <- as.numeric(summary(survfit(Surv(time, event) ~ status, data = D))$table[, "median"])
  sd <- survdiff(Surv(time, event) ~ status, data = D)
  cx <- coxph(Surv(time, event) ~ status, data = D)
  list(stat = data.frame(n_alt = n_alt, n_wt = n_wt,
                         med_alt = round(md[2], 1), med_wt = round(md[1], 1),
                         HR = round(exp(coef(cx))[1], 2),
                         p = 1 - pchisq(sd$chisq, 1)),
       dat = D[, c("time", "event", "status")])
}

## ---- 3. PRIMARY test family: top-N genes, singles / pairs / triples -------
res <- data.frame(); long <- data.frame()

for (nm in names(A_list)) {
  A <- A_list[[nm]]
  for (k in levels(A$Cluster)) {
    inK <- A$Cluster == k
    f    <- colMeans(A[inK, genes, drop = FALSE])
    topN <- names(sort(f, decreasing = TRUE))[1:TOP_N]
    D0 <- A[inK, c("PatientID", topN)] %>% inner_join(surv, by = "PatientID")
    if (!nrow(D0)) next
    
    combos <- c(
      lapply(topN, function(g) list(test = "single", gs = g)),
      lapply(combn(topN, 2, simplify = FALSE), function(g) list(test = "pair",   gs = g)),
      lapply(combn(topN, 3, simplify = FALSE), function(g) list(test = "triple", gs = g)))
    
    for (cb in combos) {
      gs  <- cb$gs
      hit <- if (length(gs) == 1) D0[[gs]] == 1 else rowSums(D0[, gs]) == length(gs)
      rt  <- run_test(D0, hit)
      trm <- paste(sort(gs), collapse = "+")   # alphabetical, so the same gene set has the same label in both models
      res <- rbind(res, cbind(
        data.frame(model = nm, Cluster = k, test = cb$test, term = trm,
                   freq = round(mean(hit), 3)), rt$stat))
      if (!is.null(rt$dat))
        long <- rbind(long, cbind(rt$dat,
                                  data.frame(model = nm, Cluster = k, test = cb$test, term = trm)))
    }
  }
}

## ---- 4. BH correction, within model and test type -------------------------
res <- res %>% group_by(model, test) %>%
  mutate(q_BH = ifelse(is.na(p), NA, p.adjust(p, "BH"))) %>% ungroup() %>%
  as.data.frame()

write.csv(res, file.path(OUT_DIR, "fig_primary_test_results.csv"), row.names = FALSE)
cat("primary test family:", nrow(res), "tests,",
    sum(!is.na(res$p)), "evaluable\n")

## ---- 5. cluster naming (frequency-based) ----------------------------------
mapping <- do.call(rbind, lapply(names(A_list), function(nm) {
  A <- A_list[[nm]]
  do.call(rbind, lapply(levels(A$Cluster), function(k) {
    f <- sort(colMeans(A[A$Cluster == k, genes, drop = FALSE]), decreasing = TRUE)
    data.frame(model = nm, Cluster = k, n_patients = sum(A$Cluster == k),
               label = paste(names(f)[1:3], collapse = "_"),
               frequencies = paste(round(f[1:3], 2), collapse = " / "))
  }))
}))
write.csv(mapping, file.path(OUT_DIR, "fig_cluster_naming.csv"), row.names = FALSE)
cat("\n=== cluster naming (3 most frequent genes per cluster) ===\n")
print(mapping, row.names = FALSE)

## ---- 6. annotation coverage in the multi-omic cohort ----------------------
CLIN_VARS <- c("AGE","Gender","TUMOR_GRADE","DUCT_TYPE","Tumor_stage","TMB",
               "TMB_status","MSI","TUMOR_SIZE","TUMOR_PURITY","CA19_HIGH","ECOG_BIN","DZ_EXTENT",
               "LVI","PNI","POSITIVE_MARGIN","POSITIVE_LYMPH_NODE","CIRRHOSIS",
               "CHRONIC_HEPATITIS_ANY_TYPE","DIABETES_STATUS","SMOKING_STATUS","SYSTEMIC_CHEMO",
               "ADJUVANT_CHEMO","RECURRENCE","Estimate.Stroma","Estimate.Immune","ECM_status",
               "HRD_sig","Cohort")
CLIN_VARS <- intersect(CLIN_VARS, names(clin_full))
mo_ids <- cl_list$multiomic$PatientID
coverage <- clin_full %>% filter(PatientID %in% mo_ids) %>%
  summarise(across(all_of(CLIN_VARS), ~ sum(!is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_recorded") %>%
  mutate(n_total = length(mo_ids), pct = round(100 * n_recorded / n_total)) %>%
  arrange(n_recorded)
write.csv(coverage, file.path(OUT_DIR, "fig_multiomic_coverage.csv"), row.names = FALSE)
cat("\n=== variables with ZERO coverage in the multi-omic cohort ===\n")
print(coverage$variable[coverage$n_recorded == 0])

## ---- 7. PANELS A and B ----------------------------------------------------
# comparisons to display, with p and q looked up from `res`
disp <- res %>% filter(term %in% SHOW_TERMS, !is.na(p))
dispA <- disp %>% filter(model == "genomic") %>%
  inner_join(SHOW$genomic, by = c("Cluster", "term"))
dispB <- disp %>% filter(model == "multiomic")

cat("\n=== panel A (genomic) ===\n")
print(dispA[, c("Cluster","test","term","n_alt","n_wt","med_alt","med_wt","HR","p","q_BH")],
      row.names = FALSE)
cat("\n=== panel B (multi-omic, same comparisons) ===\n")
print(dispB[, c("Cluster","test","term","n_alt","n_wt","med_alt","med_wt","HR","p","q_BH")],
      row.names = FALSE)
write.csv(rbind(dispA, dispB), file.path(OUT_DIR, "fig_panelAB_stats.csv"), row.names = FALSE)

km_panel <- function(st, letter, subtitle, file, ncol = 4) {
  if (!nrow(st)) { cat("panel", letter, ": nothing evaluable\n"); return(invisible()) }
  st$panel <- sprintf("cl%s: %s", st$Cluster, st$term)
  L <- long %>% inner_join(st[, c("model","Cluster","test","term")],
                           by = c("model","Cluster","test","term")) %>%
    mutate(panel = sprintf("cl%s: %s", Cluster, term))
  L$panel  <- factor(L$panel, levels = st$panel)
  lab <- st %>% transmute(panel = factor(panel, levels = st$panel),
                          txt  = sprintf("p = %.3g\nq = %.3g", p, q_BH),
                          txt2 = sprintf("mut n = %d   wt n = %d", n_alt, n_wt))
  fit <- survfit(Surv(time, event) ~ status, data = L)
  g <- ggsurvplot_facet(fit, L, facet.by = "panel", pval = FALSE, ncol = ncol,
                        xlab = "Months", ylab = "Overall survival",
                        short.panel.labs = TRUE, legend.title = "") +
    geom_text(data = lab, aes(x = 0.45 * XMAX, y = 0.95, label = txt),
              hjust = 0, vjust = 1, size = 3.0, inherit.aes = FALSE) +
    geom_text(data = lab, aes(x = 0, y = -0.11, label = txt2),
              hjust = 0, vjust = 0.5, size = 2.9, colour = "grey25", inherit.aes = FALSE) +
    coord_cartesian(xlim = c(0, XMAX), ylim = c(-0.17, 1), clip = "off") +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    labs(title = paste0(letter, "  ", subtitle))
  ggsave(file.path(OUT_DIR, file), g, width = 2.9 * ncol,
         height = max(3.4, 2.9 * ceiling(nlevels(L$panel) / ncol)),
         dpi = 300, limitsize = FALSE)
}
km_panel(dispA, "A", "Genomic clusters: within-cluster overall survival",
         "fig_panelA_genomic.png")
km_panel(dispB, "B", "Multi-omic clusters: the same comparisons",
         "fig_panelB_multiomic.png")

## ---- 8. PANELS C and D (shared colour scale) ------------------------------
hm_file <- file.path(OUT_DIR, "step2_clinical_heterogeneity.csv")
if (file.exists(hm_file)) {
  hm <- read.csv(hm_file) %>% filter(!is.na(p)) %>%
    mutate(logp = -log10(p), panel = paste0("cl", Cluster, ": ", gene))
  LIM <- c(0, max(hm$logp))
  for (nm in unique(hm$model)) {
    L <- ifelse(nm == "genomic", "C", "D")
    D <- hm[hm$model == nm, ]
    g <- ggplot(D, aes(panel, variable, fill = logp)) +
      geom_tile(colour = "grey90") +
      geom_text(data = D[D$p < 0.05, ], aes(label = "*"), vjust = 0.75, size = 3.5) +
      scale_fill_gradient(low = "white", high = "firebrick", limits = LIM,
                          name = expression(-log[10](p))) +
      labs(title = sprintf("%s  Clinical heterogeneity within clusters - %s", L, nm),
           subtitle = "* raw p < 0.05; colour scale shared between C and D",
           x = NULL, y = NULL) +
      theme_minimal(base_size = 8) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave(file.path(OUT_DIR, sprintf("fig_panel%s_%s.png", L, nm)), g,
           width = 10, height = 7, dpi = 300)
  }
} else cat("\n[panels C/D skipped: run the clinical-heterogeneity script first]\n")

## ---- 9. PANEL E - Sankey ---------------------------------------------------
P <- inner_join(cl_list$genomic   %>% rename(cl_gen = Cluster),
                cl_list$multiomic %>% rename(cl_mo  = Cluster), by = "PatientID")
tab <- table(P$cl_gen, P$cl_mo); N <- sum(tab)
ch2 <- function(x) x * (x - 1) / 2
ARI <- (sum(ch2(tab)) - sum(ch2(rowSums(tab))) * sum(ch2(colSums(tab))) / ch2(N)) /
  ((sum(ch2(rowSums(tab))) + sum(ch2(colSums(tab)))) / 2 -
     sum(ch2(rowSums(tab))) * sum(ch2(colSums(tab))) / ch2(N))
pij <- tab / N; pi_ <- rowSums(pij); pj_ <- colSums(pij)
H <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }
NMI <- sum(ifelse(pij > 0, pij * log(pij / outer(pi_, pj_)), 0)) / sqrt(H(pi_) * H(pj_))

jac <- as.data.frame(tab); names(jac) <- c("cl_gen","cl_mo","shared")
jac$jaccard <- round(jac$shared / (rowSums(tab)[jac$cl_gen] +
                                     colSums(tab)[jac$cl_mo] - jac$shared), 3)
jac <- jac[order(-jac$jaccard), ]
write.csv(jac, file.path(OUT_DIR, "fig_jaccard.csv"), row.names = FALSE)
cat(sprintf("\n=== ARI = %.3f | NMI = %.3f ===\n", ARI, NMI))
print(head(jac, 6), row.names = FALSE)

## --- per-stratum statistics for the Sankey ---------------------------------
# ARI is defined for a PAIR of partitions, not for one cluster, so the number
# shown in a box is the one-vs-rest ARI of that cluster against its partner:
# both partitions are binarised ("this cluster" vs "everything else") and the
# ARI of the resulting 2x2 table is computed. Jaccard = shared / union.
ari_pair <- function(a_bin, b_bin) {
  tb <- table(a_bin, b_bin)
  if (nrow(tb) < 2L || ncol(tb) < 2L) return(NA_real_)
  nn <- sum(tb)
  s_ij <- sum(ch2(tb)); s_i <- sum(ch2(rowSums(tb))); s_j <- sum(ch2(colSums(tb)))
  expct <- s_i * s_j / ch2(nn)
  denom <- (s_i + s_j) / 2 - expct
  if (denom == 0) return(NA_real_)
  (s_ij - expct) / denom
}

jac_mat <- outer(rownames(tab), colnames(tab), Vectorize(function(g, m)
  tab[g, m] / (sum(tab[g, ]) + sum(tab[, m]) - tab[g, m])))
dimnames(jac_mat) <- dimnames(tab)

# genomic side: partner from PAIRING ("best" = highest Jaccard)
gen_stats <- do.call(rbind, lapply(rownames(tab), function(g) {
  want <- unname(PAIRING[g])     # NA when this cluster is absent from PAIRING
  best <- colnames(tab)[which.max(jac_mat[g, ])]
  m    <- if (is.null(want) || is.na(want) || want == "best") best else want
  if (!m %in% colnames(tab)) {
    warning("PAIRING for genomic cluster ", g, " names an unknown multi-omic cluster: ", m)
    m <- best
  }
  data.frame(side = "G", cluster = g, partner = m, n = sum(tab[g, ]),
             shared = tab[g, m], jaccard = jac_mat[g, m],
             ARI = ari_pair(P$cl_gen == g, P$cl_mo == m),
             partner_is_best = identical(m, best), stringsAsFactors = FALSE)
}))

# multi-omic side: partner = best-matching genomic cluster (several genomic
# clusters may feed one multi-omic cluster, so PAIRING does not invert)
mo_stats <- do.call(rbind, lapply(colnames(tab), function(m) {
  g <- rownames(tab)[which.max(jac_mat[, m])]
  data.frame(side = "M", cluster = m, partner = g, n = sum(tab[, m]),
             shared = tab[g, m], jaccard = jac_mat[g, m],
             ARI = ari_pair(P$cl_gen == g, P$cl_mo == m),
             partner_is_best = TRUE, stringsAsFactors = FALSE)
}))

strat_stats <- rbind(gen_stats, mo_stats)
strat_stats$stratum <- paste0(strat_stats$side, strat_stats$cluster)
strat_stats$label <- sprintf("%s\nn = %d\nJ %.2f (%s%s)",
                             strat_stats$stratum, strat_stats$n, strat_stats$jaccard,
                             ifelse(strat_stats$side == "G", "M", "G"),
                             strat_stats$partner)
write.csv(strat_stats[, c("side","cluster","partner","n","shared","jaccard","ARI",
                          "partner_is_best")],
          file.path(OUT_DIR, "fig_panelE_stratum_stats.csv"), row.names = FALSE)
cat("\n=== panel E: per-stratum ARI (one-vs-rest, against the paired cluster) ===\n")
print(strat_stats[, c("side","cluster","partner","n","shared","jaccard","ARI",
                      "partner_is_best")], row.names = FALSE)
if (any(!gen_stats$partner_is_best))
  cat("NOTE: PAIRING differs from the best-Jaccard partner for genomic cluster(s): ",
      paste(gen_stats$cluster[!gen_stats$partner_is_best], collapse = ", "), "\n", sep = "")

strat_lab <- stats::setNames(strat_stats$label, strat_stats$stratum)

fl <- as.data.frame(tab); names(fl) <- c("genomic","multiomic","n"); fl <- fl[fl$n > 0, ]
fl$G <- factor(paste0("G", fl$genomic)); fl$M <- factor(paste0("M", fl$multiomic))
gE <- ggplot(fl, aes(axis1 = G, axis2 = M, y = n)) +
  geom_alluvium(aes(fill = G), width = 0.38, alpha = 0.75) +
  geom_stratum(width = 0.38, fill = "grey95", colour = "grey40") +
  geom_text(stat = "stratum", size = E_LABEL_SIZE, lineheight = 0.95,
            aes(label = strat_lab[as.character(after_stat(stratum))])) +
  scale_x_discrete(limits = c("genomic K=6", "multi-omic K=5"), expand = c(0.18, 0.18)) +
  scale_fill_discrete(name = "genomic cluster") +
  labs(title = sprintf("E  Patient redistribution after multi-omic integration (n = %d)", N),
       subtitle = sprintf(paste0("global ARI = %.3f, NMI = %.3f;  in each box: n and the ",
                                 "Jaccard overlap (J) with the paired cluster"),
                          ARI, NMI), y = "patients", x = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_DIR, "fig_panelE_sankey.png"), gE, width = 9.5, height = 7, dpi = 300)

## ---- 10. PANEL F - genomic cluster 2 redistributed ------------------------
SPLIT <- "2"
S2 <- P %>% filter(cl_gen == SPLIT) %>% left_join(alt, by = "PatientID") %>%
  inner_join(surv, by = "PatientID") %>% mutate(cl_mo = droplevels(cl_mo))
S2 <- S2 %>% filter(cl_mo %in% names(which(table(S2$cl_mo) >= MIN_GRP))) %>%
  mutate(cl_mo = droplevels(cl_mo))
tp  <- S2 %>% group_by(cl_mo) %>% summarise(n = n(), TP53 = round(100 * mean(TP53)),
                                            .groups = "drop")
ftp <- fisher.test(table(S2$TP53, S2$cl_mo), simulate.p.value = TRUE, B = 10000)$p.value
sdF <- survdiff(Surv(time, event) ~ cl_mo, data = S2)
pF  <- 1 - pchisq(sdF$chisq, length(sdF$n) - 1)
write.csv(tp, file.path(OUT_DIR, "fig_cluster2_destinations.csv"), row.names = FALSE)

gF <- ggsurvplot(survfit(Surv(time, event) ~ cl_mo, data = S2), data = S2,
                 conf.int = FALSE, risk.table = TRUE, xlab = "Months", ylab = "Overall survival",
                 legend.title = "multi-omic cluster",
                 legend.labs = sprintf("M%s (TP53 %d%%, n=%d)", levels(S2$cl_mo), tp$TP53, tp$n),
                 title = sprintf("F  Genomic cluster %s redistributed by multi-omic assignment", SPLIT))
gF$plot <- gF$plot + annotate("text", x = 0, y = 0.08, hjust = 0, size = 3.2,
                              label = sprintf("log-rank across destinations: p = %.3g\nTP53 frequency gradient: Fisher p = %.3g",
                                              pF, ftp))
ggsave(file.path(OUT_DIR, "fig_panelF_cluster2.png"), gF$plot, width = 7.5, height = 5, dpi = 300)
cat(sprintf("\npanel F: log-rank p = %.3g | TP53 gradient p = %.3g\n", pF, ftp))

## ---- 11. cohort replication + PANEL G (power by subsampling) --------------
cohort <- clin_full %>% transmute(PatientID, Cohort)
MO_COHORTS <- clin_full %>% filter(PatientID %in% mo_ids) %>%
  count(Cohort) %>% filter(n > 0) %>% pull(Cohort)
cat("\nmulti-omic cohort composition:", paste(MO_COHORTS, collapse = ", "), "\n")

Ag <- A_list$genomic %>% inner_join(surv, by = "PatientID") %>%
  inner_join(cohort, by = "PatientID")

rep_tab <- data.frame()
for (k in c("2","5")) for (g in c("TP53","TERT")) {
  D <- Ag[Ag$Cluster == k, ]
  for (lab in c("all", "multi-omic cohorts", "other cohorts")) {
    Dx <- switch(lab, "all" = D,
                 "multi-omic cohorts" = D[D$Cohort %in% MO_COHORTS, ],
                 "other cohorts"      = D[!D$Cohort %in% MO_COHORTS, ])
    rt <- run_test(Dx, Dx[[g]] == 1)
    rep_tab <- rbind(rep_tab, data.frame(Cluster = k, gene = g, subset = lab,
                                         rt$stat[, c("n_alt","n_wt","HR","p")]))
  }
}
rep_tab$p <- signif(rep_tab$p, 3)
write.csv(rep_tab, file.path(OUT_DIR, "fig_cohort_replication.csv"), row.names = FALSE)
cat("\n=== cohort replication of the within-cluster effect ===\n")
print(rep_tab, row.names = FALSE)

mo_sizes <- sort(unique(as.numeric(table(cl_list$multiomic$Cluster))))
pw <- data.frame()
for (k in c("2","5")) {
  D <- Ag[Ag$Cluster == k, ]
  for (nn in mo_sizes) {
    if (nn > nrow(D)) next
    hits <- replicate(N_PERM, {
      d <- D[sample(nrow(D), nn), ]
      rt <- run_test(d, d$TP53 == 1)
      if (is.na(rt$stat$p)) NA else rt$stat$p < 0.05 })
    pw <- rbind(pw, data.frame(Cluster = paste0("genomic cl", k), n = nn,
                               detected = 100 * mean(hits, na.rm = TRUE), evaluable = sum(!is.na(hits))))
  }
}
write.csv(pw, file.path(OUT_DIR, "fig_power_subsampling.csv"), row.names = FALSE)
cat("\n=== panel G: detection rate for TP53 when subsampled ===\n")
print(pw, row.names = FALSE)

gG <- ggplot(pw, aes(n, detected, colour = Cluster)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  geom_hline(yintercept = 80, linetype = "dashed", colour = "grey50") +
  scale_x_continuous(breaks = mo_sizes) + ylim(0, 100) +
  labs(title = "G  Would the within-cluster effect be detectable at multi-omic cluster sizes?",
       subtitle = sprintf("TP53 split, %d random subsamples per size; dashed line = 80%% power",
                          N_PERM),
       x = "patients sampled (observed multi-omic cluster sizes)",
       y = "log-rank p < 0.05 (% of subsamples)", colour = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "fig_panelG_power.png"), gG, width = 7, height = 4.5, dpi = 300)

cat("\nAll figures and tables written to:", OUT_DIR, "\n")
print(list.files(OUT_DIR, pattern = "^fig_"))