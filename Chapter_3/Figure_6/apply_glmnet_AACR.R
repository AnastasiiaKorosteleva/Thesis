################################################################################
## GLMNET ONLY
## Train on 8915 labelled cohort -> assign AACR patients to clusters
## + permutation p-value for each AACR assignment
################################################################################

library(readr)
library(dplyr)
library(matrixStats)
library(glmnet)
library(parallel)
library(writexl)


have_qvalue <- requireNamespace("qvalue", quietly = TRUE)
if (!have_qvalue) {
  message("NOTE: package 'qvalue' not installed - Storey q-value columns will be skipped. ",
          "Install with BiocManager::install('qvalue') to enable them.")
}

# ==============================================================================
# 1. PATHS
# ==============================================================================

prop_base <- paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/")

clusters_file <- file.path(
  prop_base,  "cluster_assignments_alpha_0_5_K_6.csv")

train_prop <- file.path(prop_base, "propagated_scores_alpha_0_5.csv.gz")


aacr_prop <- file.path(prop_base,"AACR_propagated_mutations_20260924_alpha_0_5_Combined_HI_Ideker_lab_Network.csv")
out_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_6"


# ==============================================================================
# 2. GLMNET + PERMUTATION PARAMETERS
# ==============================================================================

SEED <- 1
set.seed(SEED)

EN_ALPHA <- 0.5
NFOLDS   <- 5

## CHANGED: 1000 -> 10000. Lowers per-patient floor from ~1e-3 to ~1e-4.
## The pooled null (below) already fixes the floor for free, so 10000 is a
## supplement; set back to 1000 if runtime matters and rely on the pooled p.
N_PERM   <- 10000

FAMILY <- "multinomial"
TYPE_MULTINOMIAL <- "grouped"

P_THRESHOLD <- 0.05

## NEW: which lambda to use for the observed + permutation fits.
## "lambda.min" = least shrinkage = sharpest posteriors = most power here.
## You may also set LAMBDA_SELECTION <- "custom" and LAMBDA_CUSTOM <- <value>.
LAMBDA_SELECTION <- "lambda.min"
LAMBDA_CUSTOM    <- NA_real_

## NEW: turn the pooled-null p-value on. This is the main fix.
USE_POOLED_NULL <- TRUE

MC_CORES <- max(1L, parallel::detectCores() - 1L)

message("glmnet parameters:")
message("  family            = ", FAMILY)
message("  alpha             = ", EN_ALPHA)
message("  type.multinomial  = ", TYPE_MULTINOMIAL)
message("  nfolds            = ", NFOLDS)
message("  permutations      = ", N_PERM)
message("  lambda selection  = ", LAMBDA_SELECTION)
message("  pooled null       = ", USE_POOLED_NULL)
message("  seed              = ", SEED)
message("  parallel cores    = ", MC_CORES)


# ==============================================================================
# 3. LOAD TRAINING CLUSTER LABELS
# ==============================================================================

cl <- as.data.frame(
  readr::read_csv(clusters_file, show_col_types = FALSE, progress = FALSE)
)

lab_id  <- as.character(cl$PatientID)
lab_val <- paste0("Class_", as.integer(cl$Cluster))


# ==============================================================================
# 4. LOAD TRAINING PROPAGATED MATRIX
# ==============================================================================

tt  <- readr::read_csv(train_prop, show_col_types = FALSE, progress = FALSE)
tid <- as.character(tt[[1]])

Xtr <- as.matrix(tt[, -1, drop = FALSE])
storage.mode(Xtr) <- "double"
rownames(Xtr) <- tid
colnames(Xtr) <- trimws(colnames(Xtr))

if (length(base::intersect(colnames(Xtr), lab_id)) >
    length(base::intersect(rownames(Xtr), lab_id))) {
  message("Transposing training matrix: Patient IDs were in columns")
  Xtr <- t(Xtr)
}

common_tr <- base::intersect(rownames(Xtr), lab_id)
stopifnot("No PatientID overlap between training matrix and cluster file" =
            length(common_tr) > 0)

Xtr <- Xtr[common_tr, , drop = FALSE]

ytr <- factor(
  lab_val[match(common_tr, lab_id)],
  levels = paste0("Class_", 1:6)
)
lv <- levels(ytr)

stopifnot(nrow(Xtr) == length(ytr), !anyNA(ytr))

message(sprintf("Training cohort: %d patients x %d genes", nrow(Xtr), ncol(Xtr)))
message("Training cluster sizes: ",
        paste(names(table(ytr)), table(ytr), sep = "=", collapse = " | "))


# ==============================================================================
# 5. LOAD AACR PROPAGATED MATRIX
# ==============================================================================

tbl <- readr::read_csv(aacr_prop, show_col_types = FALSE, progress = FALSE)
ids <- as.character(tbl[[1]])

Xte <- as.matrix(tbl[, -1, drop = FALSE])
storage.mode(Xte) <- "double"
rownames(Xte) <- ids
colnames(Xte) <- trimws(colnames(Xte))

message(sprintf("AACR cohort: %d patients x %d genes", nrow(Xte), ncol(Xte)))


# ==============================================================================
# 6. RETAIN ONLY SHARED GENES
# ==============================================================================

common_genes <- base::intersect(colnames(Xtr), colnames(Xte))
stopifnot("Fewer than 10 shared genes between training and AACR" =
            length(common_genes) >= 10)

Xtr <- Xtr[, common_genes, drop = FALSE]
Xte <- Xte[, common_genes, drop = FALSE]

message("Shared training/AACR genes: ", length(common_genes))


# AACR cohort: 1079 patients x 488 genes
# Shared training/AACR genes: 348

# ==============================================================================
# 7. PREPROCESSING  (rank->normal + z-score, fit on training only)
# ==============================================================================

prep_fit <- function(Xtr) {
  qtr <- apply(Xtr, 2, function(col) qnorm((rank(col) - 0.5) / length(col)))
  mu  <- colMeans(qtr)
  sdv <- matrixStats::colSds(qtr)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  list(
    mu = mu, sdv = sdv,
    ecdfs = lapply(seq_len(ncol(Xtr)), function(j) ecdf(Xtr[, j])),
    genes = colnames(Xtr), n = nrow(Xtr)
  )
}

prep_apply <- function(pp, X) {
  X <- X[, pp$genes, drop = FALSE]
  q <- sapply(seq_along(pp$genes), function(j) {
    pr <- pp$ecdfs[[j]](X[, j])
    pr <- pmin(pmax(pr, 0.5 / pp$n), 1 - 0.5 / pp$n)
    qnorm(pr)
  })
  colnames(q) <- pp$genes
  rownames(q) <- rownames(X)
  sweep(sweep(q, 2, pp$mu, "-"), 2, pp$sdv, "/")
}

pp_full <- prep_fit(Xtr)
ztr <- prep_apply(pp_full, Xtr)
zte <- prep_apply(pp_full, Xte)

message(sprintf("Prepared matrices: training %d x %d | AACR %d x %d",
                nrow(ztr), ncol(ztr), nrow(zte), ncol(zte)))


# ==============================================================================
# 8. SELECT GLMNET LAMBDA ON REAL TRAINING LABELS
# ==============================================================================
library(glmnet)
set.seed(SEED)
cv_fit <- cv.glmnet(
  x = ztr, y = ytr, family = FAMILY,
  alpha = EN_ALPHA, nfolds = NFOLDS, type.multinomial = TYPE_MULTINOMIAL
)

LAMBDA_MIN <- cv_fit$lambda.min
LAMBDA_1SE <- cv_fit$lambda.1se

LAMBDA_USED <- switch(
  LAMBDA_SELECTION,
  "lambda.min" = LAMBDA_MIN,
  "lambda.1se" = LAMBDA_1SE,
  "custom"     = LAMBDA_CUSTOM,
  stop("Unknown LAMBDA_SELECTION")
)
stopifnot(is.finite(LAMBDA_USED))

message("\nSelected glmnet parameters:")
message("  alpha       = ", EN_ALPHA)
message("  lambda.min  = ", signif(LAMBDA_MIN, 6))
message("  lambda.1se  = ", signif(LAMBDA_1SE, 6))
message("  lambda USED = ", signif(LAMBDA_USED, 6), "  (", LAMBDA_SELECTION, ")")


# ==============================================================================
# 9. FIT GLMNET AND PREDICT AACR  (lambda fixed across observed + permutations)
# ==============================================================================

predict_glmnet_aacr <- function(ylab, lambda_value) {
  fit <- glmnet(
    x = ztr, y = ylab, family = FAMILY,
    alpha = EN_ALPHA, type.multinomial = TYPE_MULTINOMIAL,
    thresh = 1e-7, maxit = 5e5
  )
  po <- predict(fit, newx = zte, s = lambda_value, type = "response")
  if (length(dim(po)) == 3) po <- po[, , 1]
  po <- as.matrix(po)
  po <- po[, lv, drop = FALSE]
  assigned_class <- lv[max.col(po, ties.method = "first")]
  confidence <- apply(po, 1, max)
  list(post = po, class = assigned_class, confidence = confidence)
}


# ==============================================================================
# 10. OBSERVED AACR PREDICTIONS
# ==============================================================================

message("\nFitting observed glmnet model...")
obs <- predict_glmnet_aacr(ylab = ytr, lambda_value = LAMBDA_USED)
message("Observed AACR assignments completed.")
print(table(obs$class))


# ==============================================================================
# 11. LABEL-PERMUTATION TEST
#
# For each permutation: shuffle training labels, refit glmnet, predict AACR,
# record the per-patient maximum class probability (the null confidence vector).
# ==============================================================================

message("\nRunning ", N_PERM, " label permutations...")

RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)

perm_fun <- function(b) {
  yp <- ytr[sample.int(length(ytr))]
  tryCatch(
    predict_glmnet_aacr(ylab = yp, lambda_value = LAMBDA_USED)$confidence,
    error = function(e) {
      message("Permutation ", b, " failed: ", conditionMessage(e))
      rep(NA_real_, nrow(zte))
    }
  )
}

nulls <- parallel::mclapply(
  X = seq_len(N_PERM), FUN = perm_fun,
  mc.cores = MC_CORES, mc.set.seed = TRUE
)


# ==============================================================================
# 12. REMOVE FAILED PERMUTATIONS
# ==============================================================================

ok_null <- vapply(nulls, function(z) {
  is.numeric(z) && length(z) == nrow(zte) && !all(is.na(z))
}, logical(1))

nulls <- nulls[ok_null]
N_PERM_EFFECTIVE <- length(nulls)

message("Effective permutations: ", N_PERM_EFFECTIVE, "/", N_PERM)
stopifnot("No successful permutations" = N_PERM_EFFECTIVE > 0)

# Null confidence matrix: rows = permutations, cols = AACR patients
null_mat <- do.call(rbind, nulls)          # N_PERM_EFFECTIVE x m
colnames(null_mat) <- rownames(zte)


# ==============================================================================
# 13. PER-PATIENT PERMUTATION P  (original statistic, kept for comparison)
# ==============================================================================

ge_pp <- colSums(sweep(null_mat, 2, obs$confidence, FUN = ">=")) # per-patient exceedances
perm_p_perpatient <- (1 + ge_pp) / (1 + N_PERM_EFFECTIVE)
perm_FDR_perpatient <- p.adjust(perm_p_perpatient, method = "BH")


# ==============================================================================
# 13b. POOLED-NULL PERMUTATION P   (MAIN FIX)
#
# Pool ALL null confidences (N_PERM_EFFECTIVE * m values) into one reference
# distribution and rank each observed confidence against the whole pool.
# Floor becomes 1/(N_PERM_EFFECTIVE*m + 1), removing the BH bottleneck.
# ==============================================================================

if (USE_POOLED_NULL) {
  pooled_null <- as.numeric(null_mat)          # length N_PERM_EFFECTIVE * m
  pooled_null <- pooled_null[is.finite(pooled_null)]
  n_pool <- length(pooled_null)

  pooled_sorted <- sort(pooled_null)
  # number of pooled null values >= each observed confidence
  ge_pool <- n_pool - findInterval(obs$confidence - .Machine$double.eps,
                                   pooled_sorted)
  perm_p_pooled   <- (1 + ge_pool) / (1 + n_pool)
  perm_FDR_pooled <- p.adjust(perm_p_pooled, method = "BH")
  message(sprintf("Pooled null: %d reference values, floor = %.3e",
                  n_pool, 1 / (n_pool + 1)))
} else {
  perm_p_pooled   <- rep(NA_real_, nrow(zte))
  perm_FDR_pooled <- rep(NA_real_, nrow(zte))
}


# ==============================================================================
# 13c. STOREY Q-VALUE  (more powerful FDR; uses the pooled p when available)
# ==============================================================================

base_p_for_q <- if (USE_POOLED_NULL) perm_p_pooled else perm_p_perpatient

if (have_qvalue) {
  qobj <- tryCatch(qvalue::qvalue(base_p_for_q), error = function(e) NULL)
  if (is.null(qobj)) {
    # fall back to a conservative pi0 = 1 if the smoother fails
    qobj <- qvalue::qvalue(base_p_for_q, pi0 = 1)
  }
  qval_storey <- qobj$qvalues
  pi0_est <- qobj$pi0
  message(sprintf("Storey q-value: pi0 = %.3f", pi0_est))
} else {
  qval_storey <- rep(NA_real_, nrow(zte))
  pi0_est <- NA_real_
}


# ==============================================================================
# 14. CLASS PROBABILITIES
# ==============================================================================

prob_table <- as.data.frame(obs$post)
colnames(prob_table) <- paste0(
  "prob_", sub("^Class_", "cluster_", colnames(prob_table))
)


# ==============================================================================
# 15. FINAL AACR PATIENT TABLE
#
# Primary significance = pooled p + BH  (perm_FDR).  The original per-patient
# columns are retained with a _perpatient suffix so nothing is lost.
# ==============================================================================

primary_p   <- if (USE_POOLED_NULL) perm_p_pooled   else perm_p_perpatient
primary_FDR <- if (USE_POOLED_NULL) perm_FDR_pooled else perm_FDR_perpatient

aacr_glmnet_results <- data.frame(
  sample = rownames(zte),
  assigned_cluster = as.integer(sub("^Class_", "", obs$class)),
  assigned_class = obs$class,
  confidence = round(obs$confidence, 6),

  # ---- primary significance (pooled null + BH) ----
  perm_p   = signif(primary_p, 5),
  perm_FDR = signif(primary_FDR, 5),
  significant_p05   = primary_p   < P_THRESHOLD,
  significant_FDR05 = primary_FDR < P_THRESHOLD,

  # ---- Storey q-value (more powerful FDR) ----
  qvalue_storey       = signif(qval_storey, 5),
  significant_qval05  = qval_storey < P_THRESHOLD,

  # ---- original per-patient statistic, kept for comparison ----
  perm_p_perpatient   = signif(perm_p_perpatient, 5),
  perm_FDR_perpatient = signif(perm_FDR_perpatient, 5),
  significant_FDR05_perpatient = perm_FDR_perpatient < P_THRESHOLD,

  prob_table,

  glmnet_family = FAMILY,
  glmnet_alpha = EN_ALPHA,
  glmnet_type_multinomial = TYPE_MULTINOMIAL,
  lambda_used = LAMBDA_USED,
  lambda_selection = LAMBDA_SELECTION,
  lambda_min = LAMBDA_MIN,
  lambda_1se = LAMBDA_1SE,
  nfolds = NFOLDS,
  n_shared_genes = length(common_genes),
  n_perm_requested = N_PERM,
  n_perm_effective = N_PERM_EFFECTIVE,
  pooled_null = USE_POOLED_NULL,
  storey_pi0 = pi0_est,
  seed = SEED,
  row.names = NULL
)

aacr_glmnet_results <- aacr_glmnet_results %>% dplyr::arrange(perm_p)


# ==============================================================================
# 16. GLMNET PARAMETER SUMMARY TABLE
# ==============================================================================

glmnet_parameters <- data.frame(
  model = "glmnet",
  family = FAMILY,
  alpha = EN_ALPHA,
  type_multinomial = TYPE_MULTINOMIAL,
  lambda_min = LAMBDA_MIN,
  lambda_1se = LAMBDA_1SE,
  lambda_used = LAMBDA_USED,
  lambda_selection = LAMBDA_SELECTION,
  nfolds = NFOLDS,
  n_training_patients = nrow(ztr),
  n_AACR_patients = nrow(zte),
  n_shared_genes = length(common_genes),
  n_perm_requested = N_PERM,
  n_perm_effective = N_PERM_EFFECTIVE,
  pooled_null = USE_POOLED_NULL,
  storey_pi0 = pi0_est,
  p_threshold = P_THRESHOLD,
  seed = SEED
)


# ==============================================================================
# 17. CLUSTER ASSIGNMENT SUMMARY
# ==============================================================================

cluster_summary <- aacr_glmnet_results %>%
  dplyr::count(assigned_cluster, name = "n_patients") %>%
  dplyr::mutate(pct_patients = round(100 * n_patients / sum(n_patients), 2)) %>%
  dplyr::arrange(assigned_cluster)


# ==============================================================================
# 18. SIGNIFICANCE SUMMARY  (all methods side by side)
# ==============================================================================

significance_summary <- data.frame(
  n_AACR_patients = nrow(aacr_glmnet_results),

  n_perm_p_lt_0_05      = sum(primary_p < 0.05, na.rm = TRUE),
  pct_perm_p_lt_0_05    = round(100 * mean(primary_p < 0.05, na.rm = TRUE), 2),

  n_FDR_pooled_lt_0_05  = sum(primary_FDR < 0.05, na.rm = TRUE),
  pct_FDR_pooled_lt_0_05= round(100 * mean(primary_FDR < 0.05, na.rm = TRUE), 2),

  n_qval_lt_0_05        = sum(qval_storey < 0.05, na.rm = TRUE),
  pct_qval_lt_0_05      = round(100 * mean(qval_storey < 0.05, na.rm = TRUE), 2),

  n_FDR_perpatient_lt_0_05   = sum(perm_FDR_perpatient < 0.05, na.rm = TRUE),
  pct_FDR_perpatient_lt_0_05 = round(100 * mean(perm_FDR_perpatient < 0.05, na.rm = TRUE), 2)
)


# ==============================================================================
# 19. PRINT RESULTS
# ==============================================================================

cat("\n============================================================\n")
cat("GLMNET AACR RESULTS (revised)\n")
cat("============================================================\n\n")
print(glmnet_parameters)
cat("\nCluster distribution:\n");        print(cluster_summary)
cat("\nPermutation significance (methods side by side):\n"); print(significance_summary)
cat("\nFirst AACR patients:\n");          print(head(aacr_glmnet_results, 20))


# ==============================================================================
# 20. SAVE OUTPUT
# ==============================================================================



writexl::write_xlsx(
  list(
    AACR_per_patient     = aacr_glmnet_results,
    glmnet_parameters    = glmnet_parameters,
    cluster_summary      = cluster_summary,
    significance_summary = significance_summary
  ),
  file.path(out_dir, "GLMNET_AACR_results.xlsx"))




####################################################################################################
#AACR_validation_CGI: https://platform.cgiclinics.eu/
####################################################################################################

library(readxl)
GLMNET_AACR_results <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_6/GLMNET_AACR_results.xlsx")

table(GLMNET_AACR_results$significant_FDR05)
#47/(48+1032)
#4%
#total=1079

####################################################################################################
####################################################################################################
cluster_colors <- c(
  "Class_1" = "red",
  "Class_2" = "#4DAF4A",
  "Class_3" = "#1B9E77",
  "Class_4" = "#377EB8",
  "Class_5" = "#984EA3",
  "Class_6" = "#E6AB02")


# ---- Keep only high-confidence patients (confidence >= 0.5) ------------------
# table() below reports how many pass (per the note, ~18/1111 = 1.6%).





sig_results <- GLMNET_AACR_results %>%
  dplyr::filter(!is.na(perm_FDR), perm_FDR<0.05)
dim(sig_results)
selected_cluster_levels <- unique(sig_results$assigned_class)

selected_clusters <- data.frame(
  sample = sig_results$sample,
  assigned_class = sig_results$assigned_class
) %>%
  dplyr::mutate(
    Cluster = factor(
      assigned_class,
      levels = selected_cluster_levels
    )
  )

binary_file <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/AACR_binary_matrix_lenient.csv"
################################################################################
# A. TOP MUTATED-GENE FREQUENCIES BY CLUSTER
################################################################################
binary_mutation <- readr::read_csv(
  binary_file,
  show_col_types = FALSE,
  progress = FALSE
)



colnames(binary_mutation)[colnames(binary_mutation) == "...1"] <- "Tumor_Sample_Barcode"

if (!"Tumor_Sample_Barcode" %in% names(binary_mutation)) {
  stop("Tumor_Sample_Barcode is missing from: ", binary_file)
}

binary_mutation <- binary_mutation %>%
  dplyr::rename(PatID = Tumor_Sample_Barcode) %>%
  dplyr::mutate(PatID = str_trim(as.character(PatID)))

colnames(selected_clusters)[colnames(selected_clusters) == "sample"] <- "PatID"

mutation_merged <- dplyr::inner_join(
  binary_mutation,
  selected_clusters,
  by = "PatID")

if (nrow(mutation_merged) == 0L) {
  stop(
    "No patient IDs overlap between the binary mutation matrix and ",
    "the selected cluster-assignment file (after confidence >= ", conf_threshold, " filter)."
  )
}

mutation_merged$assigned_class <- NULL

mutation_long <- mutation_merged %>%
  tidyr::pivot_longer(
    cols = -c(PatID, Cluster),
    names_to = "Gene",
    values_to = "Mutated"
  ) %>%
  dplyr::mutate(
    Mutated = suppressWarnings(as.numeric(Mutated))
  )

cluster_sizes <- mutation_merged %>%
  dplyr::distinct(PatID, Cluster) %>%
  dplyr::count(Cluster, name = "cluster_size")

# Total number of patients drawn in the plot (across all retained clusters).
total_patients <- dplyr::n_distinct(mutation_merged$PatID)

gene_counts <- mutation_long %>%
  dplyr::filter(Mutated == 1) %>%
  dplyr::count(Cluster, Gene, name = "n") %>%
  dplyr::left_join(cluster_sizes, by = "Cluster") %>%
  dplyr::mutate(
    percentage = 100 * n / cluster_size
  )

top_n_genes_per_cluster <- 20

selected_gene_counts <- gene_counts %>%
  dplyr::group_by(Cluster) %>%
  dplyr::slice_max(
    order_by = n,
    n = top_n_genes_per_cluster,
    with_ties = FALSE
  ) %>%
  dplyr::mutate(
    Gene = tidytext::reorder_within(Gene, n, Cluster),
    label = paste0(
      n,
      " (",
      round(percentage, 1),
      "%)"
    )
  ) %>%
  dplyr::ungroup()


alpha_text <- "0.5"
k="6"



gene_frequency_name_size <- 20

# Cluster labels describe the trained K=6 model classes.
# facet_wrap(ncol = 2) fills left->right, top->bottom in this factor-level order:
cluster_labels <- c(
  "Class_1" = "KRAS_TP53",       # row 1, left
  "Class_2" = "TP53_TERT",       # row 1, right
  "Class_3" = "IDH1_ARID1A",     # row 2, left
  "Class_4" = "BAP1_FGFR2",      # row 2, right
  "Class_5" = "CDKN2A/B_MTAP",   # row 3, left
  "Class_6" = "ARID1A_PBRM1"     # row 3, right
)
cluster_level_order <- names(cluster_labels)   # Class_1 ... Class_6

# enforce panel order on the plotting data (fill direction follows these levels)
selected_gene_counts <- selected_gene_counts %>%
  dplyr::mutate(Cluster = factor(Cluster, levels = cluster_level_order))

# ---- Facet strip labels carry the per-cluster patient count -----------------
# e.g. "KRAS_TP53\n(n = 42)" so each panel shows how many patients it summarises.
facet_labels <- cluster_sizes %>%
  dplyr::mutate(
    Cluster = factor(Cluster, levels = cluster_level_order),   # same order
    facet_text = paste0(
      cluster_labels[as.character(Cluster)],
      "\n(n = ", cluster_size, ")"
    )
  )
facet_label_vec <- setNames(facet_labels$facet_text, as.character(facet_labels$Cluster))

library(tidyverse)

conf_threshold <- 0.05

p_gene <- ggplot(
  selected_gene_counts,
  aes(
    x = n,
    y = Gene,
    fill = Cluster
  )
) +
  geom_col(width = 0.75) +
  geom_text(
    aes(label = label),
    hjust = -0.08,
    size = 4.2
  ) +
  facet_wrap(
    ~Cluster,
    scales = "free_y",
    ncol = 2,
    dir = "h",                                   # horizontal fill: L->R then down
    labeller = labeller(
      Cluster = facet_label_vec
    )
  ) +
  tidytext::scale_y_reordered() +
  scale_fill_manual(
    values = cluster_colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.4))
  ) +
  labs(
    title = paste0(
      "AACR_Top mutated genes by cluster: alpha = ",
      alpha_text,
      ", K = ",
      k
    ),
    subtitle = paste0(
      "FDR < ", conf_threshold, ": ",
      total_patients, " patients total across ", nrow(cluster_sizes), " clusters"
    ),
    x = "Number of altered patients",
    y = NULL,
    fill = "Cluster"
  ) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "none",
    
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey70"
    ),
    
    # Class names bigger
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    
    # Gene names smaller
    axis.text.y = element_text(
      size = 10,
      face = "bold",
      colour = "black"
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    
    plot.subtitle = element_text(
      size = 11,
      colour = "grey25"
    ),
    
    plot.margin = margin(10, 30, 10, 10)
  )



output_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_6/"



save_ggplot_png <- function(
    plot_object,
    filename,
    width,
    height,
    res = 600) {
  
  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = res
  )
  
  print(plot_object)
  grDevices::dev.off()
}

save_ggplot_png(
  p_gene,
  filename = file.path(
    output_dir,
    "Gene_Freg_GLMNET_Ideker_05_k6_AACR.png"
  ),
  width = 11,
  height = 14
)



save_ggplot_eps <- function(
    plot_object,
    filename,
    width,
    height,
    res = 600) {
  
  grDevices::cairo_ps(
    filename = filename,
    width = width,
    height = height,
    fallback_resolution = res
  )
  
  print(plot_object)
  grDevices::dev.off()
}

save_ggplot_eps(
  p_gene,
  filename = file.path(
    output_dir,
    "Gene_Freg_GLMNET_Ideker_05_k6_AACR.eps"
  ),
  width = 11,
  height = 14
)


# 
# ################################################################################
# # CO-ASSOCIATION HEATMAP FOR THE SELECTED K
# ################################################################################
# 
# clusters <- selected_clusters
# 
# prepare_coassociation_matrix <- function(coassociation_data) {
#   id_candidates <- c("PatientID", "PatID", "Patient_ID", "...1")
#   id_matches <- id_candidates[id_candidates %in% names(coassociation_data)]
# 
#   id_column <- if (length(id_matches) > 0L) {
#     id_matches[[1]]
#   } else {
#     names(coassociation_data)[[1]]
#   }
# 
#   patient_ids <- trimws(as.character(coassociation_data[[id_column]]))
# 
#   if (anyNA(patient_ids) || any(patient_ids == "")) {
#     stop("The co-association matrix contains missing/empty patient IDs.")
#   }
# 
#   if (anyDuplicated(patient_ids)) {
#     stop("The co-association matrix contains duplicated patient IDs.")
#   }
# 
#   coassociation_matrix <- coassociation_data |>
#     dplyr::select(-dplyr::all_of(id_column)) |>
#     as.matrix()
# 
#   storage.mode(coassociation_matrix) <- "numeric"
#   rownames(coassociation_matrix) <- patient_ids
# 
#   if (nrow(coassociation_matrix) != ncol(coassociation_matrix)) {
#     stop("The co-association matrix is not square.")
#   }
# 
#   if (is.null(colnames(coassociation_matrix))) {
#     stop("The co-association matrix has no column names.")
#   }
# 
#   if (!setequal(rownames(coassociation_matrix), colnames(coassociation_matrix))) {
#     stop(
#       "The row and column patient IDs in the co-association matrix do not match."
#     )
#   }
# 
#   coassociation_matrix <- coassociation_matrix[
#     patient_ids,
#     patient_ids,
#     drop = FALSE
#   ]
# 
#   coassociation_matrix
# }
# 
# # ------------------------------------------------------------------------------
# # Parameters
# # ------------------------------------------------------------------------------
# 
# COASSOCIATION_FILE <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/AACR_coassociation_matrix_alpha_0_5_K_6.csv"
# K_VALUE      <- 6
# CONFIG_TAG   <- "AACR"
# NETWORK_NAME <- "Ideker"
# ALPHA_VALUE  <- "0.5"
# OUTPUT_DIR   <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_6/"
# 
# cluster_colors <- c(
#   "Class_1" = "red",
#   "Class_2" = "#4DAF4A",
#   "Class_3" = "#1B9E77",
#   "Class_4" = "#377EB8",
#   "Class_5" = "#984EA3",
#   "Class_6" = "#E6AB02"
# )
# 
# cluster_labels <- c(
#   "Class_1" = "KRAS_TP53",
#   "Class_2" = "TP53_TERT",
#   "Class_3" = "IDH1_ARID1A",
#   "Class_4" = "BAP1_FGFR2",
#   "Class_5" = "CDKN2A/B_MTAP",
#   "Class_6" = "ARID1A_PBRM1"
# )
# 
# # ------------------------------------------------------------------------------
# # Load and prepare co-association matrix
# # ------------------------------------------------------------------------------
# 
# message("\n[1/4] Loading co-association matrix...")
# 
# coassociation_data <- readr::read_csv(
#   COASSOCIATION_FILE,
#   show_col_types = FALSE,
#   progress = FALSE
# )
# 
# message(sprintf(
#   "Co-association matrix loaded: %d rows x %d cols",
#   nrow(coassociation_data), ncol(coassociation_data)
# ))
# 
# coassociation_matrix <- prepare_coassociation_matrix(coassociation_data)
# 
# message(sprintf(
#   "Co-association matrix prepared: %d x %d patients",
#   nrow(coassociation_matrix), ncol(coassociation_matrix)
# ))
# 
# # ------------------------------------------------------------------------------
# # Align patients between co-association matrix and cluster assignments
# # ------------------------------------------------------------------------------
# 
# message("\n[2/4] Aligning patient IDs...")
# 
# common_coassociation_ids <- intersect(
#   rownames(coassociation_matrix),
#   clusters$PatID
# )
# 
# if (length(common_coassociation_ids) == 0L) {
#   stop(
#     "No patient IDs match between the co-association matrix and ",
#     "cluster assignments. Check ID formats in both files."
#   )
# }
# 
# if (
#   length(common_coassociation_ids) < nrow(coassociation_matrix) ||
#   length(common_coassociation_ids) < nrow(clusters)
# ) {
#   message(sprintf(
#     "Co-association/cluster patient sets differ; using %d common patients.",
#     length(common_coassociation_ids)
#   ))
# }
# 
# coassociation_matrix <- coassociation_matrix[
#   common_coassociation_ids,
#   common_coassociation_ids,
#   drop = FALSE
# ]
# 
# coassociation_clusters <- clusters |>
#   dplyr::filter(PatID %in% common_coassociation_ids) |>
#   dplyr::slice(match(common_coassociation_ids, PatID))
# 
# # cluster_vector: named character vector  "Class_1" etc., names = PatID
# cluster_vector <- stats::setNames(
#   coassociation_clusters$Cluster,
#   coassociation_clusters$PatID
# )
# 
# message("Cluster distribution among common patients:")
# print(table(cluster_vector))
# 
# # ------------------------------------------------------------------------------
# # Order patients by cluster (Class_1 first, Class_6 last)
# # then alphabetically within cluster for a clean diagonal
# # ------------------------------------------------------------------------------
# 
# message("\n[3/4] Ordering matrix by cluster...")
# 
# class_levels <- paste0("Class_", seq_len(K_VALUE))   # "Class_1" ... "Class_6"
# 
# ordered_patient_ids <- names(cluster_vector)[
#   order(
#     factor(cluster_vector, levels = class_levels),   # cluster order
#     names(cluster_vector)                            # alphabetical within cluster
#   )
# ]
# 
# ordered_coassociation_matrix <- coassociation_matrix[
#   ordered_patient_ids,
#   ordered_patient_ids,
#   drop = FALSE
# ]
# 
# # ------------------------------------------------------------------------------
# # Build pheatmap annotation
# # Factor levels must match palette names exactly ("Class_1" ... "Class_6")
# # ------------------------------------------------------------------------------
# 
# coassociation_annotation <- data.frame(
#   Cluster = factor(
#     cluster_vector[ordered_patient_ids],
#     levels = class_levels
#   ),
#   row.names = ordered_patient_ids
# )
# 
# # Annotation label: show biological name + n
# cluster_sizes_vec <- table(cluster_vector)
# 
# annotation_labels <- sapply(class_levels, function(cl) {
#   n <- as.integer(cluster_sizes_vec[cl])
#   n <- if (is.na(n)) 0L else n
#   paste0(cluster_labels[cl], "\n(n=", n, ")")
# })
# names(annotation_labels) <- class_levels
# 
# coassociation_annotation_colors <- list(
#   Cluster = cluster_colors   # names = "Class_1" ... "Class_6" -- matches factor levels
# )
# 
# # ------------------------------------------------------------------------------
# # Draw and save heatmap
# # ------------------------------------------------------------------------------
# 
# message("\n[4/4] Drawing and saving co-association heatmap...")
# 
# coassociation_output <- file.path(
#   OUTPUT_DIR,
#   paste0("Consensus_clustering_heatmap_", CONFIG_TAG, ".png")
# )
# 
# grDevices::png(
#   filename = coassociation_output,
#   width    = 11,     # wider than before so legend is not clipped
#   height   = 9,
#   units    = "in",
#   res      = 600
# )
# 
# pheatmap::pheatmap(
#   ordered_coassociation_matrix,
#   annotation_row    = coassociation_annotation,
#   annotation_col    = coassociation_annotation,
#   annotation_colors = coassociation_annotation_colors,
#   cluster_rows      = FALSE,
#   cluster_cols      = FALSE,
#   show_rownames     = FALSE,
#   show_colnames     = FALSE,
#   color             = grDevices::colorRampPalette(c("white", "blue"))(100),
#   breaks            = seq(0, 1, length.out = 101),
#   border_color      = NA,
#   annotation_legend = TRUE,
#   legend            = TRUE,
#   main              = paste0(
#     "Consensus co-association matrix\n",
#     NETWORK_NAME, ", alpha = ", ALPHA_VALUE, ", K = ", K_VALUE
#   )
# )
# 
# grDevices::dev.off()
# 
# message("Saved: ", coassociation_output)
# 
