#!/usr/bin/env Rscript
# =============================================================================
# make_PART2_supervised_summary.R

# =============================================================================


library(readr)
library(dplyr)
library(matrixStats)
library(parallel)


.env <- function(key, default) {
  v <- Sys.getenv(key)
  if (nzchar(v)) v else default
}

# ---- paths (identical to CMSCaller_NTP.R PART 2) ---------------------------
prop_base <- .env(
  "SF4_PROP_BASE",
  paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
         "pyNBS_development/Combined/8915/best_models/Combined/Combined_Ideker")
)
clusters_file <- .env("SF4_CLUSTERS",
                      file.path(prop_base, "0_5", "K_6",
                                "cluster_assignments_alpha_0_5_K_6.csv"))
train_prop    <- .env("SF4_TRAIN_PROP",
                      file.path(prop_base, "propagated_scores_alpha_0_5.csv.gz"))
aacr_prop     <- .env(
  "SF4_AACR_PROP",
  paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/iCCA_datasets/AACR_Genie/",
         "Network_propagation/Network_propagation_Only/AACR/Ideker/0_5/",
         "Ideker_lab_Network/",
         "propagated_mutations_20260806_alpha_0_5_AACR_Genie_Ideker_lab_Network.csv")
)
out_dir <- .env(
  "SF4_TABLE_OUT_DIR",
  paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/",
         "Stratification_paper_final/data")
)

missing_inputs <- c(clusters_file, train_prop, aacr_prop)
missing_inputs <- missing_inputs[!file.exists(missing_inputs)]
if (length(missing_inputs) > 0) {
  stop("Input file(s) not found:\n", paste0("  - ", missing_inputs, collapse = "\n"))
}

# ---- parameters (identical to CMSCaller_NTP.R PART 2) ----------------------
SEED        <- as.integer(.env("SF4_SEED", "1")); set.seed(SEED)
EN_ALPHA    <- as.numeric(.env("SF4_EN_ALPHA", "0.5"))
NFOLDS      <- as.integer(.env("SF4_NFOLDS", "5"))
N_PERM      <- as.integer(.env("SF4_N_PERM", "1000"))
P_THRESHOLD <- as.numeric(.env("SF4_P_THRESHOLD", "0.05"))
MC_CORES    <- as.integer(.env("SF4_MC_CORES",
                               as.character(max(1L, parallel::detectCores() - 1L))))
METHODS     <- trimws(strsplit(.env("SF4_METHODS", "sda,pamr,glmnet"),
                               ",", fixed = TRUE)[[1]])

# Each method needs its own package; load only the ones actually requested, so
# a subset run (e.g. SF4_METHODS=pamr,glmnet) does not require all three.
.method_pkg <- c(sda = "sda", pamr = "pamr", glmnet = "glmnet")
for (m in METHODS) {
  pkg <- .method_pkg[[m]]
  if (is.null(pkg)) stop("unknown method: ", m)
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("method '", m, "' requires the '", pkg, "' package, which is not installed.")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
message("methods: ", paste(METHODS, collapse = ", "))

# =============================================================================
# LOAD training (Xtr, ytr) + AACR (Xte), restrict to shared genes
# =============================================================================
cl      <- as.data.frame(readr::read_csv(clusters_file, show_col_types = FALSE, progress = FALSE))
lab_id  <- as.character(cl$PatientID)
lab_val <- paste0("Class_", as.integer(cl$Cluster))

tt  <- readr::read_csv(train_prop, show_col_types = FALSE, progress = FALSE)
tid <- as.character(tt[[1]])
Xtr <- as.matrix(tt[, -1, drop = FALSE]); storage.mode(Xtr) <- "double"
rownames(Xtr) <- tid; colnames(Xtr) <- trimws(colnames(Xtr))
if (length(intersect(colnames(Xtr), lab_id)) > length(intersect(rownames(Xtr), lab_id))) {
  message("transposing training matrix (PatientIDs were in columns)"); Xtr <- t(Xtr)
}
common_tr <- intersect(rownames(Xtr), lab_id)
stopifnot("no PatientID overlap train<->clusters" = length(common_tr) > 0)
Xtr <- Xtr[common_tr, , drop = FALSE]
ytr <- factor(lab_val[match(common_tr, lab_id)], levels = paste0("Class_", 1:6))
lv  <- levels(ytr)
stopifnot(nrow(Xtr) == length(ytr), !anyNA(ytr))
message(sprintf("training: %d patients x %d genes | class sizes: %s",
                nrow(Xtr), ncol(Xtr), paste(table(ytr), collapse = "/")))

tbl <- readr::read_csv(aacr_prop, show_col_types = FALSE, progress = FALSE)
ids <- as.character(tbl[[1]])
Xte <- as.matrix(tbl[, -1, drop = FALSE]); storage.mode(Xte) <- "double"
rownames(Xte) <- ids; colnames(Xte) <- trimws(colnames(Xte))

common_genes <- intersect(colnames(Xtr), colnames(Xte))
stopifnot(length(common_genes) >= 10)
Xtr <- Xtr[, common_genes, drop = FALSE]; Xte <- Xte[, common_genes, drop = FALSE]
message(sprintf("shared genes train<->AACR: %d | AACR patients: %d",
                length(common_genes), nrow(Xte)))

# =============================================================================
# PREPROCESSING fit/apply pair (rank->normal, then z-score on TRAIN stats)
# =============================================================================
prep_fit <- function(Xtr){
  qtr <- apply(Xtr, 2, function(col) qnorm((rank(col) - 0.5) / length(col)))
  mu  <- colMeans(qtr); sdv <- matrixStats::colSds(qtr); sdv[sdv == 0] <- 1
  list(mu = mu, sdv = sdv,
       ecdfs = lapply(seq_len(ncol(Xtr)), function(j) ecdf(Xtr[, j])),
       genes = colnames(Xtr), n = nrow(Xtr))
}
prep_apply <- function(pp, X){
  X <- X[, pp$genes, drop = FALSE]
  q <- sapply(seq_along(pp$genes), function(j){
    pr <- pmin(pmax(pp$ecdfs[[j]](X[, j]), 0.5/pp$n), 1 - 0.5/pp$n); qnorm(pr)
  })
  colnames(q) <- pp$genes; rownames(q) <- rownames(X)
  sweep(sweep(q, 2, pp$mu, "-"), 2, pp$sdv, "/")
}

# =============================================================================
# method -> {labels, posterior}
# =============================================================================
fit_method <- function(method, ztr, ylab, zte){
  if(method == "sda"){
    f  <- sda(ztr, ylab, verbose = FALSE); pr <- predict(f, zte, verbose = FALSE)
    list(lab = as.character(pr$class), post = pr$posterior[, lv, drop = FALSE])
  } else if(method == "pamr"){
    d <- list(x = t(ztr), y = ylab, geneid = colnames(ztr))
    invisible(capture.output({ f <- pamr.train(d); cvv <- pamr.cv(f, d) }))
    thr <- cvv$threshold[which.min(cvv$error)]
    list(lab = as.character(pamr.predict(f, t(zte), threshold = thr, type = "class")),
         post = pamr.predict(f, t(zte), threshold = thr, type = "posterior")[, lv, drop = FALSE])
  } else {
    cf  <- cv.glmnet(ztr, ylab, family = "multinomial", alpha = EN_ALPHA, nfolds = 5)
    list(lab = as.vector(predict(cf, zte, s = "lambda.min", type = "class")),
         post = drop(predict(cf, zte, s = "lambda.min", type = "response"))[, lv, drop = FALSE])
  }
}

# =============================================================================
# STEP A -- 5-fold CV on 8915  ->  balanced_accuracy per method  (ACTIVE HERE)
# =============================================================================
n <- nrow(Xtr); fold <- integer(n)
for(cl_lvl in lv){
  idx <- which(ytr == cl_lvl)
  fold[idx] <- sample(rep(1:NFOLDS, length.out = length(idx)))
}
oof <- matrix(NA_character_, n, length(METHODS), dimnames = list(rownames(Xtr), METHODS))
for(k in 1:NFOLDS){
  tr <- fold != k; te <- fold == k
  pp <- prep_fit(Xtr[tr, , drop = FALSE])
  ztr_k <- prep_apply(pp, Xtr[tr, , drop = FALSE]); zte_k <- prep_apply(pp, Xtr[te, , drop = FALSE])
  for(m in METHODS) oof[te, m] <- fit_method(m, ztr_k, ytr[tr], zte_k)$lab
  message(sprintf("  CV fold %d/%d done", k, NFOLDS))
}
bal_acc <- function(pred, truth) mean(sapply(lv, function(c) mean(pred[truth == c] == c)))
cv_bal  <- sapply(METHODS, function(m) bal_acc(oof[, m], as.character(ytr)))
cv_acc  <- sapply(METHODS, function(m) mean(oof[, m] == as.character(ytr)))
message("\n== 5-fold CV balanced accuracy (8915) =="); print(round(cv_bal, 4))

# =============================================================================
# STEP B -- fit prep ONCE on all 8915; observed AACR confidence + permutations
# =============================================================================
pp_full <- prep_fit(Xtr)
ztr <- prep_apply(pp_full, Xtr)      # 8915 x genes, computed ONCE (label-free)
zte <- prep_apply(pp_full, Xte)      # AACR  x genes, computed ONCE

# hyperparameters chosen ONCE on real labels, HELD FIXED across permutations
select_hyper <- function(method){
  if(method == "glmnet"){
    cf <- cv.glmnet(ztr, ytr, family = "multinomial", alpha = EN_ALPHA, nfolds = 5)
    list(lambda = cf$lambda.min)
  } else if(method == "pamr"){
    d <- list(x = t(ztr), y = ytr, geneid = colnames(ztr))
    invisible(capture.output({ f <- pamr.train(d); cvv <- pamr.cv(f, d) }))
    list(threshold = cvv$threshold[which.min(cvv$error)])
  } else list()
}

predict_post <- function(method, ylab, hyper){
  if(method == "sda"){
    f  <- sda(ztr, ylab, verbose = FALSE)
    po <- predict(f, zte, verbose = FALSE)$posterior[, lv, drop = FALSE]
  } else if(method == "pamr"){
    d <- list(x = t(ztr), y = ylab, geneid = colnames(ztr))
    invisible(capture.output(f <- pamr.train(d)))
    po <- pamr.predict(f, t(zte), threshold = hyper$threshold, type = "posterior")[, lv, drop = FALSE]
  } else {  # glmnet: FULL default path (warm starts) -> predict at fixed s = lambda.min
    f  <- glmnet(ztr, ylab, family = "multinomial", alpha = EN_ALPHA,
                 type.multinomial = "grouped", thresh = 1e-7, maxit = 5e5)
    po <- drop(predict(f, zte, s = hyper$lambda, type = "response"))
    if (length(dim(po)) == 3) po <- po[, , 1]
    po <- po[, lv, drop = FALSE]
  }
  list(post = po, lab = lv[max.col(po, ties.method = "first")], conf = apply(po, 1, max))
}

summary_rows <- list(); per_patient <- list()
for(method in METHODS){
  message(sprintf("\n--- %s: observed fit + %d-permutation significance on AACR ---",
                  method, N_PERM))
  hyper <- select_hyper(method)

  obs <- tryCatch(predict_post(method, ytr, hyper),
                  error = function(e){ message("  observed fit failed: ", conditionMessage(e)); NULL })
  if (is.null(obs)) next   # skip method rather than abort the whole run

  perm_fun <- function(b){
    yp <- ytr[sample.int(length(ytr))]               # shuffle labels; class sizes preserved
    tryCatch(predict_post(method, yp, hyper)$conf, error = function(e) rep(NA_real_, nrow(zte)))
  }
  nulls <- parallel::mclapply(seq_len(N_PERM), perm_fun, mc.cores = MC_CORES)
  ok_null <- vapply(nulls, function(z) is.numeric(z) && length(z) == nrow(zte) && !all(is.na(z)),
                    logical(1))
  nulls <- nulls[ok_null]; n_eff <- length(nulls)

  ge <- Reduce(`+`, lapply(nulls, function(cn) as.integer(cn >= obs$conf)))
  perm_p   <- (1 + ge) / (1 + n_eff)
  perm_fdr <- p.adjust(perm_p, method = "BH")

  summary_rows[[method]] <- data.frame(
    method              = method,
    balanced_accuracy   = round(cv_bal[[method]], 4),
    cv_accuracy         = round(cv_acc[[method]], 4),
    n_patients          = nrow(zte),
    n_perm_effective    = n_eff,
    n_significant       = sum(perm_p  < P_THRESHOLD),
    pct_significant     = round(100 * mean(perm_p  < P_THRESHOLD), 2),
    n_FDR_significant   = sum(perm_fdr < P_THRESHOLD),
    pct_FDR_significant = round(100 * mean(perm_fdr < P_THRESHOLD), 2),
    row.names = NULL)
  per_patient[[method]] <- data.frame(
    sample = rownames(zte), method = method,
    prediction = obs$lab, confidence = round(obs$conf, 4),
    perm_p = signif(perm_p, 4), perm_FDR = signif(perm_fdr, 4),
    row.names = NULL)
  message(sprintf("  %s: perm p<0.05 = %d (%.1f%%) | FDR<0.05 = %d (%.1f%%) | eff perms %d",
                  method, sum(perm_p < P_THRESHOLD), 100*mean(perm_p < P_THRESHOLD),
                  sum(perm_fdr < P_THRESHOLD), 100*mean(perm_fdr < P_THRESHOLD), n_eff))
}

if (length(summary_rows) == 0) stop("no method produced a result.")

supervised_summary <- dplyr::bind_rows(summary_rows) %>%
  dplyr::arrange(dplyr::desc(pct_FDR_significant))
per_patient_table  <- dplyr::bind_rows(per_patient)

message("\n===== PART 2 SUPERVISED SUMMARY =====")
print(as.data.frame(supervised_summary))

# balanced_accuracy stays a 0-1 FRACTION here (CMSCaller_NTP.R multiplied it by
# 100 right before writing). Supplementary_Figure_4AB.R rescales to percent when
# the column is <= 1, so either convention plots correctly.
readr::write_csv(supervised_summary,
                 file.path(out_dir, "PART2_supervised_summary.csv"))
readr::write_csv(per_patient_table,
                 file.path(out_dir, "PART2_supervised_AACR_per_patient.csv"))

message("\nwrote:")
message("  -> ", file.path(out_dir, "PART2_supervised_summary.csv"))
message("  -> ", file.path(out_dir, "PART2_supervised_AACR_per_patient.csv"))

