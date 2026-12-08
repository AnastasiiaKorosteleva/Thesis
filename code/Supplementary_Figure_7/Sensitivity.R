# To evaluate the potential influence of heterogeneous panel coverage, 
# sensitivity analyses were performed using XX genes shared across the major 
# sequencing platforms and separately within XX [platform/cohort] datasets. 
# Concordance with the primary molecular classification was assessed using XX.



library(SNFtool)
library(ggplot2)

## ---------------------------------------------------------------- STEP 0 ---
## paths and knobs - every one overridable by an environment variable
.env     <- function(n, d) { v <- Sys.getenv(n); if (nzchar(v)) v else d }
.env_num <- function(n, d) { v <- Sys.getenv(n); if (nzchar(v)) as.numeric(v) else d }
.env_int <- function(n, d) as.integer(.env_num(n, d))
.msg     <- function(...) message(sprintf(...))

SCRIPT_DIR <- .env("SENS_DIR",
                   "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Supplementary_Figure_7")
PROP_DIR   <- .env("SENS_PROP_DIR", file.path(SCRIPT_DIR, "propagation_out"))
OUT_DIR    <- .env("SENS_OUT_DIR",  file.path(SCRIPT_DIR, "Sensitivity_out"))

PROP_FULL   <- file.path(PROP_DIR, "prop_Ideker_alpha_0_5.csv.gz")
PROP_SHARED <- file.path(PROP_DIR, "prop_Ideker_sharedpanel_alpha_0_5.csv.gz")
COHORT_MAP  <- file.path(PROP_DIR, "cohort_map.csv")
SHARED_GENES<- file.path(PROP_DIR, "shared_panel_genes.txt")

## published K = 6 labels - first existing path wins
CLUSTER_CANDIDATES <- c(
  .env("SENS_CLUSTERS", ""),
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/cluster_assignments_alpha_0_5_K_6.csv",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/Combined/8915/best_models/Combined/Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv",
  file.path(SCRIPT_DIR, "cluster_assignments_alpha_0_5_K_6.csv"))

K          <- .env_int("SENS_K",       6)
N_ITER     <- .env_int("SENS_N_ITER",  1000)
PROP_SUB   <- .env_num("SENS_PROP",    0.8)
SEED       <- .env_int("SENS_SEED",    1)
N_CORES    <- .env_int("SENS_CORES",   max(1, parallel::detectCores() - 2))
MIN_COHORT <- .env_int("SENS_MIN_COHORT_N", 30)
DPI        <- .env_int("SENS_DPI",     600)

## two IDs in the published cluster file lack the C_ prefix the rest of the
## project uses; same fix as Supplementary_Figure_1_BCD.R
PATID_FIXES <- c("D6R9UW" = "C_D6R9UW", "TKX8RH" = "C_TKX8RH")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- STEP 1 ---
## input check, fail early and loudly
need <- c(PROP_FULL, PROP_SHARED, COHORT_MAP)
if (any(!file.exists(need)))
  stop("missing input(s):\n  ", paste(need[!file.exists(need)], collapse = "\n  "),
       "\nRun run_propagation_sensitivity.ipynb first.")

CLUSTER_FILE <- CLUSTER_CANDIDATES[nzchar(CLUSTER_CANDIDATES) &
                                     file.exists(CLUSTER_CANDIDATES)][1]
if (is.na(CLUSTER_FILE))
  stop("published cluster assignments not found; set SENS_CLUSTERS to the path of ",
       "cluster_assignments_alpha_0_5_K_6.csv")
.msg("[input] published clusters: %s", CLUSTER_FILE)

HAVE_RSPECTRA <- requireNamespace("RSpectra", quietly = TRUE)
.msg("[setup] eigensolver: %s | cores: %d | iterations: %d",
     if (HAVE_RSPECTRA) "RSpectra partial (fast)" else "base eigen via SNFtool (SLOW at n>3000)",
     N_CORES, N_ITER)
if (!HAVE_RSPECTRA)
  warning("RSpectra is not installed. With ~8900 patients the full eigendecomposition ",
          "costs about 35 s per iteration, i.e. roughly 10 CPU-hours per run. ",
          "install.packages('RSpectra') cuts this by more than an order of magnitude.")

## ---------------------------------------------------------------- STEP 2 ---
## helpers

read_matrix <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, data.table = FALSE)
  } else {
    df <- utils::read.csv(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  }
  ids <- as.character(df[[1]])
  m <- as.matrix(df[, -1, drop = FALSE]); storage.mode(m) <- "double"
  rownames(m) <- ids
  m
}

cosine_similarity <- function(P) {
  nrm <- sqrt(rowSums(P^2)); zero <- nrm == 0; nrm[zero] <- 1
  Pn <- P / nrm
  S <- tcrossprod(Pn)
  S[zero, ] <- 0; S[, zero] <- 0
  diag(S) <- 1
  S[S < 0] <- 0
  S
}

## Spectral clustering, Ng-Jordan-Weiss, identical to SNFtool::spectralClustering
## (type = 3). SNFtool takes the K eigenvectors of NL = I - D^-1/2 W D^-1/2 with
## smallest |eigenvalue|; those are exactly the K leading eigenvectors of
## D^-1/2 W D^-1/2, so a partial solver returns the same subspace at a fraction
## of the cost. Discretisation is SNFtool's own, so the labels match.
spectral_cluster <- function(affinity, K) {
  if (!HAVE_RSPECTRA) return(SNFtool::spectralClustering(affinity, K))
  d <- rowSums(affinity); d[d == 0] <- .Machine$double.eps
  dis <- 1 / sqrt(d)
  Sn <- affinity * tcrossprod(dis)
  Sn <- (Sn + t(Sn)) / 2
  ev <- RSpectra::eigs_sym(Sn, k = K, which = "LA")
  U  <- ev$vectors
  U  <- U / sqrt(rowSums(U^2))
  as.integer(max.col(SNFtool:::.discretisation(U)$discrete))
}

## Consensus clustering. Workers return only (idx, labels); the two n x n
## accumulators are built once by the master as a pair of BLAS products, which is
## far cheaper than 1000 read-modify-writes of a 600 MB matrix.
consensus_cluster <- function(S, K, n_iter, prop_sub, seed, n_cores) {
  n   <- nrow(S)
  nss <- max(K + 1L, round(prop_sub * n))
  
  one <- function(it) {
    set.seed(seed + it)
    idx <- sort(sample.int(n, nss))
    lab <- tryCatch(spectral_cluster(S[idx, idx, drop = FALSE], K),
                    error = function(e) NULL)
    if (is.null(lab) || length(unique(lab)) < 2) return(NULL)
    list(idx = idx, lab = lab)
  }
  
  res <- if (n_cores > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(n_iter), one, mc.cores = n_cores,
                       mc.preschedule = TRUE)
  } else lapply(seq_len(n_iter), one)
  res <- Filter(Negate(is.null), res)
  if (!length(res)) stop("every consensus iteration failed")
  if (length(res) < n_iter)
    .msg("    %d of %d iterations returned a degenerate solution and were dropped",
         n_iter - length(res), n_iter)
  
  Z <- matrix(0, n, length(res))                    # sampled indicator
  C <- matrix(0, n, length(res) * K)                # cluster indicator
  for (t in seq_along(res)) {
    Z[res[[t]]$idx, t] <- 1
    C[cbind(res[[t]]$idx, (t - 1L) * K + res[[t]]$lab)] <- 1
  }
  I <- tcrossprod(Z)
  M <- tcrossprod(C)
  rm(Z, C); invisible(gc())
  
  Cons <- M / pmax(I, 1); Cons[I == 0] <- 0; diag(Cons) <- 1
  dimnames(Cons) <- dimnames(S)
  rm(M, I); invisible(gc())
  
  hc  <- hclust(as.dist(1 - Cons), method = "average")
  lab <- cutree(hc, k = K); names(lab) <- rownames(S)
  list(consensus = Cons, labels = lab, n_iter_used = length(res))
}

pac <- function(Cons, u1 = 0.1, u2 = 0.9) {
  v <- Cons[upper.tri(Cons)]; mean(v > u1 & v < u2)
}

cluster_consensus <- function(Cons, labels) {
  vapply(sort(unique(labels)), function(k) {
    i <- which(labels == k)
    if (length(i) < 2) return(NA_real_)
    sub <- Cons[i, i, drop = FALSE]; mean(sub[upper.tri(sub)])
  }, numeric(1))
}

adjusted_rand <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  si <- sum(choose(rowSums(tab), 2)); sj <- sum(choose(colSums(tab), 2))
  (sum(choose(tab, 2)) - si * sj / choose(n, 2)) / ((si + sj) / 2 - si * sj / choose(n, 2))
}

normalised_mi <- function(a, b) {
  tab <- table(a, b); p <- tab / sum(tab)
  pi_ <- rowSums(p); pj_ <- colSums(p); nz <- p > 0
  mi <- sum(p[nz] * log(p[nz] / outer(pi_, pj_)[nz]))
  ha <- -sum(pi_[pi_ > 0] * log(pi_[pi_ > 0])); hb <- -sum(pj_[pj_ > 0] * log(pj_[pj_ > 0]))
  if (ha + hb == 0) 1 else 2 * mi / (ha + hb)
}

cramers_v <- function(a, b) {
  tab <- table(a, b)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  as.numeric(sqrt(chi / (sum(tab) * (min(dim(tab)) - 1))))
}

## best one-to-one cluster matching (exact for K <= 7) and the share of patients
## that stay in their matched cluster
matched_agreement <- function(a, b) {
  tab <- table(a, b)
  perms <- function(v) if (length(v) == 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i)
      lapply(perms(v[-i]), function(p) c(v[i], p))))
  kk <- min(nrow(tab), ncol(tab))
  if (nrow(tab) <= 7 && ncol(tab) <= 7) {
    best <- max(vapply(perms(seq_len(ncol(tab))),
                       function(p) sum(tab[cbind(seq_len(kk), p[seq_len(kk)])]), numeric(1)))
  } else {
    tt <- tab; best <- 0
    while (all(dim(tt) > 0)) {
      ij <- which(tt == max(tt), arr.ind = TRUE)[1, ]
      best <- best + tt[ij[1], ij[2]]; tt <- tt[-ij[1], -ij[2], drop = FALSE]
    }
  }
  best / sum(tab)
}

## one sensitivity run: similarity -> consensus -> metrics -> concordance
run_setting <- function(tag, P, reference, gene_space, note = "") {
  t0 <- Sys.time()
  .msg("\n=== %s : %d patients x %d genes ===", tag, nrow(P), ncol(P))
  S    <- cosine_similarity(P)
  cons <- consensus_cluster(S, K, N_ITER, PROP_SUB, SEED, N_CORES)
  lab  <- cons$labels
  
  common <- intersect(names(reference), names(lab))
  if (length(common) < K + 1) stop(tag, ": only ", length(common),
                                   " patients shared with the published labels")
  a <- reference[common]; b <- lab[common]
  
  sil <- cluster::silhouette(lab, as.dist(1 - S))
  cc  <- cluster_consensus(cons$consensus, lab)
  sz  <- as.integer(table(lab))
  
  write.csv(data.frame(PatID = names(lab), cluster = as.integer(lab)),
            file.path(OUT_DIR, sprintf("labels_%s.csv", tag)), row.names = FALSE)
  write.csv(as.data.frame(table(published = a, sensitivity = b)),
            file.path(OUT_DIR, sprintf("confusion_%s.csv", tag)), row.names = FALSE)
  
  out <- data.frame(
    run = tag, gene_space = gene_space, note = note,
    n_patients = nrow(P), n_genes = ncol(P),
    n_compared = length(common),
    ARI = adjusted_rand(a, b), NMI = normalised_mi(a, b),
    cramers_V = cramers_v(a, b), matched_agreement = matched_agreement(a, b),
    PAC = pac(cons$consensus),
    silhouette = mean(sil[, "sil_width"]),
    consensus_stability = mean(cc, na.rm = TRUE),
    min_cluster_size = min(sz), max_cluster_size = max(sz),
    cluster_sizes = paste(sz, collapse = "/"),
    n_iter_used = cons$n_iter_used,
    stringsAsFactors = FALSE)
  .msg("    ARI %.3f | NMI %.3f | matched %.3f | PAC %.3f | sizes %s | %.1f min",
       out$ARI, out$NMI, out$matched_agreement, out$PAC, out$cluster_sizes,
       as.numeric(difftime(Sys.time(), t0, units = "mins")))
  rm(S, cons); invisible(gc())
  out
}

## ---------------------------------------------------------------- STEP 3 ---
## load
.msg("[load] propagated matrices")
P_full   <- read_matrix(PROP_FULL)
P_shared <- read_matrix(PROP_SHARED)
.msg("[load] full %d x %d | shared-panel %d x %d",
     nrow(P_full), ncol(P_full), nrow(P_shared), ncol(P_shared))

cl <- utils::read.csv(CLUSTER_FILE, stringsAsFactors = FALSE, check.names = FALSE)
id_col <- names(cl)[grep("^(patid|pat_id|patient|sample|id)$", tolower(names(cl)))[1]]
k_col  <- names(cl)[grep("^(cluster|class|group|assignment|label)", tolower(names(cl)))[1]]
if (is.na(id_col)) id_col <- names(cl)[1]
if (is.na(k_col))  k_col  <- names(cl)[2]
ids <- as.character(cl[[id_col]])
hit <- ids %in% names(PATID_FIXES)
if (any(hit)) { ids[hit] <- PATID_FIXES[ids[hit]]
.msg("[clusters] applied %d patient-ID fix(es)", sum(hit)) }
primary <- as.integer(as.factor(cl[[k_col]])); names(primary) <- ids
.msg("[clusters] %d published labels, columns '%s' / '%s', sizes: %s",
     length(primary), id_col, k_col, paste(as.integer(table(primary)), collapse = "/"))

cm <- utils::read.csv(COHORT_MAP, stringsAsFactors = FALSE)
cohort <- setNames(as.character(cm$Cohort), as.character(cm$PatID))
cohort <- cohort[!is.na(cohort) & nzchar(cohort)]
tab_c  <- sort(table(cohort[intersect(names(cohort), rownames(P_full))]), decreasing = TRUE)
.msg("[cohorts] %s", paste(sprintf("%s=%d", names(tab_c), as.integer(tab_c)), collapse = ", "))

n_shared_genes <- if (file.exists(SHARED_GENES)) length(readLines(SHARED_GENES)) else NA_integer_
.msg("[shared panel] %s genes   <-- XX_1", n_shared_genes)

overlap <- length(intersect(rownames(P_full), names(primary)))
.msg("[check] %d of %d propagated patients carry a published label",
     overlap, nrow(P_full))
if (overlap < 0.9 * nrow(P_full))
  warning("fewer than 90% of patients matched the published labels - check the ID convention")

## ---------------------------------------------------------------- STEP 4 ---
## control + shared panel
results <- run_setting("reference_full", P_full, primary,
                       gene_space = "all_511_features",
                       note = "control: unchanged input, measures pipeline reproducibility")

results <- rbind(results,
                 run_setting("shared_panel", P_shared, primary,
                             gene_space = sprintf("shared across major cohorts (%s genes)", n_shared_genes),
                             note = "features outside the shared set zeroed before propagation"))

## ---------------------------------------------------------------- STEP 5 ---
## per cohort
for (cn in names(tab_c)) {
  ids_c <- intersect(names(cohort)[cohort == cn], rownames(P_full))
  if (length(ids_c) < MIN_COHORT) {
    .msg("\n=== cohort_%s skipped: %d patients < SENS_MIN_COHORT_N = %d ===",
         cn, length(ids_c), MIN_COHORT); next
  }
  r <- tryCatch(
    run_setting(paste0("cohort_", cn), P_full[ids_c, , drop = FALSE], primary,
                gene_space = "all_511_features",
                note = sprintf("patients of cohort %s only", cn)),
    error = function(e) { message("    failed: ", conditionMessage(e)); NULL })
  if (!is.null(r)) results <- rbind(results, r)
}

## ---------------------------------------------------------------- STEP 6 ---
results$K <- K; results$n_iter <- N_ITER; results$subsample <- PROP_SUB
results$n_shared_genes <- n_shared_genes
out_csv <- file.path(OUT_DIR, "Sensitivity_summary.csv")
write.csv(results, out_csv, row.names = FALSE)
cat("\n")
print(results[, c("run", "n_patients", "n_genes", "n_compared", "ARI", "NMI",
                  "cramers_V", "matched_agreement", "PAC", "silhouette",
                  "min_cluster_size", "cluster_sizes")], row.names = FALSE)
.msg("\n[out] %s", out_csv)
.msg("[sentence] XX_1 = %s shared genes; XX_2 = %d cohort datasets; ",
     n_shared_genes, sum(grepl("^cohort_", results$run)))
.msg("[sentence] XX_3 = adjusted Rand index, normalised mutual information, ")
.msg("           Cramer's V and matched-label agreement")
ref <- results$ARI[results$run == "reference_full"]
.msg("[read me] control ARI = %.3f - judge every other row against this, not against 1.0", ref)

## ---------------------------------------------------------------- STEP 7 ---
## figure
lvl <- results$run
pd <- do.call(rbind, lapply(c("ARI", "NMI", "matched_agreement"), function(m)
  data.frame(run = results$run, metric = m, value = results[[m]],
             stringsAsFactors = FALSE)))
pd$run    <- factor(pd$run, levels = rev(lvl))
pd$metric <- factor(pd$metric, levels = c("ARI", "NMI", "matched_agreement"),
                    labels = c("Adjusted Rand index", "Normalised mutual information",
                               "Matched-label agreement"))
pd$is_ref <- pd$run == "reference_full"

p <- ggplot(pd, aes(x = value, y = run, fill = is_ref)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", value)), hjust = -0.15, size = 3.1) +
  geom_vline(data = data.frame(metric = unique(pd$metric),
                               xi = rep(ref, length(unique(pd$metric)))),
             aes(xintercept = xi), linetype = "dashed",
             colour = "grey35", linewidth = 0.4) +
  facet_wrap(~ metric, nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "#808080", `FALSE` = "#4472C4")) +
  scale_x_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Concordance with the published classification", y = NULL,
       title = sprintf("Panel-coverage and cohort sensitivity (K = %d, %d consensus iterations)",
                       K, N_ITER),
       subtitle = sprintf("grey bar = unchanged-input control; dashed line = its value (%.2f)", ref)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        plot.subtitle = element_text(size = 9, colour = "grey30"))

stem <- "Supplementary_Figure_7_sensitivity"
h <- 1.5 + 0.40 * nrow(results)
ggsave(file.path(OUT_DIR, paste0(stem, ".png")), p, width = 10.5, height = h, dpi = DPI)
ok <- tryCatch({
  grDevices::cairo_ps(file.path(OUT_DIR, paste0(stem, ".eps")),
                      width = 10.5, height = h, fallback_resolution = DPI)
  print(p); grDevices::dev.off(); TRUE
}, error = function(e) { message("[fig] EPS skipped: ", conditionMessage(e)); FALSE })
.msg("[fig] %s.png%s", stem, if (ok) " + .eps" else "")
.msg("DONE. Everything in %s", OUT_DIR)
