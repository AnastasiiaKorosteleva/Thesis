# Network performance was compared using the proportion of ambiguous clustering (PAC) and silhouette width. 
# The MutationProjector network demonstrated XX and was selected for the primary analysis (Supplementary Figure X). 




suppressPackageStartupMessages({
  library(SNFtool)
  library(ggplot2)
})

## ---------------------------------------------------------------- STEP 0 ---
.env     <- function(n, d) { v <- Sys.getenv(n); if (nzchar(v)) v else d }
.env_num <- function(n, d) { v <- Sys.getenv(n); if (nzchar(v)) as.numeric(v) else d }
.env_int <- function(n, d) as.integer(.env_num(n, d))
.msg     <- function(...) message(sprintf(...))

SCRIPT_DIR <- .env("NET_DIR",
                   "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Supplementary_Figure_7")
PROP_DIR <- .env("NET_PROP_DIR", file.path(SCRIPT_DIR, "propagation_out"))
OUT_DIR  <- .env("NET_OUT_DIR",  file.path(SCRIPT_DIR, "Network_choose_out"))

## display label -> (propagated file, tag used in harmonisation.csv)
NETWORKS <- list(
  "MutationProjector" = c(file = "prop_Ideker_alpha_0_5.csv.gz",            tag = "Ideker"),
  "OmniPath"          = c(file = "prop_OmniPath_V3_alpha_0_5.csv.gz",       tag = "OmniPath_V3"),
  "Cancer Subnetwork" = c(file = "prop_CancerSubnetwork_alpha_0_5.csv.gz",  tag = "CancerSubnetwork"),
  "Human interactome" = c(file = "prop_Human_Interactome_alpha_0_5.csv.gz", tag = "Human_Interactome"))

PRIMARY_NET <- .env("NET_PRIMARY", "MutationProjector")
HARMON_FILE <- file.path(PROP_DIR, "harmonisation.csv")

CLUSTER_CANDIDATES <- c(
  .env("NET_CLUSTERS", ""),
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/cluster_assignments_alpha_0_5_K_6.csv",
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/Combined/8915/best_models/Combined/Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv",
  file.path(SCRIPT_DIR, "cluster_assignments_alpha_0_5_K_6.csv"))

K        <- .env_int("NET_K",      6)
## set NET_K_RANGE="2,3,4,5,6,7,8" to compare the networks across K instead of at K only
K_RANGE  <- as.integer(strsplit(.env("NET_K_RANGE", as.character(K)), ",")[[1]])
N_ITER   <- .env_int("NET_N_ITER", 1000)
PROP_SUB <- .env_num("NET_PROP",   0.8)
SEED     <- .env_int("NET_SEED",   1)
MEM_GB   <- .env_num("NET_MEM_GB", 32)      # memory budget used to cap the core count
N_CORES  <- .env_int("NET_CORES",  max(1, parallel::detectCores() - 2))
DPI      <- .env_int("NET_DPI",    600)

PATID_FIXES <- c("D6R9UW" = "C_D6R9UW", "TKX8RH" = "C_TKX8RH")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- STEP 1 ---
prop_paths <- vapply(NETWORKS, function(x) file.path(PROP_DIR, x[["file"]]), "")
if (any(!file.exists(prop_paths)))
  stop("missing propagated matrix/matrices:\n  ",
       paste(prop_paths[!file.exists(prop_paths)], collapse = "\n  "),
       "\nRun run_propagation_sensitivity.ipynb first.")

CLUSTER_FILE <- CLUSTER_CANDIDATES[nzchar(CLUSTER_CANDIDATES) &
                                     file.exists(CLUSTER_CANDIDATES)][1]
HAVE_CLUSTERS <- !is.na(CLUSTER_FILE)
if (!HAVE_CLUSTERS)
  .msg("[input] published cluster file not found - concordance columns will be NA")

HAVE_RSPECTRA <- requireNamespace("RSpectra", quietly = TRUE)
if (!HAVE_RSPECTRA)
  warning("RSpectra is not installed; the full eigendecomposition is ~30x slower. ",
          "install.packages('RSpectra')")
.msg("[setup] eigensolver: %s | iterations: %d | K: %s",
     if (HAVE_RSPECTRA) "RSpectra partial" else "base eigen via SNFtool",
     N_ITER, paste(K_RANGE, collapse = ","))

## ---------------------------------------------------------------- STEP 2 ---
## helpers (same machinery as Sensitivity.R; kept inline so each script stands alone)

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
  diag(S) <- 1; S[S < 0] <- 0
  S
}

## Ng-Jordan-Weiss, identical to SNFtool::spectralClustering(type = 3): the K
## eigenvectors of I - D^-1/2 W D^-1/2 with smallest |eigenvalue| are the K
## leading eigenvectors of D^-1/2 W D^-1/2, so a partial solver returns the same
## subspace. Verified to give identical labels. No explicit symmetrisation: the
## scaling is exactly symmetric already, and eigs_sym reads one triangle.
spectral_cluster <- function(affinity, K) {
  if (!HAVE_RSPECTRA) return(SNFtool::spectralClustering(affinity, K))
  d <- rowSums(affinity); d[d == 0] <- .Machine$double.eps
  dis <- 1 / sqrt(d)
  G  <- tcrossprod(dis)
  Sn <- affinity * G
  rm(G)
  U <- RSpectra::eigs_sym(Sn, k = K, which = "LA")$vectors
  rm(Sn)
  U <- U / sqrt(rowSums(U^2))
  as.integer(max.col(SNFtool:::.discretisation(U)$discrete))
}

## cap the worker count so the subsampled similarity matrices fit the budget:
## each worker holds the submatrix plus one scaled copy plus one transient
cap_cores <- function(n_sub, n_cores, budget_gb) {
  per_worker_gb <- 3 * (n_sub^2) * 8 / 1024^3
  cap <- max(1L, floor(budget_gb / per_worker_gb))
  if (cap < n_cores)
    .msg("    cores reduced %d -> %d (%.1f GB per worker at n=%d, budget %.0f GB)",
         n_cores, cap, per_worker_gb, n_sub, budget_gb)
  min(n_cores, cap)
}

consensus_cluster <- function(S, K, n_iter, prop_sub, seed, n_cores) {
  n   <- nrow(S)
  nss <- max(K + 1L, round(prop_sub * n))
  nc  <- cap_cores(nss, n_cores, MEM_GB)
  
  one <- function(it) {
    set.seed(seed + it)
    idx <- sort(sample.int(n, nss))
    lab <- tryCatch(spectral_cluster(S[idx, idx, drop = FALSE], K),
                    error = function(e) NULL)
    if (is.null(lab) || length(unique(lab)) < 2) return(NULL)
    list(idx = idx, lab = lab)
  }
  res <- if (nc > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(n_iter), one, mc.cores = nc, mc.preschedule = TRUE)
  } else lapply(seq_len(n_iter), one)
  res <- Filter(Negate(is.null), res)
  if (!length(res)) stop("every consensus iteration failed")
  if (length(res) < n_iter)
    .msg("    %d of %d iterations were degenerate and dropped", n_iter - length(res), n_iter)
  
  Z <- matrix(0, n, length(res))
  C <- matrix(0, n, length(res) * K)
  for (t in seq_along(res)) {
    Z[res[[t]]$idx, t] <- 1
    C[cbind(res[[t]]$idx, (t - 1L) * K + res[[t]]$lab)] <- 1
  }
  I <- tcrossprod(Z); M <- tcrossprod(C); rm(Z, C); invisible(gc())
  Cons <- M / pmax(I, 1); Cons[I == 0] <- 0; diag(Cons) <- 1
  dimnames(Cons) <- dimnames(S); rm(M, I); invisible(gc())
  
  hc  <- hclust(as.dist(1 - Cons), method = "average")
  lab <- cutree(hc, k = K); names(lab) <- rownames(S)
  list(consensus = Cons, labels = lab, n_iter_used = length(res))
}

pac <- function(Cons, u1 = 0.1, u2 = 0.9) {
  v <- Cons[upper.tri(Cons)]; mean(v > u1 & v < u2)
}
cluster_consensus <- function(Cons, labels) {
  vapply(sort(unique(labels)), function(k) {
    i <- which(labels == k); if (length(i) < 2) return(NA_real_)
    sub <- Cons[i, i, drop = FALSE]; mean(sub[upper.tri(sub)])
  }, numeric(1))
}
adjusted_rand <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  si <- sum(choose(rowSums(tab), 2)); sj <- sum(choose(colSums(tab), 2))
  (sum(choose(tab, 2)) - si*sj/choose(n,2)) / ((si+sj)/2 - si*sj/choose(n,2))
}
normalised_mi <- function(a, b) {
  tab <- table(a, b); p <- tab/sum(tab)
  pi_ <- rowSums(p); pj_ <- colSums(p); nz <- p > 0
  mi <- sum(p[nz]*log(p[nz]/outer(pi_, pj_)[nz]))
  ha <- -sum(pi_[pi_>0]*log(pi_[pi_>0])); hb <- -sum(pj_[pj_>0]*log(pj_[pj_>0]))
  if (ha+hb == 0) 1 else 2*mi/(ha+hb)
}
matched_agreement <- function(a, b) {
  tab <- table(a, b)
  perms <- function(v) if (length(v) == 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i)
      lapply(perms(v[-i]), function(p) c(v[i], p))))
  kk <- min(nrow(tab), ncol(tab))
  if (nrow(tab) <= 7 && ncol(tab) <= 7) {
    max(vapply(perms(seq_len(ncol(tab))),
               function(p) sum(tab[cbind(seq_len(kk), p[seq_len(kk)])]), numeric(1))) / sum(tab)
  } else {
    tt <- tab; best <- 0
    while (all(dim(tt) > 0)) {
      ij <- which(tt == max(tt), arr.ind = TRUE)[1, ]
      best <- best + tt[ij[1], ij[2]]; tt <- tt[-ij[1], -ij[2], drop = FALSE]
    }
    best / sum(tab)
  }
}

## ---------------------------------------------------------------- STEP 3 ---
## published labels
primary <- NULL
if (HAVE_CLUSTERS) {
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
  .msg("[clusters] %d published labels from %s", length(primary), CLUSTER_FILE)
}

## harmonisation numbers from the notebook
harmon <- if (file.exists(HARMON_FILE))
  utils::read.csv(HARMON_FILE, stringsAsFactors = FALSE) else NULL
if (is.null(harmon))
  .msg("[input] harmonisation.csv not found - the gene-space columns will be NA")

## ---------------------------------------------------------------- STEP 4 ---
metrics <- NULL
burden  <- NULL

for (nm in names(NETWORKS)) {
  path <- file.path(PROP_DIR, NETWORKS[[nm]][["file"]])
  tag  <- NETWORKS[[nm]][["tag"]]
  .msg("\n%s\n=== %s  (%s) ===", strrep("=", 70), nm, basename(path))
  P <- read_matrix(path)
  .msg("    %d patients x %d genes", nrow(P), ncol(P))
  
  ## Alteration burden straight from the propagated matrix. pyNBS normalises the
  ## adjacency as D^-1 A (symmetric_norm = FALSE), which is row-stochastic, so
  ## (I - alpha*N)^-1 has row sums 1/(1-alpha) and each patient's propagated
  ## scores sum EXACTLY to their number of altered genes in the retained space.
  ## The integrality check below is therefore also a check that the propagation
  ## used the expected normalisation.
  rs  <- rowSums(P)
  dev <- max(abs(rs - round(rs)))
  if (dev > 1e-6) {
    warning(nm, ": propagated row sums are not integers (max deviation ",
            signif(dev, 3), "). The alteration burden cannot be recovered this way - ",
            "the propagation was probably run with symmetric_norm = TRUE.")
    med <- NA_real_; q <- c(NA_real_, NA_real_)
  } else {
    alt <- round(rs); med <- median(alt); q <- quantile(alt, c(.25, .75))
    .msg("    alteration burden: median %g altered genes (IQR %g-%g)", med, q[1], q[2])
  }
  burden <- rbind(burden, data.frame(network = nm, median_altered = med,
                                     IQR_low = q[1], IQR_high = q[2],
                                     n_patients_zero = sum(round(rs) == 0),
                                     stringsAsFactors = FALSE))
  
  S <- cosine_similarity(P)
  for (k in K_RANGE) {
    t0 <- Sys.time()
    .msg("  -- K = %d", k)
    cons <- consensus_cluster(S, k, N_ITER, PROP_SUB, SEED, N_CORES)
    lab  <- cons$labels
    sil  <- cluster::silhouette(lab, as.dist(1 - S))
    cc   <- cluster_consensus(cons$consensus, lab)
    sz   <- as.integer(table(lab))
    
    row <- data.frame(
      network = nm, tag = tag, K = k,
      n_patients = nrow(P), n_genes = ncol(P),
      PAC = pac(cons$consensus),
      silhouette = mean(sil[, "sil_width"]),
      consensus_stability = mean(cc, na.rm = TRUE),
      min_cluster_consensus = min(cc, na.rm = TRUE),
      min_cluster_size = min(sz), max_cluster_size = max(sz),
      cluster_sizes = paste(sz, collapse = "/"),
      n_iter_used = cons$n_iter_used,
      stringsAsFactors = FALSE)
    
    if (!is.null(primary)) {
      common <- intersect(names(primary), names(lab))
      row$ARI <- adjusted_rand(primary[common], lab[common])
      row$NMI <- normalised_mi(primary[common], lab[common])
      row$matched_agreement <- matched_agreement(primary[common], lab[common])
      row$n_compared <- length(common)
    } else {
      row$ARI <- NA; row$NMI <- NA; row$matched_agreement <- NA; row$n_compared <- NA
    }
    
    metrics <- rbind(metrics, row)
    write.csv(data.frame(PatID = names(lab), cluster = as.integer(lab)),
              file.path(OUT_DIR, sprintf("labels_%s_K%d.csv", tag, k)), row.names = FALSE)
    .msg("     PAC %.4f | silhouette %.4f | stability %.3f | sizes %s | %.1f min",
         row$PAC, row$silhouette, row$consensus_stability, row$cluster_sizes,
         as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
  rm(P, S); invisible(gc())
}

## ---------------------------------------------------------------- STEP 5 ---
## merge the notebook's harmonisation counts and write the tables
if (!is.null(harmon)) {
  keep <- intersect(c("tag", "n_features", "n_in_network", "n_isolated",
                      "isolated_genes", "n_retained", "n_edges"), names(harmon))
  metrics <- merge(metrics, unique(harmon[, keep, drop = FALSE]),
                   by = "tag", all.x = TRUE, sort = FALSE)
}
metrics <- merge(metrics, burden, by = "network", all.x = TRUE, sort = FALSE)
metrics <- metrics[order(match(metrics$network, names(NETWORKS)), metrics$K), ]

out_csv <- file.path(OUT_DIR, "network_comparison_metrics.csv")
write.csv(metrics, out_csv, row.names = FALSE)
cat("\n")
show_cols <- intersect(c("network", "K", "n_in_network", "n_isolated", "n_retained",
                         "n_edges", "PAC", "silhouette", "consensus_stability",
                         "min_cluster_size", "cluster_sizes", "ARI"), names(metrics))
print(metrics[, show_cols], row.names = FALSE)
.msg("\n[out] %s", out_csv)

## ---------------------------------------------------------------- STEP 6 ---
## the two methods sentences, with every number taken from the objects above
sel <- metrics[metrics$K == K, ]
pn  <- sel[sel$network == PRIMARY_NET, ]
if (!nrow(pn)) stop("primary network '", PRIMARY_NET, "' not among the runs")

best_pac <- sel$network[which.min(sel$PAC)]
best_sil <- sel$network[which.max(sel$silhouette)]
rank_pac <- as.integer(rank(sel$PAC,         ties.method = "min")[sel$network == PRIMARY_NET])
rank_sil <- as.integer(rank(-sel$silhouette, ties.method = "min")[sel$network == PRIMARY_NET])
tie_pac  <- sum(sel$PAC        == pn$PAC[1])        > 1
tie_sil  <- sum(sel$silhouette == pn$silhouette[1]) > 1

ordinal <- function(i) {
  sfx <- if (i %% 100 %in% 11:13) "th" else
    switch(as.character(i %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
  paste0(i, sfx)
}
rank_word <- function(r, tied, superlative) {
  if (r == 1L) paste0(if (tied) "tied " else "", superlative)
  else paste(ordinal(r), superlative)
}

iso <- if (!is.null(pn$isolated_genes) && !is.na(pn$isolated_genes[1]) &&
           nzchar(pn$isolated_genes[1]))
  gsub(";", " and ", pn$isolated_genes[1]) else "none"

s1 <- sprintf(paste0("Of the %s genomic features in the combined dataset, %s were ",
                     "represented in the %s network. Following removal of the isolated ",
                     "node(s) %s, %s genes were retained for the primary network analysis. ",
                     "Tumours harboured a median of %s altered genes (IQR, %s-%s)."),
              pn$n_features[1], pn$n_in_network[1], PRIMARY_NET, iso, pn$n_retained[1],
              pn$median_altered[1], pn$IQR_low[1], pn$IQR_high[1])

s2 <- sprintf(paste0("Network performance was compared using the proportion of ambiguous ",
                     "clustering (PAC) and silhouette width. The %s network demonstrated ",
                     "the %s PAC (%.3f) and the %s mean silhouette width (%.3f) of the %d ",
                     "networks evaluated at K = %d, and was selected for the primary analysis."),
              PRIMARY_NET,
              rank_word(rank_pac, tie_pac, "lowest"), pn$PAC[1],
              rank_word(rank_sil, tie_sil, "highest"), pn$silhouette[1],
              nrow(sel), K)

note <- if (rank_pac == 1L && rank_sil == 1L && !tie_pac && !tie_sil) "" else sprintf(
  paste0("\nCAUTION: %s is not the sole best on both metrics (PAC rank %d%s, silhouette rank %d%s; ",
         "lowest PAC: %s; highest silhouette: %s). Do not write 'demonstrated the best ",
         "performance' - state both ranks, or justify the choice on the metric that ",
         "actually favours it."),
  PRIMARY_NET, rank_pac, if (tie_pac) " tied" else "", rank_sil,
  if (tie_sil) " tied" else "", best_pac, best_sil)

txt <- paste0(s1, "\n\n", s2, note, "\n")
writeLines(txt, file.path(OUT_DIR, "methods_sentences.txt"))
cat("\n--------------------------- METHODS TEXT ---------------------------\n")
cat(txt)
cat("--------------------------------------------------------------------\n")

## ---------------------------------------------------------------- STEP 7 ---
pd <- rbind(
  data.frame(network = metrics$network, K = metrics$K,
             metric = "PAC (lower is better)", value = metrics$PAC),
  data.frame(network = metrics$network, K = metrics$K,
             metric = "Mean silhouette width (higher is better)", value = metrics$silhouette))
pd$network <- factor(pd$network, levels = names(NETWORKS))
pd$metric  <- factor(pd$metric, levels = c("PAC (lower is better)",
                                           "Mean silhouette width (higher is better)"))
pd$is_primary <- pd$network == PRIMARY_NET

p <- if (length(K_RANGE) > 1) {
  ggplot(pd, aes(K, value, colour = network, group = network)) +
    geom_line(aes(linewidth = is_primary)) + geom_point(size = 2) +
    scale_linewidth_manual(values = c(`TRUE` = 1.4, `FALSE` = 0.6), guide = "none") +
    scale_x_continuous(breaks = K_RANGE) +
    facet_wrap(~ metric, scales = "free_y") +
    labs(x = "Number of clusters (K)", y = NULL, colour = "Network")
} else {
  ggplot(pd, aes(network, value, fill = is_primary)) +
    geom_col(width = 0.65, show.legend = FALSE) +
    geom_text(aes(label = formatC(value, format = "g", digits = 3)),
              vjust = -0.45, size = 3.2) +
    facet_wrap(~ metric, scales = "free_y") +
    scale_fill_manual(values = c(`TRUE` = "#B30000", `FALSE` = "#4472C4")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(x = NULL, y = NULL)
}
p <- p +
  labs(title = sprintf("Interaction-network comparison (alpha = 0.5, K = %d, %d consensus iterations)",
                       K, N_ITER),
       subtitle = sprintf("%s = network selected for the primary analysis (%s)",
                          if (length(K_RANGE) > 1) "bold line" else "red bar", PRIMARY_NET)) +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        plot.subtitle = element_text(size = 9, colour = "grey30"),
        axis.text.x = element_text(angle = if (length(K_RANGE) > 1) 0 else 18,
                                   hjust = if (length(K_RANGE) > 1) 0.5 else 1))

stem <- "Supplementary_Figure_7_network_comparison"
ggsave(file.path(OUT_DIR, paste0(stem, ".png")), p, width = 10, height = 4.8, dpi = DPI)
ok <- tryCatch({
  grDevices::cairo_ps(file.path(OUT_DIR, paste0(stem, ".eps")),
                      width = 10, height = 4.8, fallback_resolution = DPI)
  print(p); grDevices::dev.off(); TRUE
}, error = function(e) { message("[fig] EPS skipped: ", conditionMessage(e)); FALSE })
.msg("[fig] %s.png%s", stem, if (ok) " + .eps" else "")
.msg("DONE. Everything in %s", OUT_DIR)
