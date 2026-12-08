
################################################################################
# ROBUST WILCOXON RANK-SUM ANALYSIS
# Differentially propagated genes across NBS molecular subtypes
#
# - All genes from propagated scores
# - Cluster vs rest
# - Two-sided Wilcoxon rank-sum test
# - Tie-corrected z-statistic
# - AUC and Cliff's delta
# - BH correction separately within each cluster
# - Significance threshold: q < 0.05
#
# OUTPUT:
# robust_wilcoxon_all_genes_all_clusters.csv
################################################################################

library(readr)
library(dplyr)
library(tibble)

################################################################################
# 0. CONFIG
################################################################################

PROPAGATED_FILE <- paste0(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/",
  "Projects/Main/Stratification_paper_final/data/",
  "propagated_scores_alpha_0_5.csv.gz"
)

CLUSTER_FILE <- paste0(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/",
  "Projects/Main/Stratification_paper_final/data/",
  "cluster_assignments_alpha_0_5_K_6.csv"
)

OUT_DIR <- paste0(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/",
  "Projects/Main/Stratification_paper_final/code/Figure_2B"
)



Q_CUTOFF <- 0.05
MIN_GROUP_SIZE <- 3L

################################################################################
# 1. LOAD AND ALIGN DATA
################################################################################

propagated <- readr::read_csv(
  PROPAGATED_FILE,
  show_col_types = FALSE
) %>%
  dplyr::mutate(
    PatientID = trimws(as.character(PatientID))
  )

clusters_df <- readr::read_csv(
  CLUSTER_FILE,
  show_col_types = FALSE
) %>%
  dplyr::transmute(
    PatientID = trimws(as.character(PatientID)),
    Cluster = trimws(as.character(Cluster))
  )

## Check for duplicate patient IDs
stopifnot(!anyDuplicated(propagated$PatientID))
stopifnot(!anyDuplicated(clusters_df$PatientID))

## Find patients present in both datasets
common_ids <- intersect(
  propagated$PatientID,
  clusters_df$PatientID
)

if (length(common_ids) == 0) {
  stop("No matching patients between datasets.")
}

## Build patient x gene score matrix
scores <- propagated %>%
  dplyr::filter(PatientID %in% common_ids) %>%
  tibble::column_to_rownames("PatientID") %>%
  as.matrix()

storage.mode(scores) <- "double"

## Align cluster assignments to matrix rows
clusters_aligned <- clusters_df[
  match(rownames(scores), clusters_df$PatientID),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(scores),
    clusters_aligned$PatientID
  )
)

## Check for non-finite values
if (any(!is.finite(scores))) {
  stop("Propagated scores contain NA, NaN or Inf.")
}

################################################################################
# 2. IDENTIFY ALL GENES AND CLUSTERS
################################################################################



gene_ids <- colnames(scores)

if (anyDuplicated(gene_ids)) {
  stop("Duplicate gene names in propagated matrix.")
}

cluster_ids <- sort(unique(
  suppressWarnings(as.integer(clusters_aligned$Cluster))
))

if (anyNA(cluster_ids)) {
  cluster_ids <- sort(unique(clusters_aligned$Cluster))
}

cluster_sizes <- table(clusters_aligned$Cluster)

if (any(cluster_sizes < MIN_GROUP_SIZE)) {
  stop(
    "Cluster(s) smaller than MIN_GROUP_SIZE: ",
    paste(
      names(cluster_sizes)[cluster_sizes < MIN_GROUP_SIZE],
      collapse = ", "
    )
  )
}

message(
  "Input: ",
  nrow(scores), " patients, ",
  ncol(scores), " genes, ",
  length(cluster_ids), " clusters."
)

################################################################################
# 3. WILCOXON STATISTICS FOR ONE GENE
#
# x: propagated scores in the current cluster
# y: propagated scores in all other clusters
#
# U = Mann-Whitney statistic
#
# AUC = U / (n1 * n2)
#
# Cliff's delta = 2 * AUC - 1
#
# z = signed Wilcoxon normal approximation,
#     adjusted for ties and continuity.
#
# Higher scores in cluster:
#   z > 0, AUC > 0.5, Cliff's delta > 0
#
# Lower scores in cluster:
#   z < 0, AUC < 0.5, Cliff's delta < 0
################################################################################

wilcox_gene <- function(x, y) {
  
  n1 <- length(x)
  n2 <- length(y)
  N <- n1 + n2
  
  ## Two-sided Wilcoxon rank-sum test
  test <- suppressWarnings(
    stats::wilcox.test(
      x,
      y,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
  )
  
  ## Mann-Whitney U for first group
  U <- as.numeric(test$statistic)
  
  ## Effect sizes
  AUC <- U / (n1 * n2)
  
  cliffs_delta <- 2 * AUC - 1
  
  ## Tie correction
  values <- c(x, y)
  
  tie_counts <- rle(sort(values))$lengths
  
  tie_correction <- sum(
    tie_counts^3 - tie_counts
  )
  
  ## Tie-adjusted variance of U
  var_U <- (n1 * n2 / 12) * (
    (N + 1) -
      tie_correction / (N * (N - 1))
  )
  
  ## Expected U under null hypothesis
  expected_U <- n1 * n2 / 2
  
  if (is.finite(var_U) && var_U > 0) {
    
    difference <- U - expected_U
    
    ## Continuity correction towards null
    correction <- 0.5 * sign(difference)
    
    z <- (difference - correction) / sqrt(var_U)
    
  } else {
    
    ## All observations identical
    z <- 0
  }
  
  c(
    z = z,
    AUC = AUC,
    cliffs_delta = cliffs_delta,
    p_value = as.numeric(test$p.value)
  )
}

################################################################################
# 4. CLUSTER VS REST ANALYSIS
################################################################################

run_cluster <- function(cid) {
  
  message("Processing Cluster ", cid)
  
  ## Samples in current cluster
  in_cl <- clusters_aligned$Cluster == as.character(cid)
  
  n1 <- sum(in_cl)
  n2 <- sum(!in_cl)
  
  if (n1 < MIN_GROUP_SIZE || n2 < MIN_GROUP_SIZE) {
    stop(
      "Cluster ", cid,
      ": insufficient samples (",
      n1, " vs ", n2, ")."
    )
  }
  
  ## Split patient x gene matrix
  scores_cluster <- scores[
    in_cl, , drop = FALSE
  ]
  
  scores_rest <- scores[
    !in_cl, , drop = FALSE
  ]
  
  ## Wilcoxon test for EVERY gene
  stats_matrix <- vapply(
    seq_along(gene_ids),
    function(j) {
      
      wilcox_gene(
        scores_cluster[, j],
        scores_rest[, j]
      )
      
    },
    FUN.VALUE = c(
      z = 0,
      AUC = 0,
      cliffs_delta = 0,
      p_value = 0
    )
  )
  
  ## Mean propagated scores
  mean_cluster <- colMeans(scores_cluster)
  mean_rest <- colMeans(scores_rest)
  
  ## Extract Wilcoxon results
  z <- stats_matrix["z", ]
  AUC <- stats_matrix["AUC", ]
  cliffs_delta <- stats_matrix["cliffs_delta", ]
  p_value <- stats_matrix["p_value", ]
  
  ## Benjamini-Hochberg correction
  ## Applied separately to all genes within each cluster
  q_value <- stats::p.adjust(
    p_value,
    method = "BH"
  )
  
  ## Direction independent of significance
  direction <- dplyr::case_when(
    cliffs_delta > 0 ~ "enriched_in_cluster",
    cliffs_delta < 0 ~ "depleted_in_cluster",
    TRUE ~ "neutral"
  )
  
  ## Significance
  significant <- q_value < Q_CUTOFF
  
  ## Final result table
  result <- tibble::tibble(
    cluster = as.character(cid),
    gene = gene_ids,
    n_cluster = n1,
    n_rest = n2,
    mean_cluster = as.numeric(mean_cluster),
    mean_rest = as.numeric(mean_rest),
    z = as.numeric(z),
    AUC = as.numeric(AUC),
    cliffs_delta = as.numeric(cliffs_delta),
    p_value = as.numeric(p_value),
    q_value = as.numeric(q_value),
    direction = direction,
    significant = significant
  )
  
  ## Sort by adjusted significance, then effect size
  result <- result %>%
    dplyr::arrange(
      q_value,
      dplyr::desc(abs(z)),
      gene
    )
  
  message(
    "Cluster ", cid,
    ": ",
    sum(
      result$significant &
        result$direction == "enriched_in_cluster"
    ),
    " enriched; ",
    sum(
      result$significant &
        result$direction == "depleted_in_cluster"
    ),
    " depleted"
  )
  
  return(result)
}

################################################################################
# 5. RUN ANALYSIS FOR ALL CLUSTERS
################################################################################

all_cluster_results <- lapply(
  cluster_ids,
  run_cluster
)

names(all_cluster_results) <- as.character(cluster_ids)

## Combine into one dataframe
all_cluster_results_combined <- dplyr::bind_rows(
  all_cluster_results
)

################################################################################
# 6. EXPORT COMBINED TABLE
################################################################################

OUTPUT_FILE <- file.path(
  OUT_DIR,
  "robust_wilcoxon_all_genes_all_clusters.csv"
)

readr::write_csv(
  all_cluster_results_combined,
  OUTPUT_FILE
)

