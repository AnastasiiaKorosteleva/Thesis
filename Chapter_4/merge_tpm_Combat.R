#!/usr/bin/env Rscript
# =============================================================================
# merge_tpm.R
# Merge Hanover + Canada TPM matrices into one combined RNA matrix for MultiNBS.
# Order: counts QC → outlier removal → TPM load → ComBat → MultiNBS input
# =============================================================================

library(sva)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(readxl)

# -----------------------------------------------------------------------------
# PARAMETERS
# -----------------------------------------------------------------------------
data_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/Data/"
base_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/code/MultiNBS/"

# Raw counts (for outlier QC only)
counts_hanover_path <- file.path(data_dir, "all.patients.raw.gene.countsHanover.Rds")
counts_canada_path  <- file.path(data_dir, "lcm.patients.raw.gene.counts.canada.Rds")

# TPM (for ComBat + MultiNBS input)
hanover_rds_path     <- file.path(data_dir, "all.patients.tpm.gene.Hanover.Rds")
canada_rds_path      <- file.path(data_dir, "lcm.patients.tpm.gene.canada.Rds")

binary_matrix_path   <- file.path(data_dir, "Combined_binary_matrix.csv")
id_map_path          <- file.path(data_dir, "IDs.xlsx")
id_map_rnaseq_col    <- "PatID_RNAseq"
id_map_order_col     <- "FMI_Order_ID"

hanover_tpm_out      <- file.path(data_dir, "step1_hanover_tpm_genes_x_samples.csv")
canada_tpm_out       <- file.path(data_dir, "step2_canada_tpm_genes_x_samples.csv")
hanover_unmapped_out <- file.path(data_dir, "step3_hanover_unmapped_ids.csv")
combined_genes_out   <- file.path(data_dir, "step4_combined_tpm_genes_x_samples.csv")
combined_rna_out     <- file.path(data_dir, "combined_RNA_TPM.csv")
pca_plot_out         <- file.path(data_dir, "QC_PCA_ComBat.pdf")

cat("Project root:", base_dir, "\n")
cat("Data dir:    ", data_dir, "\n\n")

# -----------------------------------------------------------------------------
# HELPER: coerce loaded RDS to numeric genes x samples matrix
# -----------------------------------------------------------------------------
coerce_to_genes_by_samples <- function(loaded_object, cohort_label) {
  cat("[", cohort_label, "] class:", paste(class(loaded_object), collapse = "/"), "\n")
  if (is.data.frame(loaded_object)) {
    row_names         <- rownames(loaded_object)
    rownames_default  <- is.null(row_names) ||
      all(row_names == as.character(seq_len(nrow(loaded_object))))
    first_col_is_char <- ncol(loaded_object) >= 1 && !is.numeric(loaded_object[[1]])
    if (rownames_default && first_col_is_char) {
      cat("[", cohort_label, "] using first column as gene names\n")
      gene_names <- as.character(loaded_object[[1]])
      loaded_object <- loaded_object[, -1, drop = FALSE]
      rownames(loaded_object) <- gene_names
    }
    mat <- as.matrix(loaded_object)
  } else {
    mat <- as.matrix(loaded_object)
  }
  storage.mode(mat) <- "double"
  mat
}

# =============================================================================
# STEP 0: Load RAW COUNTS and identify outliers
# =============================================================================
cat("STEP 0 - Load raw counts for QC / outlier identification\n")

counts_hanover <- readRDS(counts_hanover_path)
counts_hanover <- as.data.frame(counts_hanover)

counts_canada  <- readRDS(counts_canada_path)
counts_canada  <- as.data.frame(counts_canada)

# Fix Canada rownames (gene names stored in first column)
if (!is.numeric(counts_canada[[1]])) {
  rownames(counts_canada) <- counts_canada[[1]]
  counts_canada[[1]] <- NULL
  cat("  [Canada counts] gene names moved from column to rownames\n")
}

# Common genes
common_genes_counts <- intersect(rownames(counts_hanover), rownames(counts_canada))
cat("  Common genes (counts):", length(common_genes_counts), "\n")

counts_merged <- cbind(
  counts_hanover[common_genes_counts, , drop = FALSE],
  counts_canada[common_genes_counts,  , drop = FALSE]
)
cat("  Merged counts:", nrow(counts_merged), "genes x", ncol(counts_merged), "samples\n")

batch_counts <- c(rep("hanover", ncol(counts_hanover)),
                  rep("canada",  ncol(counts_canada)))

# ── Library size QC ───────────────────────────────────────────────────────────
lib_sizes <- colSums(counts_merged)
lib_sizes_df <- data.frame(
  sample   = names(lib_sizes),
  lib_size = lib_sizes,
  batch    = batch_counts
)

p_lib <- ggplot(lib_sizes_df, aes(x = reorder(sample, lib_size),
                                  y = lib_size / 1e6, fill = batch)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 20, color = "red", linetype = "dashed", linewidth = 0.8) +
  theme_bw() +
  theme(axis.text.x = element_blank()) +
  labs(title = "Library sizes per sample",
       x = "Samples (sorted)", y = "Library size (millions)",
       caption = "Red dashed = 20M")
print(p_lib)

# ── PCA on log2 counts BEFORE ComBat-seq (Round 1) ───────────────────────────
counts_log      <- log2(counts_merged + 1)
gene_vars_c     <- apply(counts_log, 1, var)
counts_log_filt <- counts_log[gene_vars_c > 0 & !is.na(gene_vars_c), ]

pca_c1    <- prcomp(t(counts_log_filt), scale. = TRUE)
pca_df_c1 <- data.frame(PC1 = pca_c1$x[,1], PC2 = pca_c1$x[,2], batch = batch_counts)

p_c1 <- ggplot(pca_df_c1, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) + theme_bw() +
  labs(title = "Counts - PCA BEFORE ComBat-seq (Round 1)")

# ── ComBat-seq Round 1 ────────────────────────────────────────────────────────
cat("  Running ComBat-seq Round 1 (all samples)...\n")
counts_corrected_r1     <- ComBat_seq(
  counts = as.matrix(counts_merged),
  batch  = batch_counts,
  group  = NULL
)
counts_corrected_log_r1 <- log2(counts_corrected_r1 + 1)

gene_vars_cr1       <- apply(counts_corrected_log_r1, 1, var)
counts_corr_filt_r1 <- counts_corrected_log_r1[gene_vars_cr1 > 0 & !is.na(gene_vars_cr1), ]

pca_cr1    <- prcomp(t(counts_corr_filt_r1), scale. = TRUE)
pca_df_cr1 <- data.frame(PC1 = pca_cr1$x[,1], PC2 = pca_cr1$x[,2], batch = batch_counts)

p_cr1 <- ggplot(pca_df_cr1, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) + theme_bw() +
  labs(title = "Counts - PCA AFTER ComBat-seq (Round 1)")

print(p_c1 + p_cr1)

# ── Identify outliers from counts PCA AFTER ComBat-seq ────────────────────────
pca_df_cr1_named            <- pca_df_cr1
pca_df_cr1_named$sample_id  <- rownames(pca_df_cr1)

cat("PC1 range:", round(range(pca_df_cr1$PC1), 1), "\n")
cat("PC2 range:", round(range(pca_df_cr1$PC2), 1), "\n")
cat("PC1 mean ± 2SD:", round(mean(pca_df_cr1$PC1), 1), "±",
    round(2 * sd(pca_df_cr1$PC1), 1), "\n")
cat("PC2 mean ± 2SD:", round(mean(pca_df_cr1$PC2), 1), "±",
    round(2 * sd(pca_df_cr1$PC2), 1), "\n")

# Thresholds based on visual inspection — adjust if needed
pc1_thresh_pos <-  150
pc1_thresh_neg <- -200
pc2_thresh_pos <-   75
pc2_thresh_neg <- -150

outliers_counts <- pca_df_cr1_named %>%
  filter(PC1 > pc1_thresh_pos | PC1 < pc1_thresh_neg |
           PC2 > pc2_thresh_pos | PC2 < pc2_thresh_neg)

remove_samples <- outliers_counts$sample_id

cat("\n  Outliers to remove:", length(remove_samples), "\n")
cat("  ", paste(remove_samples, collapse = ", "), "\n\n")

# ── PCA with outliers labeled ─────────────────────────────────────────────────
p_cr1_outliers <- ggplot(pca_df_cr1_named, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_point(data = outliers_counts,
             aes(PC1, PC2), color = "red", size = 3, shape = 1, stroke = 1.5) +
  geom_text(data = outliers_counts,
            aes(PC1, PC2, label = sample_id),
            color = "black", size = 2.5, vjust = -0.8, hjust = 0.5) +
  geom_hline(yintercept = c(pc2_thresh_neg, pc2_thresh_pos),
             linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_vline(xintercept = c(pc1_thresh_neg, pc1_thresh_pos),
             linetype = "dashed", color = "gray50", linewidth = 0.5) +
  theme_bw() +
  labs(title = "Counts AFTER ComBat-seq - outliers highlighted",
       subtitle = paste("Red circles =", length(remove_samples), "outliers to remove"))

print(p_cr1_outliers)

# ── ComBat-seq Round 2: clean data (outliers removed) ────────────────────────
keep_samples_counts  <- setdiff(colnames(counts_merged), remove_samples)
counts_merged_clean  <- counts_merged[, keep_samples_counts, drop = FALSE]
batch_counts_clean   <- batch_counts[colnames(counts_merged) %in% keep_samples_counts]

cat("  Running ComBat-seq Round 2 (outliers removed)...\n")
counts_corrected_r2     <- ComBat_seq(
  counts = as.matrix(counts_merged_clean),
  batch  = batch_counts_clean,
  group  = NULL
)
counts_corrected_log_r2 <- log2(counts_corrected_r2 + 1)

gene_vars_cr2       <- apply(counts_corrected_log_r2, 1, var)
counts_corr_filt_r2 <- counts_corrected_log_r2[gene_vars_cr2 > 0 & !is.na(gene_vars_cr2), ]

pca_cr2    <- prcomp(t(counts_corr_filt_r2), scale. = TRUE)
pca_df_cr2 <- data.frame(PC1 = pca_cr2$x[,1], PC2 = pca_cr2$x[,2],
                         batch = batch_counts_clean)

p_cr2 <- ggplot(pca_df_cr2, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) + theme_bw() +
  labs(title = "Counts AFTER ComBat-seq - outliers removed",
       subtitle = paste(length(keep_samples_counts), "samples remaining"))

print(p_cr1_outliers + p_cr2)

# =============================================================================
# STEP 1: Load Hanover TPM and remove outliers
# =============================================================================
cat("STEP 1 - Load Hanover TPM\n")
stopifnot(file.exists(hanover_rds_path))
hanover_raw <- readRDS(hanover_rds_path)
hanover_tpm <- coerce_to_genes_by_samples(hanover_raw, "Hanover")
hanover_tpm <- hanover_tpm[!duplicated(rownames(hanover_tpm)), , drop = FALSE]

hanover_outliers <- intersect(colnames(hanover_tpm), remove_samples)
hanover_tpm      <- hanover_tpm[, !colnames(hanover_tpm) %in% hanover_outliers, drop = FALSE]
cat("  Removed:", length(hanover_outliers), "outliers\n")
cat("  Hanover TPM after outlier removal:", nrow(hanover_tpm), "x", ncol(hanover_tpm), "\n")

write.csv(data.frame(Gene = rownames(hanover_tpm), hanover_tpm, check.names = FALSE),
          hanover_tpm_out, row.names = FALSE)
cat("  saved ->", hanover_tpm_out, "\n\n")

# =============================================================================
# STEP 2: Load Canada TPM and remove outliers
# =============================================================================
cat("STEP 2 - Load Canada TPM\n")
stopifnot(file.exists(canada_rds_path))
canada_raw <- readRDS(canada_rds_path)
canada_tpm <- coerce_to_genes_by_samples(canada_raw, "Canada")
canada_tpm <- canada_tpm[!duplicated(rownames(canada_tpm)), , drop = FALSE]

canada_outliers <- intersect(colnames(canada_tpm), remove_samples)
canada_tpm      <- canada_tpm[, !colnames(canada_tpm) %in% canada_outliers, drop = FALSE]
cat("  Removed:", length(canada_outliers), "outliers\n")
cat("  Canada TPM after outlier removal:", nrow(canada_tpm), "x", ncol(canada_tpm), "\n")

write.csv(data.frame(Gene = rownames(canada_tpm), canada_tpm, check.names = FALSE),
          canada_tpm_out, row.names = FALSE)
cat("  saved ->", canada_tpm_out, "\n\n")

# =============================================================================
# STEP 2b: ComBat batch correction on TPM (outliers already removed)
# =============================================================================
cat("STEP 2b - ComBat batch correction on TPM\n")

common_genes_tpm <- intersect(rownames(hanover_tpm), rownames(canada_tpm))
cat("  Common genes (TPM):", length(common_genes_tpm), "\n")

tpm_merged <- cbind(hanover_tpm[common_genes_tpm, , drop = FALSE],
                    canada_tpm[common_genes_tpm,  , drop = FALSE])
cat("  Merged TPM:", nrow(tpm_merged), "x", ncol(tpm_merged), "\n")

batch_tpm      <- c(rep("hanover", ncol(hanover_tpm)),
                    rep("canada",  ncol(canada_tpm)))
tpm_merged_log <- log2(tpm_merged + 1)

# ── PCA BEFORE ComBat ─────────────────────────────────────────────────────────
gene_vars_t <- apply(tpm_merged_log, 1, var)
pca_t1      <- prcomp(t(tpm_merged_log[gene_vars_t > 0 & !is.na(gene_vars_t), ]),
                      scale. = TRUE)
pca_df_t1   <- data.frame(PC1 = pca_t1$x[,1], PC2 = pca_t1$x[,2], batch = batch_tpm)

p_t1 <- ggplot(pca_df_t1, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) + theme_bw() +
  labs(title = "TPM - PCA BEFORE ComBat (outliers removed)")

# ── ComBat on log2(TPM+1) ─────────────────────────────────────────────────────
batch_vector      <- ifelse(batch_tpm == "hanover", 1, 2)
tpm_corrected_log <- ComBat(
  dat         = tpm_merged_log,
  batch       = batch_vector,
  mod         = NULL,
  par.prior   = TRUE,
  prior.plots = FALSE
)

# ── PCA AFTER ComBat ──────────────────────────────────────────────────────────
gene_vars_t2 <- apply(tpm_corrected_log, 1, var)
pca_t2       <- prcomp(t(tpm_corrected_log[gene_vars_t2 > 0 & !is.na(gene_vars_t2), ]),
                       scale. = TRUE)
pca_df_t2    <- data.frame(PC1 = pca_t2$x[,1], PC2 = pca_t2$x[,2], batch = batch_tpm)

p_t2 <- ggplot(pca_df_t2, aes(PC1, PC2, color = batch)) +
  geom_point(size = 2, alpha = 0.8) + theme_bw() +
  labs(title = "TPM - PCA AFTER ComBat (outliers removed)")

print(p_t1 + p_t2)

# ── Save all QC plots to PDF ───────────────────────────────────────────────────
#pdf(pca_plot_out, width = 12, height = 5)
#print(p_lib)
#print(p_c1 + p_cr1)
#print(p_cr1_outliers + p_cr2)
#print(p_t1 + p_t2)
#dev.off()
#cat("  All QC plots saved ->", pca_plot_out, "\n\n")

# ── Back-transform to TPM space ───────────────────────────────────────────────
tpm_corrected                    <- 2^tpm_corrected_log - 1
tpm_corrected[tpm_corrected < 0] <- 0

hanover_tpm <- tpm_corrected[, batch_tpm == "hanover", drop = FALSE]
canada_tpm  <- tpm_corrected[, batch_tpm == "canada",  drop = FALSE]
cat("  Hanover TPM corrected:", nrow(hanover_tpm), "x", ncol(hanover_tpm), "\n")
cat("  Canada TPM corrected: ", nrow(canada_tpm),  "x", ncol(canada_tpm),  "\n\n")

# =============================================================================
# STEP 3: Harmonize Hanover sample IDs (19094-... -> ORD-...)
# =============================================================================
cat("STEP 3 - Hanover ID mapping\n")
stopifnot(file.exists(id_map_path))
id_map <- as.data.frame(read_excel(id_map_path))
stopifnot(all(c(id_map_rnaseq_col, id_map_order_col) %in% colnames(id_map)))

id_map[[id_map_rnaseq_col]] <- trimws(as.character(id_map[[id_map_rnaseq_col]]))
id_map[[id_map_order_col]]  <- trimws(as.character(id_map[[id_map_order_col]]))

placeholder_rows <- grepl("no seq", id_map[[id_map_rnaseq_col]], ignore.case = TRUE) |
  is.na(id_map[[id_map_rnaseq_col]]) | id_map[[id_map_rnaseq_col]] == ""
blank_ord_rows   <- is.na(id_map[[id_map_order_col]]) | id_map[[id_map_order_col]] == ""

id_map_clean <- id_map[!placeholder_rows & !blank_ord_rows, , drop = FALSE]
id_map_clean <- id_map_clean[!duplicated(id_map_clean[[id_map_rnaseq_col]]), , drop = FALSE]
cat("  Usable mappings:", nrow(id_map_clean), "\n")

rnaseq_to_order    <- setNames(id_map_clean[[id_map_order_col]],
                               id_map_clean[[id_map_rnaseq_col]])
hanover_sample_ids <- trimws(colnames(hanover_tpm))
mapped_order_ids   <- rnaseq_to_order[hanover_sample_ids]
hanover_mapped_flag <- !is.na(mapped_order_ids)

cat("  Hanover samples:", length(hanover_sample_ids),
    "| mapped:", sum(hanover_mapped_flag),
    "| unmapped:", sum(!hanover_mapped_flag), "\n")

hanover_unmapped_ids <- hanover_sample_ids[!hanover_mapped_flag]
if (length(hanover_unmapped_ids) > 0) {
  write.csv(data.frame(PatID_RNAseq = hanover_unmapped_ids),
            hanover_unmapped_out, row.names = FALSE)
  cat("  unmapped saved ->", hanover_unmapped_out, "\n")
}

hanover_tpm <- hanover_tpm[, hanover_mapped_flag, drop = FALSE]
colnames(hanover_tpm) <- unname(mapped_order_ids[hanover_mapped_flag])
cat("  Hanover after mapping:", nrow(hanover_tpm), "x", ncol(hanover_tpm), "\n\n")

# =============================================================================
# STEP 4: Merge on common genes
# =============================================================================
common_genes <- intersect(rownames(hanover_tpm), rownames(canada_tpm))
cat("STEP 4 - common genes:", length(common_genes), "\n")
if (length(common_genes) == 0) stop("No common genes between cohorts.")

shared_samples <- intersect(colnames(hanover_tpm), colnames(canada_tpm))
if (length(shared_samples) > 0)
  cat("  WARNING: shared sample IDs:", paste(head(shared_samples, 10), collapse = ", "), "\n")

combined_tpm_genes_x_samples <- cbind(hanover_tpm[common_genes, , drop = FALSE],
                                      canada_tpm[common_genes,  , drop = FALSE])
cat("  Combined:", nrow(combined_tpm_genes_x_samples), "x",
    ncol(combined_tpm_genes_x_samples), "\n")

write.csv(data.frame(Gene = rownames(combined_tpm_genes_x_samples),
                     combined_tpm_genes_x_samples, check.names = FALSE),
          combined_genes_out, row.names = FALSE)
cat("  saved ->", combined_genes_out, "\n\n")

# =============================================================================
# STEP 5: Transpose to samples x genes → MultiNBS input
# NOTE: first column named "Pat_ID" to match calc_combined_matrix() expectation
# =============================================================================
combined_tpm_samples_x_genes <- t(combined_tpm_genes_x_samples)
combined_rna_df <- data.frame(
  Pat_ID = rownames(combined_tpm_samples_x_genes),
  combined_tpm_samples_x_genes,
  check.names = FALSE, stringsAsFactors = FALSE
)

write.csv(combined_rna_df, combined_rna_out, row.names = FALSE)
cat("STEP 5 - combined RNA (samples x genes):",
    nrow(combined_rna_df), "x", ncol(combined_rna_df), "\n")
cat("  saved ->", combined_rna_out, "\n\n")

# =============================================================================
# STEP 6: Cross-check against binary mutation matrix
# =============================================================================
if (file.exists(binary_matrix_path)) {
  binary_matrix       <- read.csv(binary_matrix_path, row.names = 1, check.names = FALSE)
  rna_sample_ids      <- combined_rna_df$Pat_ID
  mutation_sample_ids <- rownames(binary_matrix)
  overlapping_ids     <- intersect(rna_sample_ids, mutation_sample_ids)
  
  cat("STEP 6 - sample overlap with binary matrix\n")
  cat("  RNA:", length(rna_sample_ids),
      "| DNA:", length(mutation_sample_ids),
      "| overlap:", length(overlapping_ids), "\n")
  
  if (length(overlapping_ids) < min(length(rna_sample_ids), length(mutation_sample_ids))) {
    cat("  NOTE: IDs not fully matched\n")
    cat("  RNA-only:     ", paste(head(setdiff(rna_sample_ids, mutation_sample_ids), 5), collapse = ", "), "\n")
    cat("  mutation-only:", paste(head(setdiff(mutation_sample_ids, rna_sample_ids), 5), collapse = ", "), "\n")
  }
} else {
  cat("STEP 6 - skipped (binary matrix not found)\n")
}

cat("\nDone.\n")
