panel_one_raw_data_prop <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_one_raw_data_prop.rds")
colnames(panel_one_raw_data_prop)






library(readxl)
Clinical_and_FMI_Data_Ireland_JR_finished <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")
Clinical_and_FMI_Data_Ireland_JR_finished$`PatID (RNAseq)`



Clinical_and_FMI_Data_Ireland_JR_finished$mIHC_Slide_ID

panel_two_raw_data_prop <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_raw_data_prop.rds")
colnames(panel_two_raw_data_prop)


panel_two_raw_data_prop$PatID

library(readr)
iCCA_sbiNBS_Ideker_full_GRN1000_HC_BETA_0_80_CL_5_cluster_assignments <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results/sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct/iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv")


######################################################################################################



suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- configuration ----------------------------------------------------------
BASE        <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia"

PANEL_ONE_RDS <- file.path(BASE, "processed_data/panel_one_raw_data_prop.rds")
PANEL_TWO_RDS <- file.path(BASE, "processed_data/panel_two_raw_data_prop.rds")
CLINICAL_XLSX <- file.path(BASE, "input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")
ID_MAP_XLSX   <- file.path(BASE, "/Projects/Main/Stratification_paper_final/data/IDs.xlsx")
CLUSTER_CSV   <- file.path(
  BASE,
  "Projects/Main/MultiNBS/results/sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct",
  "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv"
)

OUT_DIR <- file.path(BASE, "Projects/Main/MultiNBS/results/mIHC")

# column names in the two mapping tables
CLIN_SLIDE_COL <- "mIHC_Slide_ID"
CLIN_RNA_COL   <- "PatID (RNAseq)"
IDMAP_FMI_COL  <- "FMI_Order_ID"
IDMAP_RNA_COL  <- "PatID_RNAseq"

# analysis settings
FEATURE_REGEX  <- "_[Pp]rop$"   # proportion columns in both panels
MIN_PER_GROUP  <- 3             # clusters with fewer patients are dropped per feature
ALPHA          <- 0.05
TOP_N_PLOTS    <- 12            # boxplot panels per mIHC panel
CLUSTER_PALETTE <- c("red", "#4DAF4A", "#1B9E77", "#377EB8", "#984EA3",
                     "#E6AB02", "lightblue", "#A65628", "#F781BF", "#999999")



# ---- helpers ----------------------------------------------------------------
clean_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "no sequencing", "No sequencing", "-")] <- NA_character_
  x
}

# Map one data frame onto the RNA-seq ID space and collapse duplicate patients.
# `map` is a two-column lookup (from, to); NULL means the key is already canonical.
unify_ids <- function(df, key_col, map = NULL, label = "") {
  stopifnot(key_col %in% colnames(df))
  df[[key_col]] <- clean_id(df[[key_col]])
  
  if (is.null(map)) {
    df$PatID_RNAseq <- df[[key_col]]
  } else {
    names(map) <- c("from", "to")
    map <- map %>%
      mutate(from = clean_id(from), to = clean_id(to)) %>%
      filter(!is.na(from), !is.na(to)) %>%
      distinct(from, .keep_all = TRUE)
    df$PatID_RNAseq <- map$to[match(df[[key_col]], map$from)]
  }
  
  n_in      <- nrow(df)
  n_unmapped <- sum(is.na(df$PatID_RNAseq))
  if (n_unmapped > 0) {
    unmapped <- unique(df[[key_col]][is.na(df$PatID_RNAseq)])
    message(sprintf("  [%s] %d/%d rows without an RNA-seq ID (dropped): %s",
                    label, n_unmapped, n_in,
                    paste(utils::head(unmapped[!is.na(unmapped)], 10), collapse = ", ")))
  }
  df <- df %>% filter(!is.na(PatID_RNAseq))
  
  dup <- df$PatID_RNAseq[duplicated(df$PatID_RNAseq)]
  if (length(dup) > 0) {
    message(sprintf("  [%s] duplicate patients collapsed by median: %s",
                    label, paste(unique(dup), collapse = ", ")))
    num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
    df <- df %>%
      group_by(PatID_RNAseq) %>%
      summarise(across(all_of(num_cols), ~ median(.x, na.rm = TRUE)), .groups = "drop")
  }
  
  message(sprintf("  [%s] %d patients on the RNA-seq ID space", label, nrow(df)))
  df
}

# Kruskal-Wallis + epsilon-squared for one feature.
kw_one <- function(values, groups) {
  ok <- !is.na(values) & !is.na(groups)
  values <- values[ok]; groups <- droplevels(factor(groups[ok]))
  
  keep <- names(which(table(groups) >= MIN_PER_GROUP))
  ok2  <- groups %in% keep
  values <- values[ok2]; groups <- droplevels(factor(groups[ok2]))
  
  if (nlevels(groups) < 2 || length(unique(values)) < 2) {
    return(tibble(p_value = NA_real_, epsilon_sq = NA_real_,
                  n_total = length(values), n_groups = nlevels(groups)))
  }
  kt <- kruskal.test(values ~ groups)
  n  <- length(values)
  # epsilon-squared = H / ((n^2 - 1)/(n + 1))
  tibble(p_value    = unname(kt$p.value),
         epsilon_sq = unname(kt$statistic) / ((n^2 - 1) / (n + 1)),
         n_total    = n,
         n_groups   = nlevels(groups))
}

# All pairwise Wilcoxon rank-sum tests for one feature (BH within the feature).
pairwise_one <- function(values, groups, feature, panel) {
  ok <- !is.na(values) & !is.na(groups)
  values <- values[ok]; groups <- factor(groups[ok])
  keep <- names(which(table(groups) >= MIN_PER_GROUP))
  lv   <- sort(keep)
  if (length(lv) < 2) return(NULL)
  
  combos <- utils::combn(lv, 2, simplify = FALSE)
  out <- lapply(combos, function(pair) {
    a <- values[groups == pair[1]]; b <- values[groups == pair[2]]
    p <- tryCatch(suppressWarnings(wilcox.test(a, b)$p.value), error = function(e) NA_real_)
    tibble(panel = panel, feature = feature,
           cluster_a = pair[1], cluster_b = pair[2],
           n_a = length(a), n_b = length(b),
           median_a = median(a, na.rm = TRUE), median_b = median(b, na.rm = TRUE),
           p_value = p)
  })
  bind_rows(out) %>% mutate(p_adj_within_feature = p.adjust(p_value, method = "BH"))
}

# Full comparison for one panel: returns KW table, pairwise table, per-cluster summary.
compare_panel <- function(dat, panel_name) {
  features <- grep(FEATURE_REGEX, colnames(dat), value = TRUE)
  features <- features[vapply(dat[features], is.numeric, logical(1))]
  message(sprintf("  [%s] %d proportion features, %d patients with a cluster label",
                  panel_name, length(features), nrow(dat)))
  
  kw <- lapply(features, function(f) {
    bind_cols(tibble(panel = panel_name, feature = f), kw_one(dat[[f]], dat$Cluster))
  }) %>%
    bind_rows() %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    arrange(p_adj, p_value)
  
  pw <- lapply(features, function(f) pairwise_one(dat[[f]], dat$Cluster, f, panel_name)) %>%
    bind_rows()
  
  summ <- dat %>%
    select(PatID_RNAseq, Cluster, all_of(features)) %>%
    pivot_longer(all_of(features), names_to = "feature", values_to = "value") %>%
    group_by(panel = panel_name, feature, Cluster) %>%
    summarise(n = sum(!is.na(value)),
              median = median(value, na.rm = TRUE),
              mean   = mean(value, na.rm = TRUE),
              iqr    = IQR(value, na.rm = TRUE),
              .groups = "drop")
  
  list(kw = kw, pairwise = pw, summary = summ, features = features)
}

# Boxplots of the most discriminating features.
plot_panel <- function(dat, res, panel_name, file) {
  top <- res$kw %>% filter(!is.na(p_value)) %>% slice_head(n = TOP_N_PLOTS)
  if (nrow(top) == 0) { message(sprintf("  [%s] nothing to plot", panel_name)); return(invisible(NULL)) }
  
  labs_df <- top %>%
    mutate(facet = sprintf("%s\nKW p=%.3g, BH=%.3g", feature, p_value, p_adj)) %>%
    select(feature, facet)
  
  pd <- dat %>%
    select(PatID_RNAseq, Cluster, all_of(top$feature)) %>%
    pivot_longer(all_of(top$feature), names_to = "feature", values_to = "value") %>%
    filter(!is.na(value)) %>%
    left_join(labs_df, by = "feature") %>%
    mutate(facet = factor(facet, levels = labs_df$facet),
           Cluster = factor(Cluster))
  
  pal <- CLUSTER_PALETTE[seq_len(nlevels(pd$Cluster))]
  names(pal) <- levels(pd$Cluster)
  
  p <- ggplot(pd, aes(Cluster, value, fill = Cluster)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.65) +
    geom_jitter(width = 0.15, size = 0.8, alpha = 0.6) +
    facet_wrap(~ facet, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = pal) +
    labs(x = "sbiNBS DNA cluster", y = "proportion",
         title = sprintf("mIHC proportions across sbiNBS clusters - %s", panel_name)) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none",
          strip.text = element_text(size = 7.5),
          panel.grid.minor = element_blank())
  
  ggsave(file, plot = p, width = 11, height = 2.6 * ceiling(nrow(top) / 3),
         limitsize = FALSE)
  message(sprintf("  [%s] wrote %s", panel_name, file))
  invisible(p)
}

# =============================================================================
# 1. LOAD
# =============================================================================
message("Loading inputs ...")
panel_one <- readRDS(PANEL_ONE_RDS)
panel_two <- readRDS(PANEL_TWO_RDS)
clinical  <- read_excel(CLINICAL_XLSX)
clusters  <- read_csv(CLUSTER_CSV, show_col_types = FALSE)

stopifnot(all(c("PatientID", "Cluster") %in% colnames(clusters)))
stopifnot(all(c(CLIN_SLIDE_COL, CLIN_RNA_COL) %in% colnames(clinical)))

# =============================================================================
# 2. UNIFY IDs ON THE RNA-seq ID SPACE
# =============================================================================
message("Unifying patient IDs ...")

slide_to_rna <- clinical %>%
  transmute(from = .data[[CLIN_SLIDE_COL]], to = .data[[CLIN_RNA_COL]])

panel_one_u <- unify_ids(panel_one, "PatID", slide_to_rna, "panel one")
panel_two_u <- unify_ids(panel_two, "PatID", NULL,         "panel two")

# clusters: FMI order ID -> RNA-seq ID, via IDs.xlsx (fall back to clinical if absent)
if (file.exists(ID_MAP_XLSX)) {
  idmap <- read_excel(ID_MAP_XLSX)
  stopifnot(all(c(IDMAP_FMI_COL, IDMAP_RNA_COL) %in% colnames(idmap)))
  fmi_to_rna <- idmap %>% transmute(from = .data[[IDMAP_FMI_COL]], to = .data[[IDMAP_RNA_COL]])
} else {
  stop("ID map not found: ", ID_MAP_XLSX,
       "\nIt is required to translate cluster PatientID (FMI order ID) to RNA-seq IDs.")
}

clusters_u <- clusters %>%
 dplyr:: mutate(PatientID = clean_id(PatientID),
         PatID_RNAseq = fmi_to_rna$to[match(PatientID, clean_id(fmi_to_rna$from))])

n_unmapped_cl <- sum(is.na(clusters_u$PatID_RNAseq))
message(sprintf("  [clusters] %d/%d cluster patients without an RNA-seq ID",
                n_unmapped_cl, nrow(clusters_u)))
clusters_u <- clusters_u %>%
  dplyr::filter(!is.na(PatID_RNAseq)) %>%
  dplyr:: distinct(PatID_RNAseq, .keep_all = TRUE) %>%
  dplyr:: mutate(Cluster = factor(Cluster, levels = sort(unique(Cluster))))

# ---- cohort overlap ---------------------------------------------------------
overlap <- tibble(
  dataset      = c("panel one", "panel two", "clusters"),
  n_patients   = c(nrow(panel_one_u), nrow(panel_two_u), nrow(clusters_u)),
  n_with_cluster = c(sum(panel_one_u$PatID_RNAseq %in% clusters_u$PatID_RNAseq),
                     sum(panel_two_u$PatID_RNAseq %in% clusters_u$PatID_RNAseq),
                     nrow(clusters_u))
)
print(overlap)
#write_csv(overlap, file.path(OUT_DIR, "cohort_overlap.csv"))

# write_csv(
#   clusters_u %>% select(PatientID, PatID_RNAseq, Cluster) %>%
#     mutate(in_panel_one = PatID_RNAseq %in% panel_one_u$PatID_RNAseq,
#            in_panel_two = PatID_RNAseq %in% panel_two_u$PatID_RNAseq),
#   file.path(OUT_DIR, "unified_id_table.csv")
# )

# =============================================================================
# 3. JOIN CLUSTERS ONTO THE PANELS
# =============================================================================
p1 <- panel_one_u %>%
  inner_join(clusters_u %>% select(PatID_RNAseq, Cluster), by = "PatID_RNAseq") %>%
  mutate(Cluster = droplevels(Cluster))
p2 <- panel_two_u %>%
  inner_join(clusters_u %>% select(PatID_RNAseq, Cluster), by = "PatID_RNAseq") %>%
  mutate(Cluster = droplevels(Cluster))

message("Cluster sizes, panel one:"); print(table(p1$Cluster))
message("Cluster sizes, panel two:"); print(table(p2$Cluster))

# =============================================================================
# 4. COMPARE
# =============================================================================
message("Testing panel one ...");  res1 <- compare_panel(p1, "panel_one")
message("Testing panel two ...");  res2 <- compare_panel(p2, "panel_two")

kw_all   <- bind_rows(res1$kw, res2$kw) %>% arrange(p_adj, p_value)
pw_all   <- bind_rows(res1$pairwise, res2$pairwise) %>% arrange(p_adj_within_feature)
summ_all <- bind_rows(res1$summary, res2$summary)

# write_csv(kw_all,   file.path(OUT_DIR, "kruskal_results.csv"))
# write_csv(pw_all,   file.path(OUT_DIR, "pairwise_wilcoxon_results.csv"))
# write_csv(summ_all, file.path(OUT_DIR, "per_cluster_summary.csv"))

message(sprintf("Significant at BH < %.2f: %d of %d features",
                ALPHA, sum(kw_all$p_adj < ALPHA, na.rm = TRUE),
                sum(!is.na(kw_all$p_adj))))
print(kw_all %>% filter(!is.na(p_value)) %>% slice_head(n = 15) %>% as.data.frame())

# =============================================================================
# 5. PLOTS
# =============================================================================
plot_panel(p1, res1, "panel_one", file.path(OUT_DIR, "panel_one_top_features.pdf"))
plot_panel(p2, res2, "panel_two", file.path(OUT_DIR, "panel_two_top_features.pdf"))

# merged wide table for any follow-up work
merged_wide <- full_join(
  p1 %>% select(PatID_RNAseq, Cluster, matches(FEATURE_REGEX)),
  p2 %>% select(PatID_RNAseq, Cluster, matches(FEATURE_REGEX)),
  by = c("PatID_RNAseq", "Cluster"), suffix = c("_P1", "_P2")
)
#write_csv(merged_wide, file.path(OUT_DIR, "mIHC_proportions_with_clusters.csv"))
# saveRDS(list(panel_one = p1, panel_two = p2, clusters = clusters_u,
#              kruskal = kw_all, pairwise = pw_all, summary = summ_all),
#         file.path(OUT_DIR, "mIHC_vs_clusters_objects.rds"))

message("Done. Outputs in ", OUT_DIR)
###############################################################################


# =============================================================================
# Planned comparisons after overview plots:
# cl3 vs cl5 and cl4 vs cl5 — no response annotation
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

MIN_N       <- 3L
TOP_N_PLOTS <- 12L
ALPHA       <- 0.05

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CLUSTER_COLOURS <- c(
  "3" = "#1B9E77",
  "4" = "#377EB8",
  "5" = "#984EA3"
)

# -----------------------------------------------------------------------------
# 1. Prepare long tables: clusters 3, 4 and 5
# -----------------------------------------------------------------------------

prepare_panel <- function(dat, panel_name) {
  stopifnot(all(c("PatID_RNAseq", "Cluster") %in% names(dat)))
  
  features <- grep("_[Pp]rop$", names(dat), value = TRUE)
  features <- features[vapply(dat[features], is.numeric, logical(1))]
  
  if (!length(features)) {
    stop("No numeric proportion columns found in ", panel_name)
  }
  
  dat %>%
    dplyr::mutate(Cluster = as.character(Cluster)) %>%
    dplyr::filter(Cluster %in% c("3", "4", "5")) %>%
    dplyr::select(PatID_RNAseq, Cluster, all_of(features)) %>%
    dplyr::mutate(panel = panel_name) %>%
    tidyr::pivot_longer(
      cols = all_of(features),
      names_to = "cell_type",
      values_to = "proportion"
    )
}

long_data_all <- dplyr::bind_rows(
  prepare_panel(p1, "panel_one"),
  prepare_panel(p2, "panel_two")
)

# Patient counts before excluding missing feature values.
cluster_check <- long_data_all %>%
  dplyr::distinct(panel, PatID_RNAseq, Cluster) %>%
  dplyr::count(panel, Cluster, name = "n_patients")

print(cluster_check, n = Inf)

# Remove missing/nonfinite values separately for each feature.
long_data <- long_data_all %>%
  dplyr::filter(is.finite(proportion))

if (!nrow(long_data)) {
  stop("No finite proportion values found for clusters 3, 4 and 5.")
}

# -----------------------------------------------------------------------------
# 2. Two-sided Wilcoxon tests
# Positive median_difference = higher in target cluster (3 or 4).
# -----------------------------------------------------------------------------

test_pair <- function(dat, target) {
  x <- dat$proportion[dat$Cluster == target]
  y <- dat$proportion[dat$Cluster == "5"]
  
  enough <- length(x) >= MIN_N && length(y) >= MIN_N
  
  p <- if (!enough) {
    NA_real_
  } else if (length(unique(c(x, y))) == 1L) {
    1
  } else {
    stats::wilcox.test(
      x, y,
      alternative = "two.sided",
      paired = FALSE,
      exact = FALSE
    )$p.value
  }
  
  mx <- if (length(x)) stats::median(x) else NA_real_
  my <- if (length(y)) stats::median(y) else NA_real_
  
  tibble::tibble(
    comparison = paste0("cl", target, "_vs_cl5"),
    target_cluster = target,
    reference_cluster = "5",
    n_target = length(x),
    n_cl5 = length(y),
    median_target = mx,
    median_cl5 = my,
    median_difference = mx - my,
    direction = dplyr::case_when(
      is.na(mx) | is.na(my) ~ NA_character_,
      mx > my ~ paste0("Higher in cl", target),
      mx < my ~ "Higher in cl5",
      TRUE ~ "Equal medians"
    ),
    p_value = p
  )
}

res <- long_data %>%
  dplyr::group_by(panel, cell_type) %>%
  dplyr::group_modify(
    ~ dplyr::bind_rows(
      test_pair(.x, "3"),
      test_pair(.x, "4")
    )
  ) %>%
  dplyr::ungroup()

# BH correction across all valid tests:
# both comparisons, all features and both panels.
res$p_adj <- NA_real_
valid_tests <- which(!is.na(res$p_value))

res$p_adj[valid_tests] <- stats::p.adjust(
  res$p_value[valid_tests],
  method = "BH"
)

res <- res %>%
  dplyr::arrange(p_adj, p_value)

res_sig <- res %>%
  dplyr::filter(!is.na(p_adj), p_adj < ALPHA)

message("All comparison results:")
print(res, n = Inf, width = Inf)

message("Significant results: BH < ", ALPHA)
print(res_sig, n = Inf, width = Inf)

# -----------------------------------------------------------------------------
# 3. Descriptive statistics
# -----------------------------------------------------------------------------

cluster_summary <- long_data %>%
  dplyr::group_by(panel, cell_type, Cluster) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median = stats::median(proportion),
    mean = mean(proportion),
    iqr = stats::IQR(proportion),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# 4. Separate plots for each panel and comparison
# Shows the top tested features ranked by BH-adjusted p-value.
# -----------------------------------------------------------------------------

plot_pair <- function(panel_name, target, top_n = TOP_N_PLOTS) {
  comparison_name <- paste0("cl", target, "_vs_cl5")
  
  labels <- res %>%
    dplyr::filter(
      panel == panel_name,
      comparison == comparison_name,
      !is.na(p_value)
    ) %>%
    dplyr::arrange(p_adj, p_value) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::mutate(
      facet_label = sprintf(
        "%s\ncl%s n=%d; cl5 n=%d\nWilcoxon p=%.3g; BH=%.3g",
        cell_type, target, n_target, n_cl5, p_value, p_adj
      )
    )
  
  if (!nrow(labels)) {
    message("No eligible tests: ", panel_name, " ", comparison_name)
    return(invisible(NULL))
  }
  
  plot_data <- long_data %>%
    dplyr::filter(
      panel == panel_name,
      Cluster %in% c(target, "5")
    ) %>%
    dplyr::inner_join(
      labels %>% dplyr::select(cell_type, facet_label),
      by = "cell_type"
    ) %>%
    dplyr::mutate(
      Cluster = factor(Cluster, levels = c(target, "5")),
      facet_label = factor(
        facet_label,
        levels = labels$facet_label
      )
    )
  
  p <- ggplot(
    plot_data,
    aes(x = Cluster, y = proportion, fill = Cluster)
  ) +
    geom_boxplot(
      width = 0.6,
      alpha = 0.4,
      outlier.shape = NA
    ) +
    geom_point(
      position = position_jitter(
        width = 0.12,
        height = 0,
        seed = 42
      ),
      colour = "grey30",
      size = 2,
      alpha = 0.8
    ) +
    facet_wrap(
      ~ facet_label,
      scales = "free_y",
      ncol = 3
    ) +
    scale_fill_manual(
      values = CLUSTER_COLOURS,
      guide = "none"
    ) +
    labs(
      title = paste0(
        panel_name, ": cl", target, " vs cl5"
      ),
      x = "Cluster",
      y = "Cell proportion"
    ) +
    theme_bw(base_size = 11) +
    theme(
      strip.text = element_text(size = 8),
      panel.grid.minor = element_blank()
    )
  
  print(p)
  
  ggsave(
    filename = file.path(
      OUT_DIR,
      paste0(panel_name, "_", comparison_name, ".pdf")
    ),
    plot = p,
    width = 11,
    height = 1.5 + 3 * ceiling(nrow(labels) / 3),
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(
      OUT_DIR,
      paste0(panel_name, "_", comparison_name, ".png")
    ),
    plot = p,
    width = 11,
    height = 1.5 + 3 * ceiling(nrow(labels) / 3),
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  
  invisible(p)
}

plot_pair("panel_one", "3")
plot_pair("panel_one", "4")
plot_pair("panel_two", "3")
plot_pair("panel_two", "4")

# -----------------------------------------------------------------------------
# 5. Save results
# -----------------------------------------------------------------------------

readr::write_csv(
  res,
  file.path(OUT_DIR, "cl3_cl4_vs_cl5_all_results.csv")
)

readr::write_csv(
  res_sig,
  file.path(OUT_DIR, "cl3_cl4_vs_cl5_BH_significant.csv")
)

readr::write_csv(
  cluster_summary,
  file.path(OUT_DIR, "cl3_cl4_cl5_summary.csv")
)

readr::write_csv(
  cluster_check,
  file.path(OUT_DIR, "cl3_cl4_cl5_patient_counts.csv")
)

message("Done. Outputs saved in: ", OUT_DIR)

##############################################################################
##############################################################################

#CAF scores

##############################################################################
##############################################################################