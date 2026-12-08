# =============================================================================
# Figure 1  --  DNA-based molecular stratification of iCCA (Combined cohort)
#
#   Panel 1A : Consensus co-association heatmap (K = 6)
#   Panel 1B : Gene mutation frequency per cluster
#   Panel 1C : Kaplan-Meier overall survival + global/pairwise log-rank,
#              annotated with per-cluster clinical enrichment
#
# Self-sufficient split from the original Figures_1&2/code/Figure_1.R.
# Linear, top-to-bottom. All paths are the CN1 absolute paths and are
# defined in STEP 0. Run on CN1 with:  Rscript Figure_1.R
#
# Outputs (written to OUTPUT_DIR = .../DNA_paper/Figure_1/):
#   Consensus_clustering_heatmap_<TAG>.eps/.png   (1A)
#   Gene_Freq_<TAG>.png/.eps                      (1B)
#   KM_with_statistical_significance_<TAG>.png/.eps (1C)
# =============================================================================



# =============================================================================
# STEP 0: PARAMETERS (paths, tags, thresholds, palette)
# =============================================================================

K_DIR <- paste0("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/")

CLUSTER_FILE <- file.path(K_DIR,"cluster_assignments_alpha_0_5_K_6.csv")

COASSOCIATION_FILE <- file.path(K_DIR,"coassociation_matrix_alpha_0_5_K_6.csv")

BINARY_MATRIX_FILE <- file.path(K_DIR,"Combined_binary_matrix.csv")
  
CLINICAL_FILE <- file.path(K_DIR,"Combined_clinical.csv")

OUTPUT_DIR <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_1/"


NETWORK_NAME <- "Combined_ID"
ALPHA_VALUE  <- 0.5
K_VALUE      <- 6
CONFIG_TAG   <- "Combined_ID_alpha_0_5_K6"

TOP_N_GENES <- 20L

# ---- GLOBAL TEXT SCALING ----------------------------------------------------
# One knob for every piece of on-plot text in this script.
#   1.0 = original sizes, 1.4 = ~40% larger, etc.
# Figure canvas sizes (ggsave width/height) are deliberately NOT changed:
# enlarging the canvas would shrink the text again relative to the figure.
FONT_SCALE <- 1.4
sz <- function(x) x * FONT_SCALE
# -----------------------------------------------------------------------------

KM_XLIM       <- c(0, 220)
KM_TIME_BREAK <- 24

SHOW_PAIRWISE_ON_PLOT <- FALSE
MAX_PAIRWISE_LABELS   <- 6L

SHOW_CLINICAL_ON_PLOT          <- TRUE
MAX_CLINICAL_LABELS_PER_CLUSTER <- 4L
CLINICAL_LABELS_PER_LINE        <- 2L

CLUSTER_PALETTE <- c(
  "1" = "red",
  "2" = "#4DAF4A",
  "3" = "#1B9E77",
  "4" = "#377EB8",
  "5" = "#984EA3",
  "6" = "#E6AB02"
)


# Add or remove variables here to match Combined_clinical.csv.
CATEGORICAL_VARS <- c(
  "TLS presence", "Tu_morphology", "DUCT_TYPE", "Gender", "Tumor_stage",
  "TUMOR_GRADE", "MSI", "Bao iCCA class", "Serrano iCCA class",
  "Sia iCCA class", "Sulpice iCCA class", "Anderson CCA class",
  "Collison PDAC class", "Chiang HCC class", "Hoshida HCC class",
  "ECM_status", "PDL1_status", "Stroma_CK", "DIABETES_STATUS",
  "CHRONIC_HEPATITIS_ANY_TYPE", "HEP_B", "HEP_C", "CIRRHOSIS",
  "CLIN_PSC", "SMOKING_STATUS", "HAIC", "TREATMENT_GROUP", "ECOG_BIN",
  "CA19_HIGH", "DZ_EXTENT", "SYSTEMIC_CHEMO", "NEOADJ_CHEMO",
  "ADJUVANT_CHEMO", "LVI", "PNI", "POSITIVE_MARGIN", "STEATOSIS",
  "PD_INF", "POSITIVE_LYMPH_NODE", "RACE", "RELIGION", "ETHNICITY",
  "PED_IND", "RECURRENCE", "POD_FIRST_LINE", "SYSTEMIC_TREATMENT",
  "MGMT_STATUS")

CONTINUOUS_VARS <- c(
  "AGE", "TMB", "MSI_SCORE", "TUMOR_SIZE", "BMI", "CA19",
  "TUMOR_PURITY", "Estimate.Stroma", "Estimate.Immune", "MANA",
  "CD80", "CD86", "ssGSEA_Score_ECM_genes", "Tumor_percent_CK")


# =============================================================================
# STEP 1: LIBRARIES AND INPUT-FILE CHECKS
# =============================================================================

library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(tidytext)
library(pheatmap)
library(survival)
library(survminer)
library(cowplot)


required_files <- c(
  CLUSTER_FILE,
  COASSOCIATION_FILE,
  BINARY_MATRIX_FILE,
  CLINICAL_FILE
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "The following required files do not exist:\n",
    paste0("  - ", missing_files, collapse = "\n")
  )
}

# =============================================================================
# STEP 2: HELPER FUNCTIONS (used across panels)
# =============================================================================


significance_stars <- function(p_value) {
  dplyr::case_when(
    is.na(p_value)   ~ "",
    p_value < 0.0001 ~ "****",
    p_value < 0.001  ~ "***",
    p_value < 0.01   ~ "**",
    p_value < 0.05   ~ "*",
    TRUE             ~ "ns"
  )
}

format_pvalue <- function(p_value) {
  dplyr::case_when(
    is.na(p_value)   ~ "NA",
    p_value < 0.0001 ~ "<0.0001",
    TRUE ~ paste0("= ", formatC(p_value, format = "f", digits = 4))
  )
}

wrap_items <- function(items, n_per_line = 2L) {
  if (length(items) == 0L) {
    return("")
  }
  
  groups <- split(
    items,
    ceiling(seq_along(items) / n_per_line)
  )
  
  paste(
    vapply(
      groups,
      paste,
      collapse = ", ",
      FUN.VALUE = character(1)
    ),
    collapse = "\n"
  )
}

detect_id_column <- function(data, candidates, file_label) {
  matching_columns <- candidates[candidates %in% names(data)]
  
  if (length(matching_columns) == 0L) {
    stop(
      "Could not identify the patient-ID column in ",
      file_label,
      ". Expected one of: ",
      paste(candidates, collapse = ", ")
    )
  }
  
  matching_columns[[1]]
}

normalise_os_event <- function(status) {
  status_clean <- toupper(trimws(as.character(status)))
  
  dplyr::case_when(
    status_clean %in% c(
      "1", "1:DECEASED", "DECEASED", "DEAD", "DIED", "YES", "TRUE"
    ) ~ 1,
    status_clean %in% c(
      "0", "0:LIVING", "LIVING", "ALIVE", "NO", "FALSE"
    ) ~ 0,
    TRUE ~ NA_real_
  )
}

safe_fisher <- function(contingency_table) {
  tryCatch(
    stats::fisher.test(contingency_table),
    error = function(error_condition) NULL
  )
}

safe_chisq <- function(contingency_table) {
  tryCatch(
    suppressWarnings(stats::chisq.test(contingency_table)),
    error = function(error_condition) NULL
  )
}

safe_wilcox <- function(formula, data) {
  tryCatch(
    suppressWarnings(
      stats::wilcox.test(
        formula,
        data = data,
        exact = FALSE
      )
    ),
    error = function(error_condition) NULL
  )
}

format_median_iqr <- function(values) {
  values <- values[!is.na(values)]
  
  if (length(values) == 0L) {
    return(NA_character_)
  }
  
  q1 <- stats::quantile(values, 0.25, names = FALSE)
  q3 <- stats::quantile(values, 0.75, names = FALSE)
  
  paste0(
    round(stats::median(values), 3),
    " [",
    round(q1, 3),
    ", ",
    round(q3, 3),
    "]"
  )
}

prepare_coassociation_matrix <- function(coassociation_data) {
  id_candidates <- c("PatientID", "PatID", "Patient_ID", "...1")
  id_matches <- id_candidates[id_candidates %in% names(coassociation_data)]
  
  id_column <- if (length(id_matches) > 0L) {
    id_matches[[1]]
  } else {
    names(coassociation_data)[[1]]
  }
  
  patient_ids <- trimws(as.character(coassociation_data[[id_column]]))
  
  if (anyNA(patient_ids) || any(patient_ids == "")) {
    stop("The co-association matrix contains missing/empty patient IDs.")
  }
  
  if (anyDuplicated(patient_ids)) {
    stop("The co-association matrix contains duplicated patient IDs.")
  }
  
  coassociation_matrix <- coassociation_data |>
    dplyr::select(-dplyr::all_of(id_column)) |>
    as.matrix()
  
  storage.mode(coassociation_matrix) <- "numeric"
  rownames(coassociation_matrix) <- patient_ids
  
  if (nrow(coassociation_matrix) != ncol(coassociation_matrix)) {
    stop("The co-association matrix is not square.")
  }
  
  if (is.null(colnames(coassociation_matrix))) {
    stop("The co-association matrix has no column names.")
  }
  
  if (!setequal(rownames(coassociation_matrix), colnames(coassociation_matrix))) {
    stop(
      "The row and column patient IDs in the co-association matrix do not match."
    )
  }
  
  coassociation_matrix <- coassociation_matrix[
    patient_ids,
    patient_ids,
    drop = FALSE
  ]
  
  coassociation_matrix
}

# ---- clinical-test helpers (used to annotate the KM plot) ----

test_continuous_one_cluster <- function(
    clinical_cluster_data,
    cluster_id,
    variable_name
) {
  test_data <- clinical_cluster_data |>
    dplyr::select(
      cluster,
      dplyr::all_of(variable_name)
    ) |>
    dplyr::rename(
      value = dplyr::all_of(variable_name)
    ) |>
    dplyr::mutate(
      value = suppressWarnings(
        as.numeric(as.character(value))
      ),
      group = dplyr::if_else(
        cluster == cluster_id,
        paste0("Cluster_", cluster_id),
        "Other"
      )
    ) |>
    dplyr::filter(!is.na(value))
  
  if (
    nrow(test_data) == 0L ||
    dplyr::n_distinct(test_data$group) < 2L
  ) {
    return(NULL)
  }
  
  values_in_cluster <- test_data$value[
    test_data$group == paste0("Cluster_", cluster_id)
  ]
  
  values_in_other <- test_data$value[
    test_data$group == "Other"
  ]
  
  if (
    length(values_in_cluster) == 0L ||
    length(values_in_other) == 0L
  ) {
    return(NULL)
  }
  
  wilcox_result <- safe_wilcox(
    value ~ group,
    data = test_data
  )
  
  if (is.null(wilcox_result)) {
    return(NULL)
  }
  
  median_cluster <- stats::median(values_in_cluster)
  median_other   <- stats::median(values_in_other)
  
  tibble::tibble(
    cluster = cluster_id,
    variable = variable_name,
    variable_type = "continuous",
    level = NA_character_,
    test = "Wilcoxon rank-sum",
    n_cluster = length(values_in_cluster),
    n_other = length(values_in_other),
    summary_cluster = format_median_iqr(values_in_cluster),
    summary_other = format_median_iqr(values_in_other),
    estimate_cluster = median_cluster,
    estimate_other = median_other,
    effect_direction = dplyr::case_when(
      median_cluster > median_other ~ "enriched_in_cluster",
      median_cluster < median_other ~ "depleted_in_cluster",
      TRUE ~ "no_difference"
    ),
    p_value = wilcox_result$p.value,
    global_p_value = NA_real_
  )
}

test_categorical_one_cluster <- function(
    clinical_cluster_data,
    cluster_id,
    variable_name
) {
  test_data <- clinical_cluster_data |>
    dplyr::select(
      cluster,
      dplyr::all_of(variable_name)
    ) |>
    dplyr::rename(
      value = dplyr::all_of(variable_name)
    ) |>
    dplyr::filter(
      !is.na(value),
      !is.na(cluster)
    ) |>
    dplyr::mutate(
      value = trimws(as.character(value)),
      in_cluster = dplyr::if_else(
        cluster == cluster_id,
        "Cluster",
        "Other"
      )
    ) |>
    dplyr::filter(value != "")
  
  if (
    nrow(test_data) == 0L ||
    dplyr::n_distinct(test_data$in_cluster) < 2L ||
    dplyr::n_distinct(test_data$value) < 2L
  ) {
    return(NULL)
  }
  
  global_table <- table(
    test_data$in_cluster,
    test_data$value
  )
  
  if (ncol(global_table) == 2L) {
    global_test <- safe_fisher(global_table)
    global_test_name <- "Fisher global"
  } else {
    global_test <- safe_chisq(global_table)
    global_test_name <- "Chi-square global"
  }
  
  if (is.null(global_test)) {
    return(NULL)
  }
  
  purrr::map_dfr(
    sort(unique(test_data$value)),
    function(level_value) {
      binary_data <- test_data |>
        dplyr::mutate(
          level_binary = dplyr::if_else(
            value == level_value,
            level_value,
            paste0("not_", level_value)
          )
        )
      
      level_table <- table(
        binary_data$in_cluster,
        binary_data$level_binary
      )
      
      if (!all(dim(level_table) == c(2L, 2L))) {
        return(NULL)
      }
      
      level_test <- safe_fisher(level_table)
      
      if (is.null(level_test)) {
        return(NULL)
      }
      
      cluster_yes <- unname(
        level_table["Cluster", level_value]
      )
      cluster_total <- sum(
        level_table["Cluster", ]
      )
      
      other_yes <- unname(
        level_table["Other", level_value]
      )
      other_total <- sum(
        level_table["Other", ]
      )
      
      cluster_proportion <- cluster_yes / cluster_total
      other_proportion   <- other_yes / other_total
      
      tibble::tibble(
        cluster = cluster_id,
        variable = variable_name,
        variable_type = "categorical",
        level = level_value,
        test = paste0(
          global_test_name,
          " + Fisher level"
        ),
        n_cluster = cluster_total,
        n_other = other_total,
        summary_cluster = paste0(
          cluster_yes,
          "/",
          cluster_total,
          " (",
          round(100 * cluster_proportion, 1),
          "%)"
        ),
        summary_other = paste0(
          other_yes,
          "/",
          other_total,
          " (",
          round(100 * other_proportion, 1),
          "%)"
        ),
        estimate_cluster = cluster_proportion,
        estimate_other = other_proportion,
        effect_direction = dplyr::case_when(
          cluster_proportion > other_proportion ~ "enriched_in_cluster",
          cluster_proportion < other_proportion ~ "depleted_in_cluster",
          TRUE ~ "no_difference"
        ),
        p_value = level_test$p.value,
        global_p_value = global_test$p.value)})}


# =============================================================================
# STEP 3: LOAD CLUSTER ASSIGNMENTS
# =============================================================================

clusters_raw <- readr::read_csv(
  CLUSTER_FILE,
  show_col_types = FALSE,
  progress = FALSE
)

if (!all(c("PatientID", "Cluster") %in% names(clusters_raw))) {
  stop(
    "The cluster-assignment file must contain columns PatientID and Cluster."
  )
}

clusters <- clusters_raw |>
  dplyr::transmute(
    PatID = trimws(as.character(PatientID)),
    cluster = trimws(as.character(Cluster))
  )

if (anyNA(clusters$PatID) || any(clusters$PatID == "")) {
  stop("Cluster assignments contain missing/empty PatientID values.")
}

if (anyDuplicated(clusters$PatID)) {
  stop("Cluster assignments contain duplicated PatientID values.")
}

observed_clusters <- sort(
  unique(
    suppressWarnings(as.integer(clusters$cluster))
  )
)

if (
  anyNA(observed_clusters) ||
  !setequal(observed_clusters, seq_len(K_VALUE))
) {
  warning(
    "Observed cluster labels are: ",
    paste(sort(unique(clusters$cluster)), collapse = ", "),
    ". Expected 1:", K_VALUE, "."
  )
}

message("Cluster sizes:")
print(table(clusters$cluster, useNA = "ifany"))

# Save cluster sizes.
cluster_sizes <- clusters |>
  dplyr::count(cluster, name = "n_patients") |>
  dplyr::arrange(suppressWarnings(as.integer(cluster)))

cat("\n[STEP 3] clusters loaded:", nrow(clusters), "patients\n")


# =============================================================================
# STEP 4: FIGURE 1A -- CONSENSUS CO-ASSOCIATION HEATMAP
# =============================================================================


message("\n[2/4] Creating co-association heatmap...")

coassociation_data <- readr::read_csv(
  COASSOCIATION_FILE,
  show_col_types = FALSE,
  progress = FALSE
)

coassociation_matrix <- prepare_coassociation_matrix(coassociation_data)

common_coassociation_ids <- intersect(
  rownames(coassociation_matrix),
  clusters$PatID)

if (length(common_coassociation_ids) == 0L) {
  stop(
    "No patient IDs match between the co-association matrix and ",
    "cluster assignments."
  )
}

if (
  length(common_coassociation_ids) < nrow(coassociation_matrix) ||
  length(common_coassociation_ids) < nrow(clusters)
) {
  message(
    "Co-association/cluster patient sets differ; using ",
    length(common_coassociation_ids),
    " common patients."
  )
}

coassociation_matrix <- coassociation_matrix[
  common_coassociation_ids,
  common_coassociation_ids,
  drop = FALSE
]

coassociation_clusters <- clusters |>
  dplyr::filter(PatID %in% common_coassociation_ids) |>
  dplyr::slice(match(common_coassociation_ids, PatID))

cluster_vector <- stats::setNames(
  coassociation_clusters$cluster,
  coassociation_clusters$PatID
)

ordered_patient_ids <- names(cluster_vector)[
  order(
    suppressWarnings(as.integer(cluster_vector)),
    names(cluster_vector)
  )
]

ordered_coassociation_matrix <- coassociation_matrix[
  ordered_patient_ids,
  ordered_patient_ids,
  drop = FALSE
]

coassociation_annotation <- data.frame(
  Cluster = factor(
    cluster_vector[ordered_patient_ids],
    levels = as.character(seq_len(K_VALUE))
  )
)

rownames(coassociation_annotation) <- ordered_patient_ids

coassociation_annotation_colors <- list(
  Cluster = CLUSTER_PALETTE)


pac_from_matrix <- function(m, u1 = 0.1, u2 = 0.9) {
  v <- m[upper.tri(m)]
  mean(v > u1 & v < u2)
}
pac_from_matrix(ordered_coassociation_matrix) 

graphics.off()

OUTPUT_DIR <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_1/"

coassociation_output <- file.path(
  OUTPUT_DIR,
  paste0("Consensus_clustering_heatmap_", CONFIG_TAG, ".png")
)

grDevices::png(
  filename = coassociation_output,
  width = 9,
  height = 7,
  units = "in",
  res = 600
)

pheatmap::pheatmap(
  ordered_coassociation_matrix,
  annotation_row = coassociation_annotation,
  annotation_col = coassociation_annotation,
  annotation_colors = coassociation_annotation_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = grDevices::colorRampPalette(c("white", "blue"))(100),
  breaks = seq(0, 1, length.out = 101),
  border_color = NA,
  fontsize = sz(12),            # base font: legend labels, annotation names
  fontsize_row = sz(12),
  fontsize_col = sz(12),
  main = paste0(
    "Consensus co-association matrix\n",
    NETWORK_NAME,
    ", alpha = ",
    ALPHA_VALUE,
    ", K = ",
    K_VALUE
  )
)

grDevices::dev.off()

message("Saved: ", coassociation_output)

################################################################################
  #EPS
################################################################################
suppressPackageStartupMessages(library(grid))

coassociation_output_eps <- file.path(
  OUTPUT_DIR,
  paste0("Consensus_clustering_heatmap_", CONFIG_TAG, ".eps")
)

coassociation_heatmap <- ComplexHeatmap::pheatmap(
  ordered_coassociation_matrix,
  annotation_row = coassociation_annotation,
  annotation_col = coassociation_annotation,
  annotation_colors = coassociation_annotation_colors,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  color  = grDevices::colorRampPalette(c("white", "blue"))(100),
  breaks = seq(0, 1, length.out = 101),
  border_color = NA,
  fontsize = sz(12),
  fontsize_row = sz(12),
  fontsize_col = sz(12),
  main = paste0(
    "Consensus co-association matrix\n",
    NETWORK_NAME, ", alpha = ", ALPHA_VALUE, ", K = ", K_VALUE
  ),
  name = "Co-association",
  use_raster = TRUE,
  raster_by_magick = FALSE,
  raster_device = "png",
  raster_quality = 1
)

# 1) full heatmap -> temp high-res PNG (the path that already works for you)
.tmp_png <- tempfile(fileext = ".png")
grDevices::png(.tmp_png, width = 9, height = 7, units = "in", res = 600)
ComplexHeatmap::draw(coassociation_heatmap)
grDevices::dev.off()

# 2) embed that single bitmap into the EPS
.img <- png::readPNG(.tmp_png)
grDevices::cairo_ps(
  filename = coassociation_output_eps,
  width = 9, height = 7,
  fallback_resolution = 600, bg = "white"
)
grid::grid.raster(.img, width = unit(1, "npc"), height = unit(1, "npc"))
grDevices::dev.off()
unlink(.tmp_png)

message("Saved: ", coassociation_output_eps)
############################################################################################################
############################################################################################################

# =============================================================================
# STEP 5: FIGURE 1B -- GENE MUTATION FREQUENCY PER CLUSTER
# =============================================================================

# Load the binary mutation matrix used by this panel.
binary_mutation <- readr::read_csv(
  BINARY_MATRIX_FILE,
  show_col_types = FALSE,
  progress = FALSE)


binary_id_column <- detect_id_column(
  binary_mutation,
  candidates = c("Patient_ID", "PatID", "PatientID", "...1"),
  file_label = BINARY_MATRIX_FILE)

binary_mutation <- binary_mutation |>
  dplyr::rename(PatID = dplyr::all_of(binary_id_column)) |>
  dplyr::mutate(PatID = trimws(as.character(PatID)))

if (anyDuplicated(binary_mutation$PatID)) {
  stop("The binary mutation matrix contains duplicated patient IDs.")}


#Problem IDs:"C_D6R9UW", "C_TKX8RH"
# IDs in binary_mutation but NOT in clusters
setdiff(binary_mutation$PatID, clusters$PatID)

# IDs in clusters but NOT in binary_mutation
setdiff(clusters$PatID, binary_mutation$PatID)


clusters$PatID[clusters$PatID == "D6R9UW"] <- "C_D6R9UW"
clusters$PatID[clusters$PatID == "TKX8RH"] <- "C_TKX8RH"


mutation_cluster_data <- binary_mutation |>
  dplyr::inner_join(clusters, by = "PatID")


message(
  "Mutation matrix patients: ", nrow(binary_mutation),
  "; clustered patients: ", nrow(clusters),
  "; matched patients: ", nrow(mutation_cluster_data)
)

#Mutation matrix patients: 8915; clustered patients: 8915; matched patients: 8915

if (nrow(mutation_cluster_data) == 0L) {
  stop(
    "No patient IDs match between the binary mutation matrix and ",
    "cluster assignments.")}

gene_columns <- setdiff(
  names(mutation_cluster_data),
  c("PatID", "cluster"))

if (length(gene_columns) == 0L) {
  stop("No mutation/gene columns were found in the binary mutation matrix.")}

mutation_long <- mutation_cluster_data |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(gene_columns),
    names_to = "Gene",
    values_to = "Mutated"
  ) |>
  dplyr::mutate(
    Mutated = suppressWarnings(as.numeric(as.character(Mutated)))
  )

mutation_cluster_sizes <- mutation_cluster_data |>
  dplyr::distinct(PatID, cluster) |>
  dplyr::count(cluster, name = "cluster_size")

# Number of unique patients actually used in the gene-frequency plot.
gene_frequency_n <- mutation_cluster_data |>
  dplyr::summarise(
    n = dplyr::n_distinct(PatID)
  ) |>
  dplyr::pull(n)

gene_cluster_labels <- stats::setNames(
  paste0(
    "Cluster ",
    mutation_cluster_sizes$cluster,
    " (n = ",
    mutation_cluster_sizes$cluster_size,
    ")"
  ),
  as.character(mutation_cluster_sizes$cluster)
)

top_mutated_genes <- mutation_long |>
  dplyr::filter(Mutated == 1) |>
  dplyr::count(cluster, Gene, name = "n_mutated") |>
  dplyr::left_join(mutation_cluster_sizes, by = "cluster") |>
  dplyr::mutate(
    percentage = 100 * n_mutated / cluster_size
  ) |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(
    order_by = n_mutated,
    n = TOP_N_GENES,
    with_ties = FALSE
  ) |>
  dplyr::mutate(
    Gene_plot = tidytext::reorder_within(
      Gene,
      n_mutated,
      cluster
    ),
    label = paste0(
      n_mutated,
      " (",
      round(percentage, 1),
      "%)"
    )
  ) |>
  dplyr::ungroup()


gene_frequency_plot <- ggplot2::ggplot(
  top_mutated_genes,
  ggplot2::aes(
    x = Gene_plot,
    y = n_mutated,
    fill = factor(cluster)
  )
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::geom_text(
    ggplot2::aes(label = label),
    hjust = -0.1,
    size = sz(2.7)              # geom_text size is in mm, not pt
  ) +
  ggplot2::coord_flip(clip = "off") +
  ggplot2::facet_wrap(
    ~cluster,
    scales = "free_y",
    labeller = ggplot2::as_labeller(gene_cluster_labels)
  ) +
  tidytext::scale_x_reordered() +
  ggplot2::scale_fill_manual(
    values = CLUSTER_PALETTE,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.30 * FONT_SCALE))
  ) +
  ggplot2::labs(
    title = paste0(
      "Top mutated genes by cluster: ",
      NETWORK_NAME,
      ", alpha = ",
      ALPHA_VALUE,
      ", K = ",
      K_VALUE
    ),
    subtitle = paste0(
      "Patients included: n = ",
      gene_frequency_n
    ),
    x = "Hugo symbol",
    y = "Number of mutated patients",
    fill = "Cluster"
  ) +
  ggplot2::theme_minimal(base_size = sz(12)) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      hjust = 0.5,
      face = "bold",
      size = sz(16)
    ),
    plot.subtitle = ggplot2::element_text(
      hjust = 0.5,
      face = "bold",
      size = sz(13),
      margin = ggplot2::margin(b = 8)
    ),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = sz(13)
    ),
    axis.title   = ggplot2::element_text(face = "bold", size = sz(13)),
    axis.text.x  = ggplot2::element_text(size = sz(11), colour = "black"),
    axis.text.y  = ggplot2::element_text(size = sz(10), colour = "black"),
    legend.title = ggplot2::element_text(face = "bold", size = sz(12)),
    legend.text  = ggplot2::element_text(size = sz(11)),
    plot.margin = ggplot2::margin(5.5, 35 * FONT_SCALE, 5.5, 5.5)
  )


gene_frequency_output <- file.path(
  OUTPUT_DIR,
  paste0("Gene_Freq_", CONFIG_TAG, ".png")
)

ggplot2::ggsave(
  filename = gene_frequency_output,
  plot = gene_frequency_plot,
  width = 12.5,
  height = 10,
  units = "in",
  dpi = 600,
  bg = "white"
)

message("Saved: ", gene_frequency_output)



# EPS
gene_frequency_output_eps <- file.path(
  OUTPUT_DIR,
  paste0("Gene_Freq_", CONFIG_TAG, ".eps")
)

ggplot2::ggsave(
  filename = gene_frequency_output_eps,
  plot = gene_frequency_plot,
  width = 12.5,
  height = 10,
  units = "in",
  dpi = 600,
  device = cairo_ps,
  bg = "white"
)

message("Saved: ", gene_frequency_output_eps)

# =============================================================================
# STEP 6: FIGURE 1C -- KAPLAN-MEIER: SURVIVAL PREP + LOG-RANK
# =============================================================================
message("\n[3/4] Running Kaplan-Meier and log-rank analyses...")

clinical <- readr::read_csv(
  CLINICAL_FILE,
  show_col_types = FALSE,
  progress = FALSE)

clinical_id_column <- detect_id_column(
  clinical,
  candidates = c("PatID", "PatientID", "Patient_ID", "...1"),
  file_label = CLINICAL_FILE)

if (clinical_id_column != "PatID") {
  clinical <- clinical |>
    dplyr::rename(
      PatID = dplyr::all_of(clinical_id_column))}

clinical <- clinical |>
  dplyr::mutate(
    PatID = trimws(as.character(PatID)))

if (anyDuplicated(clinical$PatID)) {
  duplicated_ids <- unique(
    clinical$PatID[duplicated(clinical$PatID)])
  
  stop(
    "Combined_clinical.csv contains duplicated PatID values. Examples: ",
    paste(utils::head(duplicated_ids, 10L), collapse = ", "))}


required_survival_columns <- c(
  "OS_STATUS",
  "OS_MONTHS")

missing_survival_columns <- setdiff(
  required_survival_columns,
  names(clinical)
)

if (length(missing_survival_columns) > 0L) {
  stop(
    "Combined_clinical.csv is missing survival columns: ",
    paste(missing_survival_columns, collapse = ", ")
  )
}

survival_data <- clusters |>
  dplyr::left_join(
    clinical |>
      dplyr::select(
        PatID,
        OS_STATUS,
        OS_MONTHS
      ),
    by = "PatID"
  ) |>
  dplyr::mutate(
    OS_MONTHS = suppressWarnings(
      as.numeric(as.character(OS_MONTHS))
    ),
    OS_EVENT = normalise_os_event(OS_STATUS),
    Cluster = factor(
      cluster,
      levels = as.character(seq_len(K_VALUE)),
      labels = paste0(
        "Cluster ",
        seq_len(K_VALUE)
      )
    )
  ) |>
  dplyr::filter(
    !is.na(OS_MONTHS),
    !is.na(OS_EVENT),
    !is.na(Cluster),
    OS_MONTHS >= 0
  ) |>
  droplevels()


survival_merge_summary <- tibble::tibble(
  metric = c(
    "clustered_patients",
    "clinical_patients",
    "matched_cluster_and_clinical",
    "valid_survival_patients",
    "observed_deaths"
  ),
  value = c(
    nrow(clusters),
    nrow(clinical),
    nrow(dplyr::inner_join(clusters, clinical, by = "PatID")),
    nrow(survival_data),
    sum(survival_data$OS_EVENT)
  )
)



if (nrow(survival_data) == 0L) {
  stop(
    "No valid survival rows remain after matching PatientID/PatID and ",
    "parsing OS_MONTHS/OS_STATUS."
  )
}

if (dplyr::n_distinct(survival_data$Cluster) < 2L) {
  stop("Fewer than two clusters have valid survival data.")
}

if (sum(survival_data$OS_EVENT) == 0L) {
  stop("No death events were detected in OS_STATUS.")
}





# Number of unique patients actually used in the Kaplan-Meier plot.
km_n <- survival_data |>
  dplyr::summarise(
    n = dplyr::n_distinct(PatID)
  ) |>
  dplyr::pull(n)

km_fit <- survival::survfit(
  survival::Surv(
    OS_MONTHS,
    OS_EVENT
  ) ~ Cluster,
  data = survival_data
)

global_logrank <- survival::survdiff(
  survival::Surv(
    OS_MONTHS,
    OS_EVENT
  ) ~ Cluster,
  data = survival_data
)

global_logrank_df <- length(global_logrank$n) - 1L
global_logrank_p <- stats::pchisq(
  global_logrank$chisq,
  df = global_logrank_df,
  lower.tail = FALSE
)

global_logrank_results <- tibble::tibble(
  network = NETWORK_NAME,
  alpha = ALPHA_VALUE,
  K = K_VALUE,
  n_patients = nrow(survival_data),
  n_events = sum(survival_data$OS_EVENT),
  chisq = unname(global_logrank$chisq),
  degrees_of_freedom = global_logrank_df,
  p_value = global_logrank_p,
  significance = significance_stars(global_logrank_p)
)



pairwise_logrank_object <- tryCatch(
  survminer::pairwise_survdiff(
    survival::Surv(
      OS_MONTHS,
      OS_EVENT
    ) ~ Cluster,
    data = survival_data,
    p.adjust.method = "BH"
  ),
  error = function(error_condition) {
    warning(
      "Pairwise log-rank testing failed: ",
      conditionMessage(error_condition)
    )
    NULL
  }
)

if (is.null(pairwise_logrank_object)) {
  pairwise_logrank_results <- tibble::tibble(
    cluster_1 = character(),
    cluster_2 = character(),
    comparison = character(),
    p_adj_BH = numeric(),
    significance = character()
  )
} else {
  pairwise_logrank_results <- as.data.frame(
    as.table(pairwise_logrank_object$p.value),
    stringsAsFactors = FALSE
  ) |>
    dplyr::transmute(
      cluster_1 = as.character(Var1),
      cluster_2 = as.character(Var2),
      p_adj_BH = as.numeric(Freq)
    ) |>
    dplyr::filter(!is.na(p_adj_BH)) |>
    dplyr::mutate(
      comparison = paste0(
        cluster_1,
        " vs ",
        cluster_2
      ),
      significance = significance_stars(p_adj_BH)
    ) |>
    dplyr::arrange(p_adj_BH)
}


global_logrank_label <- paste0(
  "Global log-rank p ",
  format_pvalue(global_logrank_p),
  " ",
  significance_stars(global_logrank_p)
)

significant_pairwise_results <- pairwise_logrank_results |>
  dplyr::filter(p_adj_BH < 0.05) |>
  dplyr::slice_head(n = MAX_PAIRWISE_LABELS) |>
  dplyr::mutate(
    plot_label = paste0(
      comparison,
      ": q ",
      format_pvalue(p_adj_BH),
      " ",
      significance
    )
  )

hidden_pairwise_count <- max(
  0L,
  sum(
    pairwise_logrank_results$p_adj_BH < 0.05,
    na.rm = TRUE
  ) - nrow(significant_pairwise_results)
)

pairwise_annotation_text <- if (
  nrow(pairwise_logrank_results) == 0L
) {
  "Pairwise log-rank tests:\nNot available"
} else if (
  nrow(significant_pairwise_results) == 0L
) {
  "Pairwise log-rank tests (BH):\nNo significant comparisons"
} else {
  paste0(
    "Significant pairwise log-rank tests (BH):\n",
    paste(
      significant_pairwise_results$plot_label,
      collapse = "\n"
    ),
    if (hidden_pairwise_count > 0L) {
      paste0(
        "\n+",
        hidden_pairwise_count,
        " additional; see CSV"
      )
    } else {
      ""
    }
  )
}





# =============================================================================
# STEP 7: FIGURE 1C -- PER-CLUSTER CLINICAL TESTS (for KM annotation)
# =============================================================================


message("\n[4/4] Running clinical enrichment tests...")

clinical_cluster_data <- clinical |>
  dplyr::inner_join(clusters, by = "PatID")

matched_clinical_output <- file.path(
  OUTPUT_DIR,
  paste0("matched_clinical_clusters_", CONFIG_TAG, ".csv")
)


available_categorical_vars <- intersect(CATEGORICAL_VARS, names(clinical_cluster_data))
available_continuous_vars  <- intersect(CONTINUOUS_VARS,  names(clinical_cluster_data))

missing_requested_vars <- tibble::tibble(
  variable = c(
    setdiff(CATEGORICAL_VARS, names(clinical_cluster_data)),
    setdiff(CONTINUOUS_VARS,  names(clinical_cluster_data))
  ),
  requested_type = c(
    rep("categorical", length(setdiff(CATEGORICAL_VARS, names(clinical_cluster_data)))),
    rep("continuous",  length(setdiff(CONTINUOUS_VARS,  names(clinical_cluster_data))))
  )
)


cluster_ids <- sort(unique(clusters$cluster))

continuous_results <- purrr::map_dfr(cluster_ids, function(cluster_id) {
  purrr::map_dfr(available_continuous_vars, function(variable_name) {
    test_continuous_one_cluster(clinical_cluster_data, cluster_id, variable_name)
  })
})

categorical_results <- purrr::map_dfr(cluster_ids, function(cluster_id) {
  purrr::map_dfr(available_categorical_vars, function(variable_name) {
    test_categorical_one_cluster(clinical_cluster_data, cluster_id, variable_name)
  })
})

clinical_test_results <- dplyr::bind_rows(continuous_results, categorical_results)

if (nrow(clinical_test_results) == 0L) {
  clinical_test_results <- tibble::tibble(
    cluster = character(), variable = character(), variable_type = character(),
    level = character(), test = character(), n_cluster = integer(), n_other = integer(),
    summary_cluster = character(), summary_other = character(),
    estimate_cluster = numeric(), estimate_other = numeric(),
    effect_direction = character(), p_value = numeric(), global_p_value = numeric(),
    p_adj_BH = numeric(), significant_BH_0_05 = logical()
  )
} else {
  clinical_test_results <- clinical_test_results |>
    dplyr::mutate(
      p_adj_BH = stats::p.adjust(p_value, method = "BH"),
      significant_BH_0_05 = (!is.na(p_adj_BH) & p_adj_BH < 0.05)
    ) |>
    dplyr::arrange(
      p_adj_BH, p_value,
      suppressWarnings(as.integer(cluster)), variable, level
    )
}

clinical_tests_output <- file.path(
  OUTPUT_DIR, paste0("clinical_tests_", CONFIG_TAG, ".csv")
)


significant_clinical_output <- file.path(
  OUTPUT_DIR, paste0("clinical_tests_significant_BH_", CONFIG_TAG, ".csv")
)


# -----------------------------------------------------------------------------
# Clinical annotations for the KM plot.
#
# These are curated manually (one line per cluster) rather than generated from
# the enrichment tests above. The statistical tests still run and are written
# out to CSV; only the on-plot text is hand-picked, so it stays short and
# readable. Arrows follow the plot caption: \u2191 = enriched/higher,
# \u2193 = depleted/lower.
# -----------------------------------------------------------------------------

MANUAL_CLINICAL_LABELS <- tibble::tribble(
  ~cluster, ~label,
  "1", "Large duct \u2191",
  "2", "MSI \u2191",
  "3", "MSS \u2191, CA 19-9 \u2193",
  "4", "Bao: Metabolism, Martin-Serrano: Hepatic Stem-like",
  "5", "MSS \u2191, Localised/resectable \u2193",
  "6", "MSI \u2191, Moderately differentiated"
)


# =============================================================================
# STEP 8: FIGURE 1C -- KAPLAN-MEIER PLOT
# =============================================================================


present_cluster_labels  <- levels(survival_data$Cluster)
present_cluster_numbers <- sub("Cluster ", "", present_cluster_labels, fixed = TRUE)
survival_palette        <- unname(CLUSTER_PALETTE[present_cluster_numbers])

# Keep only labels for clusters that are actually present in the fit, ordered
# numerically, and place them as an evenly spaced stack in the upper-right.
clinical_annotations <- MANUAL_CLINICAL_LABELS |>
  dplyr::filter(cluster %in% present_cluster_numbers) |>
  dplyr::arrange(suppressWarnings(as.integer(cluster))) |>
  dplyr::mutate(
    x = KM_XLIM[[1]] + 0.30 * diff(KM_XLIM),
    y = seq(from = 0.97, by = -0.085 * FONT_SCALE, length.out = dplyr::n())
  )

km_plot_object <- survminer::ggsurvplot(
  fit = km_fit,
  data = survival_data,
  risk.table = TRUE,
  risk.table.height = 0.24,
  risk.table.title = "Number at risk",
  risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE,
  pval = global_logrank_label,
  pval.coord = c(KM_XLIM[[1]] + 0.01 * diff(KM_XLIM), 0.02),
  pval.size = sz(5),
  pval.method = FALSE,
  conf.int = FALSE,
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3,
  size = 1,
  fontsize = sz(4.5),           # numbers inside the risk table
  surv.median.line = "none",
  palette = survival_palette,
  legend.title = "Cluster",
  legend.labs = present_cluster_labels,
  legend = "right",
  xlab = "Overall survival (months)",
  ylab = "Overall survival probability",
  xlim = KM_XLIM,
  break.time.by = KM_TIME_BREAK,
  break.y.by = 0.25,
  ylim = c(0, 1),
  ggtheme = ggplot2::theme_classic(base_size = sz(15)),
  tables.theme = survminer::theme_cleantable(base_size = sz(12)),
  title = paste0(
    "Kaplan-Meier overall survival: ", NETWORK_NAME,
    ", alpha = ", ALPHA_VALUE, ", K = ", K_VALUE,
    "\nPatients included: n = ", km_n
  )
)

km_plot_object$plot <- km_plot_object$plot +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(hjust = 0.5, face = "bold", size = sz(17)),
    axis.title       = ggplot2::element_text(face = "bold", size = sz(14)),
    axis.text        = ggplot2::element_text(size = sz(12), colour = "black"),
    legend.title     = ggplot2::element_text(face = "bold", size = sz(12)),
    legend.text      = ggplot2::element_text(size = sz(11)),
    legend.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.margin      = ggplot2::margin(t = 10, r = 20, b = 5, l = 10)
  )

km_annotated_plot <- km_plot_object$plot

if (isTRUE(SHOW_PAIRWISE_ON_PLOT)) {
  km_annotated_plot <- km_annotated_plot +
    ggplot2::annotate(
      "text",
      x = KM_XLIM[[1]] + 0.60 * diff(KM_XLIM),
      y = 0.97,
      label = pairwise_annotation_text,
      hjust = 0, vjust = 1, size = sz(3.1), lineheight = 1.15, colour = "black"
    )
}

# Manual clinical annotations: one bold, colour-matched line per cluster.
if (isTRUE(SHOW_CLINICAL_ON_PLOT) && nrow(clinical_annotations) > 0L) {
  for (annotation_index in seq_len(nrow(clinical_annotations))) {
    cluster_id <- clinical_annotations$cluster[annotation_index]
    
    annotation_colour <- unname(CLUSTER_PALETTE[cluster_id])
    if (length(annotation_colour) == 0L || is.na(annotation_colour)) {
      annotation_colour <- "black"
    }
    
    km_annotated_plot <- km_annotated_plot +
      ggplot2::annotate(
        "text",
        x = clinical_annotations$x[annotation_index],
        y = clinical_annotations$y[annotation_index],
        label = paste0(
          "Cluster ", cluster_id, ": ",
          clinical_annotations$label[annotation_index]
        ),
        hjust = 0, vjust = 1,
        size = sz(4.6), lineheight = 1.15, fontface = "bold",
        colour = annotation_colour
      )
  }
}

km_annotated_plot <- km_annotated_plot +
  ggplot2::labs(
    caption = paste0(
      "\u2191 enriched/higher; \u2193 depleted/lower. ",
      "* q<0.05; ** q<0.01; *** q<0.001; **** q<0.0001."
    )
  ) +
  ggplot2::theme(
    plot.caption = ggplot2::element_text(hjust = 0, size = sz(10), margin = ggplot2::margin(t = 8))
  )

km_plot_object$table <- km_plot_object$table +
  ggplot2::theme(
    plot.title   = ggplot2::element_text(hjust = 0, face = "bold", size = sz(13)),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    axis.text.x  = ggplot2::element_text(size = sz(11), colour = "black"),
    axis.text.y  = ggplot2::element_text(size = sz(11), face = "bold"),
    plot.margin  = ggplot2::margin(t = 0, r = 20, b = 5, l = 10)
  )

combined_km_plot <- cowplot::plot_grid(
  km_annotated_plot,
  km_plot_object$table,
  ncol = 1, align = "v", axis = "lr", rel_heights = c(3.4, 1)
)

km_output <- file.path(
  OUTPUT_DIR, paste0("KM_with_statistical_significance_", CONFIG_TAG, ".png")
)

ggplot2::ggsave(
  filename = km_output,
  plot = combined_km_plot,
  width = 13, height = 9.5, units = "in", dpi = 600, bg = "white"
)

message("Saved: ", km_output)
message("Saved: ", clinical_tests_output)


####################################################################################
#save in eps
####################################################################################

km_output <- file.path(
  OUTPUT_DIR, paste0("KM_with_statistical_significance_", CONFIG_TAG, ".eps")
)

ggplot2::ggsave(
  filename = km_output,
  plot     = combined_km_plot,
  width    = 13, height = 9.5, units = "in",
  device   = grDevices::cairo_ps,   # cairo PostScript: embeds fonts, keeps the ↑/↓ glyphs
  fallback_resolution = 600,        # DPI for any rasterized elements
  bg       = "white"
)

message("Saved: ", km_output)
message("Saved: ", clinical_tests_output)
message("\nAnalysis complete. All outputs are in:\n", OUTPUT_DIR)

####################################################################################################
####################################################################################################

