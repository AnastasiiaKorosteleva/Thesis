# =============================================================================
# Figure 2A  --  Oncoplot of top altered genes per molecular cluster (non-FMI)
#
# Self-sufficient split from the original Figures_1&2/code/Figure_1.R.
# Linear, top-to-bottom. CN1 absolute paths are defined in STEP 0.
# Run on CN1 with:  Rscript Figure_2A.R
#
# Output (written to OUTPUT_DIR = .../DNA_paper/Figure_1/):
#   Oncoplot_non_FMI_<TAG>.png / .pdf  + mutation-frequency CSVs
# =============================================================================



# =============================================================================
# STEP 0: PARAMETERS (paths, tags, palette)
# =============================================================================

K_DIR <- paste0(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/")

CLUSTER_FILE <- file.path( K_DIR, "cluster_assignments_alpha_0_5_K_6.csv")

COASSOCIATION_FILE <- file.path(
  K_DIR, "coassociation_matrix_alpha_0_5_K_6.csv")

BINARY_MATRIX_FILE <- file.path(
  K_DIR, "Combined_binary_matrix.csv")
  
CLINICAL_FILE <- file.path( K_DIR,"Combined_clinical.csv")

OUTPUT_DIR <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_2A/"


NETWORK_NAME <- "Combined_ID"
ALPHA_VALUE  <- 0.5
K_VALUE      <- 6
CONFIG_TAG   <- "Combined_ID_alpha_0_5_K6"

TOP_N_GENES <- 20L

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
  "MGMT_STATUS"
)

CONTINUOUS_VARS <- c(
  "AGE", "TMB", "MSI_SCORE", "TUMOR_SIZE", "BMI", "CA19",
  "TUMOR_PURITY", "Estimate.Stroma", "Estimate.Immune", "MANA",
  "CD80", "CD86", "ssGSEA_Score_ECM_genes", "Tumor_percent_CK"
)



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
# STEP 2: HELPER FUNCTIONS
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



# =============================================================================
# STEP 4: LOAD AND NORMALISE CLINICAL DATA (provides PatID + Cohort)
# =============================================================================

clinical <- readr::read_csv(
  CLINICAL_FILE,
  show_col_types = FALSE,
  progress = FALSE
)





clinical_id_column <- detect_id_column(
  clinical,
  candidates = c("PatID", "PatientID", "Patient_ID", "...1"),
  file_label = CLINICAL_FILE
)

if (clinical_id_column != "PatID") {
  clinical <- clinical |>
    dplyr::rename(
      PatID = dplyr::all_of(clinical_id_column)
    )
}

clinical <- clinical |>
  dplyr::mutate(
    PatID = trimws(as.character(PatID))
  )



# =============================================================================
# STEP 5: FIGURE 2A -- ONCOPLOT (non-FMI cohorts)
# =============================================================================


# -----------------------------------------------------------------------------
# 5.1 PACKAGE, OBJECT, AND INPUT CHECKS
# -----------------------------------------------------------------------------

oncoplot_packages <- c(
  "readr", "dplyr", "tidyr", "tibble",
  "ComplexHeatmap", "circlize", "grid"
)

missing_oncoplot_packages <- oncoplot_packages[
  !vapply(
    oncoplot_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_oncoplot_packages) > 0L) {
  stop(
    "Install the following R packages before creating the oncoplot:\n  ",
    paste(missing_oncoplot_packages, collapse = ", ")
  )
}


required_oncoplot_objects <- c(
  "clinical",
  "clusters",
  "OUTPUT_DIR",
  "CONFIG_TAG"
)

missing_oncoplot_objects <- required_oncoplot_objects[
  !vapply(required_oncoplot_objects, exists, logical(1), inherits = TRUE)
]

if (length(missing_oncoplot_objects) > 0L) {
  stop(
    "The oncoplot block must be appended after the main analysis. ",
    "Missing objects: ",
    paste(missing_oncoplot_objects, collapse = ", ")
  )
}

if (!all(c("PatID", "cluster") %in% names(clusters))) {
  stop("The object 'clusters' must contain PatID and cluster columns.")
}

if (!all(c("PatID", "Cohort") %in% names(clinical))) {
  stop("The object 'clinical' must contain PatID and Cohort columns.")
}

ONCOPLOT_MUTATION_RDS <- paste0(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/combined.rds")

if (!file.exists(ONCOPLOT_MUTATION_RDS)) {
  stop("Mutation RDS file does not exist: ", ONCOPLOT_MUTATION_RDS)
}


N_TOP_ONCOPLOT_GENES <- 35L

ONCOPLOT_PDF <- file.path(
  OUTPUT_DIR,
  paste0("Oncoplot_non_FMI_", CONFIG_TAG, ".pdf")
)

ONCOPLOT_PNG <- file.path(
  OUTPUT_DIR,
  paste0("Oncoplot_non_FMI_", CONFIG_TAG, ".png"))




# -----------------------------------------------------------------------------
# 5.2 HELPERS
# -----------------------------------------------------------------------------

normalise_missing_annotation <- function(values) {
  values <- trimws(as.character(values))
  values[is.na(values) | values == ""] <- "Unknown"
  values
}

make_annotation_colours <- function(values, preferred_colours) {
  observed_values <- unique(as.character(values))
  observed_values <- observed_values[
    !is.na(observed_values) & observed_values != ""
  ]
  
  preferred_present <- preferred_colours[
    names(preferred_colours) %in% observed_values
  ]
  
  missing_values <- setdiff(
    observed_values,
    names(preferred_present)
  )
  
  if (length(missing_values) > 0L) {
    fallback_colours <- stats::setNames(
      grDevices::hcl.colors(
        length(missing_values),
        palette = "Dark 3"
      ),
      missing_values
    )
  } else {
    fallback_colours <- character()
  }
  
  c(preferred_present, fallback_colours)
}

normalise_variant_class <- function(values) {
  values <- trimws(as.character(values))
  
  dplyr::case_when(
    is.na(values) | values == "" ~ "Unknown",
    
    values %in% c(
      "Frame_Shift_Del",
      "Frame_Shift_Ins",
      "Frameshift",
      "FRAME_SHIFT_DEL",
      "FRAME_SHIFT_INS"
    ) ~ "Frameshift",
    
    values %in% c(
      "In_Frame_Del",
      "In_Frame_Ins",
      "In_Frame_INDEL",
      "IN_FRAME_DEL",
      "IN_FRAME_INS"
    ) ~ "In_Frame_INDEL",
    
    values %in% c(
      "DEL",
      "Deletion",
      "DELETION",
      "Homozygous_Deletion"
    ) ~ "Deletion",
    
    values %in% c(
      "AMP",
      "Amplification",
      "AMPLIFICATION"
    ) ~ "Amplification",
    
    values %in% c(
      "SPLICE_SITE",
      "Splice_Site",
      "Splice Site"
    ) ~ "Splice_Site",
    
    values %in% c(
      "Missense",
      "MISSENSE",
      "Missense_Mutation"
    ) ~ "Missense_Mutation",
    
    values %in% c(
      "Nonsense",
      "NONSENSE",
      "Nonsense_Mutation"
    ) ~ "Nonsense_Mutation",
    
    values %in% c(
      "NONSTOP",
      "Nonstop_Mutation"
    ) ~ "Nonstop_Mutation",
    
    values %in% c(
      "Fusion",
      "FUSION"
    ) ~ "Fusion",
    
    values %in% c(
      "Rearrangement",
      "REARRANGEMENT"
    ) ~ "Rearrangement",
    
    values %in% c(
      "Translocation_Breakpoint",
      "TRANSLOCATION_BREAKPOINT"
    ) ~ "Translocation_Breakpoint",
    
    values %in% c(
      "Loss",
      "LOSS"
    ) ~ "Loss",
    
    values %in% c(
      "Truncation",
      "TRUNCATION"
    ) ~ "Truncation",
    
    values %in% c(
      "Duplication",
      "DUPLICATION"
    ) ~ "Duplication",
    
    values %in% c(
      "5'Flank",
      "5'Flank_Mutation"
    ) ~ "5'Flank",
    
    values == "Unknown" ~ "Unknown",
    TRUE ~ "Other"
  )
}

# -----------------------------------------------------------------------------
# 5.3 PREPARE NON-FMI CLINICAL ANNOTATION
# -----------------------------------------------------------------------------

annotation_columns <- c(
  "PatID",
  "Cohort",
  "Gender",
  "TMB_status",
  "MSI"
)

# 
clinical <- read_csv(CLINICAL_FILE)

# #problem samples


# # IDs in clusters but NOT in clinical
setdiff(clusters$PatID, clinical$PatID)

clusters$PatID[clusters$PatID == "D6R9UW"] <- "C_D6R9UW"
clusters$PatID[clusters$PatID == "TKX8RH"] <- "C_TKX8RH"


clinical_for_oncoplot <- clinical |>
  dplyr::select(
    PatID,
    dplyr::any_of(setdiff(annotation_columns, "PatID"))
  )

for (
  missing_column in setdiff(
    annotation_columns,
    names(clinical_for_oncoplot)
  )
) {
  clinical_for_oncoplot[[missing_column]] <- NA_character_
}

cluster_map <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_TERT",
  "3" = "IDH1_ARID1A",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_PBRM1"
)

cluster_order <- unname(cluster_map)

full_anno_df <- clinical_for_oncoplot |>
  dplyr::inner_join(
    clusters |>
      dplyr::select(PatID, cluster) |>
      dplyr::distinct(),
    by = "PatID"
  ) |>
  dplyr::mutate(
    PatID = trimws(as.character(PatID)),
    cluster = trimws(as.character(cluster)),
    Cohort = normalise_missing_annotation(Cohort),
    Gender = normalise_missing_annotation(Gender),
    TMB_status = normalise_missing_annotation(TMB_status),
    MSI = normalise_missing_annotation(MSI)
  ) |>
  dplyr::filter(toupper(Cohort) != "FMI") |>
  dplyr::mutate(
    Cluster = unname(cluster_map[cluster])
  )

dim(full_anno_df)
#722   7

if (nrow(full_anno_df) == 0L) {
  stop("No clustered non-FMI patients remain for the oncoplot.")
}

if (anyNA(full_anno_df$Cluster)) {
  unmapped_clusters <- sort(
    unique(full_anno_df$cluster[is.na(full_anno_df$Cluster)])
  )
  
  stop(
    "The following cluster labels are missing from cluster_map: ",
    paste(unmapped_clusters, collapse = ", ")
  )
}

if (anyDuplicated(full_anno_df$PatID)) {
  duplicated_oncoplot_ids <- unique(
    full_anno_df$PatID[duplicated(full_anno_df$PatID)]
  )
  
  stop(
    "Duplicated patient IDs in non-FMI oncoplot annotation. Examples: ",
    paste(utils::head(duplicated_oncoplot_ids, 10L), collapse = ", ")
  )
}

full_anno_df <- full_anno_df |>
  dplyr::mutate(
    Cluster = factor(Cluster, levels = cluster_order)
  )

non_fmi_sample_ids <- full_anno_df$PatID

# Number of unique patients actually displayed in the non-FMI oncoplot.
oncoplot_n <- dplyr::n_distinct(non_fmi_sample_ids)

if (any(toupper(as.character(full_anno_df$Cohort)) == "FMI")) {
  stop("Internal error: FMI samples remain in the oncoplot annotation.")
}

message(
  "Non-FMI clustered patients selected for display: ",
  length(non_fmi_sample_ids)
)
#Non-FMI clustered patients selected for display: 722
message("Displayed patients by cohort:")
print(table(full_anno_df$Cohort, useNA = "ifany"))
# 
# Canada Hanover Harvard     MSK 
# 86     130      60     446 

message("Displayed patients by cluster:")
print(table(full_anno_df$Cluster, useNA = "ifany"))

# -----------------------------------------------------------------------------
# 5.4 LOAD AND NORMALISE NON-FMI MUTATION DATA
# -----------------------------------------------------------------------------

combined_mutations <- readRDS(ONCOPLOT_MUTATION_RDS)

required_mutation_columns <- c(
  "Tumor_Sample_Barcode",
  "Hugo_Symbol",
  "Variant_Classification"
)

missing_mutation_columns <- setdiff(
  required_mutation_columns,
  names(combined_mutations)
)

if (length(missing_mutation_columns) > 0L) {
  stop(
    "The mutation RDS is missing required columns: ",
    paste(missing_mutation_columns, collapse = ", ")
  )
}

mut_long <- combined_mutations |>
  dplyr::transmute(
    Tumor_Sample_Barcode = trimws(
      as.character(Tumor_Sample_Barcode)
    ),
    Hugo_Symbol = trimws(as.character(Hugo_Symbol)),
    Variant_Classification = normalise_variant_class(
      Variant_Classification
    )
  ) |>
  dplyr::filter(
    Tumor_Sample_Barcode %in% non_fmi_sample_ids,
    !is.na(Hugo_Symbol),
    Hugo_Symbol != ""
  ) |>
  dplyr::distinct(
    Hugo_Symbol,
    Tumor_Sample_Barcode,
    Variant_Classification
  ) |>
  dplyr::group_by(
    Hugo_Symbol,
    Tumor_Sample_Barcode
  ) |>
  dplyr::summarise(
    Variant_Classification = dplyr::if_else(
      dplyr::n_distinct(Variant_Classification) > 1L,
      "Multi_Hit",
      dplyr::first(Variant_Classification)
    ),
    .groups = "drop"
  )

if (nrow(mut_long) == 0L) {
  stop(
    "No mutation records match the clustered non-FMI patients. ",
    "Check patient-ID formatting between combined.rds and clinical data."
  )
}

matched_mutation_patients <- unique(mut_long$Tumor_Sample_Barcode)

message(
  "Non-FMI patients with at least one mutation record: ",
  length(matched_mutation_patients),
  " / ",
  length(non_fmi_sample_ids)
)

# -----------------------------------------------------------------------------
# 5.5 SELECT TOP GENES AND CALCULATE NON-FMI FREQUENCIES
# -----------------------------------------------------------------------------
# The denominator is every displayed clustered non-FMI patient, including
# patients without a mutation in the selected genes.

frequency_denominator <- length(non_fmi_sample_ids)

gene_frequency_table <- mut_long |>
  dplyr::distinct(
    Hugo_Symbol,
    Tumor_Sample_Barcode
  ) |>
  dplyr::count(
    Hugo_Symbol,
    name = "Mutated_Samples"
  ) |>
  dplyr::mutate(
    Total_non_FMI_Samples = frequency_denominator,
    Frequency = Mutated_Samples / Total_non_FMI_Samples,
    Frequency_percent = round(100 * Frequency, 1)
  ) |>
  dplyr::arrange(
    dplyr::desc(Mutated_Samples),
    Hugo_Symbol
  )

if (nrow(gene_frequency_table) == 0L) {
  stop("No genes are available for the non-FMI oncoplot.")
}

top_genes <- gene_frequency_table |>
  dplyr::slice_head(n = N_TOP_ONCOPLOT_GENES) |>
  dplyr::pull(Hugo_Symbol)

message("Top genes selected in the non-FMI cohort:")
print(top_genes)

# -----------------------------------------------------------------------------
# 5.6 BUILD MUTATION MATRIX FOR ALL NON-FMI PATIENTS
# -----------------------------------------------------------------------------

mut_matrix <- matrix(
  "",
  nrow = length(top_genes),
  ncol = length(non_fmi_sample_ids),
  dimnames = list(
    top_genes,
    non_fmi_sample_ids
  )
)

mut_long_top <- mut_long |>
  dplyr::filter(Hugo_Symbol %in% top_genes)

matrix_row_index <- match(
  mut_long_top$Hugo_Symbol,
  rownames(mut_matrix)
)

matrix_column_index <- match(
  mut_long_top$Tumor_Sample_Barcode,
  colnames(mut_matrix)
)

valid_matrix_index <- (
  !is.na(matrix_row_index) &
    !is.na(matrix_column_index)
)

mut_matrix[
  cbind(
    matrix_row_index[valid_matrix_index],
    matrix_column_index[valid_matrix_index]
  )
] <- mut_long_top$Variant_Classification[valid_matrix_index]

storage.mode(mut_matrix) <- "character"

# -----------------------------------------------------------------------------
# 5.7 ORDER PATIENTS WITHIN CLUSTERS
# -----------------------------------------------------------------------------

sample_mutation_count <- colSums(
  !is.na(mut_matrix) & mut_matrix != ""
)

anno_plot_df <- full_anno_df |>
  dplyr::mutate(
    plotted_mutations = as.numeric(
      sample_mutation_count[PatID]
    ),
    plotted_mutations = dplyr::coalesce(
      plotted_mutations,
      0
    )
  ) |>
  dplyr::arrange(
    Cluster,
    dplyr::desc(plotted_mutations),
    PatID
  )

sample_order <- anno_plot_df$PatID

mut_matrix_plot <- mut_matrix[
  ,
  sample_order,
  drop = FALSE
]

anno_plot <- anno_plot_df |>
  dplyr::select(
    PatID,
    Cluster,
    Cohort,
    Gender,
    TMB_status,
    MSI
  ) |>
  tibble::column_to_rownames("PatID")

if (!identical(colnames(mut_matrix_plot), rownames(anno_plot))) {
  stop("Mutation matrix and annotation sample orders do not match.")
}


message(
  "Final non-FMI mutation matrix: ",
  nrow(mut_matrix_plot),
  " genes x ",
  ncol(mut_matrix_plot),
  " patients"
)

# -----------------------------------------------------------------------------
# 5.8 COLOURS
# -----------------------------------------------------------------------------

variant_colours <- c(
  "Missense_Mutation" = "#1f78b4",
  "Nonsense_Mutation" = "#e31a1c",
  "Splice_Site" = "#ff00ff",
  "Frameshift" = "#ff7f00",
  "In_Frame_INDEL" = "#33a02c",
  "Nonstop_Mutation" = "#6a3d9a",
  "Fusion" = "#f781bf",
  "Rearrangement" = "#999999",
  "Translocation_Breakpoint" = "#a6cee3",
  "Amplification" = "#fb9a99",
  "Loss" = "#377eb8",
  "Truncation" = "#b15928",
  "Deletion" = "#fc8d62",
  "Duplication" = "#66c2a5",
  "Multi_Hit" = "#000000",
  "5'Flank" = "#b2df8a",
  "Unknown" = "grey30",
  "Other" = "grey65"
)

cluster_colours <- c(
  "KRAS_TP53" = "red",
  "TP53_TERT" = "#4DAF4A",
  "IDH1_ARID1A" = "#1b9e77",
  "FGFR2_BAP1" = "#377EB8",
  "CDKN2A/B_MTAP" = "#984EA3",
  "ARID1A_PBRM1" = "#e6ab02"
)

cohort_preferred_colours <- c(
  "Canada" = "#4daf4a",
  "Hanover" = "#377eb8",
  "MSK" = "#e41a1c",
  "Harvard" = "yellow",
  "Unknown" = "grey80"
)

gender_preferred_colours <- c(
  "Female" = "#e31a1c",
  "Male" = "#1f78b4",
  "Unknown" = "grey80"
)

tmb_preferred_colours <- c(
  "TMB_high" = "#d73027",
  "TMB_low" = "#4575b4",
  "Unknown" = "grey80"
)

msi_preferred_colours <- c(
  "MSS" = "#4daf4a",
  "MSI" = "#e41a1c",
  "Unknown" = "grey80"
)

cohort_colours <- make_annotation_colours(
  anno_plot$Cohort,
  cohort_preferred_colours
)

gender_colours <- make_annotation_colours(
  anno_plot$Gender,
  gender_preferred_colours
)

tmb_colours <- make_annotation_colours(
  anno_plot$TMB_status,
  tmb_preferred_colours
)

msi_colours <- make_annotation_colours(
  anno_plot$MSI,
  msi_preferred_colours
)

# -----------------------------------------------------------------------------
# 5.9 ROW FREQUENCY ANNOTATION
# -----------------------------------------------------------------------------

frequency_labels <- gene_frequency_table |>
  dplyr::filter(Hugo_Symbol %in% rownames(mut_matrix_plot)) |>
  dplyr::arrange(
    match(Hugo_Symbol, rownames(mut_matrix_plot))
  ) |>
  dplyr::mutate(
    label = paste0(Frequency_percent, "%")
  ) |>
  dplyr::pull(label)

if (length(frequency_labels) != nrow(mut_matrix_plot)) {
  stop("The number of frequency labels does not match the number of genes.")
}

row_annotation <- ComplexHeatmap::rowAnnotation(
  `Frequency\n(non-FMI)` = ComplexHeatmap::anno_text(
    frequency_labels,
    gp = grid::gpar(fontsize = 10),
    just = "right",
    location = 1
  ),
  annotation_name_gp = grid::gpar(fontsize = 10)
)

# -----------------------------------------------------------------------------
# 5.10 TOP ANNOTATION
# -----------------------------------------------------------------------------

top_annotation <- ComplexHeatmap::HeatmapAnnotation(
  Cluster = anno_plot$Cluster,
  Cohort = anno_plot$Cohort,
  Gender = anno_plot$Gender,
  TMB_status = anno_plot$TMB_status,
  MSI = anno_plot$MSI,
  
  col = list(
    Cluster = cluster_colours,
    Cohort = cohort_colours,
    Gender = gender_colours,
    TMB_status = tmb_colours,
    MSI = msi_colours
  ),
  
  na_col = "grey95",
  border = TRUE,
  annotation_name_gp = grid::gpar(fontsize = 10),
  simple_anno_size = grid::unit(0.35, "cm"),
  gap = grid::unit(1, "mm"),
  
  annotation_legend_param = list(
    Cluster = list(title = "Cluster"),
    Cohort = list(title = "Cohort"),
    Gender = list(title = "Gender"),
    TMB_status = list(title = "TMB status"),
    MSI = list(title = "MSI")
  )
)

# -----------------------------------------------------------------------------
# 5.11 ALTERATION LEGEND AND HEATMAP
# -----------------------------------------------------------------------------

values_in_plot <- sort(unique(as.vector(mut_matrix_plot)))
values_in_plot <- values_in_plot[
  !is.na(values_in_plot) & values_in_plot != ""
]

missing_variant_colours <- setdiff(
  values_in_plot,
  names(variant_colours)
)

if (length(missing_variant_colours) > 0L) {
  stop(
    "Mutation classes without colours: ",
    paste(missing_variant_colours, collapse = ", ")
  )
}

alteration_legend <- ComplexHeatmap::Legend(
  labels = values_in_plot,
  legend_gp = grid::gpar(
    fill = variant_colours[values_in_plot]
  ),
  title = "Alteration",
  title_gp = grid::gpar(
    fontsize = 11,
    fontface = "bold"
  ),
  labels_gp = grid::gpar(fontsize = 9),
  ncol = 2
)

base_heatmap_colours <- stats::setNames(
  rep("white", length(c("", values_in_plot))),
  c("", values_in_plot)
)

oncoplot_heatmap <- row_annotation + ComplexHeatmap::Heatmap(
  mut_matrix_plot,
  name = "Alteration",
  col = base_heatmap_colours,
  rect_gp = grid::gpar(
    col = "grey90",
    lwd = 0.25
  ),
  row_names_gp = grid::gpar(fontsize = 12),
  show_column_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = FALSE,
  top_annotation = top_annotation,
  column_split = anno_plot$Cluster,
  cluster_column_slices = FALSE,
  column_gap = grid::unit(3, "mm"),
  border = TRUE,
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    alteration_value <- mut_matrix_plot[i, j]
    
    if (
      !is.na(alteration_value) &&
      alteration_value != "" &&
      alteration_value %in% names(variant_colours)
    ) {
      grid::grid.rect(
        x = x,
        y = y,
        width = width,
        height = height,
        gp = grid::gpar(
          fill = variant_colours[[alteration_value]],
          col = "white",
          lwd = 0.25
        )
      )
    }
  }
)

# -----------------------------------------------------------------------------
# 5.12 DRAW AND SAVE
# -----------------------------------------------------------------------------

oncoplot_title <- paste0(
  "Non-FMI oncoplot: ",
  NETWORK_NAME,
  ", alpha = ",
  ALPHA_VALUE,
  ", K = ",
  K_VALUE,
  "\nPatients included: n = ",
  oncoplot_n
)

pdf_width <- max(
  12,
  min(28, length(sample_order) / 18)
)

plot_height <- 9.5

# Draw in the active graphics device when running interactively.
if (interactive()) {
  ComplexHeatmap::draw(
    oncoplot_heatmap,
    heatmap_legend_list = list(alteration_legend),
    merge_legends = TRUE,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    column_title = oncoplot_title,
    column_title_gp = grid::gpar(
      fontsize = 16,
      fontface = "bold"
    )
  )
}

grDevices::pdf(
  ONCOPLOT_PDF,
  width = pdf_width,
  height = plot_height,
  useDingbats = FALSE
)

ComplexHeatmap::draw(
  oncoplot_heatmap,
  heatmap_legend_list = list(alteration_legend),
  merge_legends = TRUE,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  column_title = oncoplot_title,
  column_title_gp = grid::gpar(
    fontsize = 16,
    fontface = "bold"
  )
)

grDevices::dev.off()

grDevices::png(
  ONCOPLOT_PNG,
  width = pdf_width,
  height = plot_height,
  units = "in",
  res = 600
)

ComplexHeatmap::draw(
  oncoplot_heatmap,
  heatmap_legend_list = list(alteration_legend),
  merge_legends = TRUE,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  column_title = oncoplot_title,
  column_title_gp = grid::gpar(
    fontsize = 16,
    fontface = "bold"
  )
)

grDevices::dev.off()

message("Saved: ", ONCOPLOT_PDF)
message("Saved: ", ONCOPLOT_PNG)
message(
  "Non-FMI oncoplot complete. Outputs are in:\n",
  OUTPUT_DIR
)



# -----------------------------------------------------------------------------
# EPS export — embed the high-res PNG so the N x samples matrix body is a single
# raster, not one vector rectangle per cell. Keeps the EPS small (a plain
# cairo_ps on an oncoplot draws every cell as a path -> multi-GB / won't write).
# -----------------------------------------------------------------------------
ONCOPLOT_EPS <- sub("\\.png$", ".eps", ONCOPLOT_PNG)   # or define your own path

.onco_img <- png::readPNG(ONCOPLOT_PNG)   # reuse the PNG written just above

grDevices::cairo_ps(
  ONCOPLOT_EPS,
  width  = pdf_width,      # same dims as the PNG/PDF so aspect matches
  height = plot_height,
  fallback_resolution = 600,
  bg = "white"
)
grid::grid.newpage()
grid::grid.raster(.onco_img, width = grid::unit(1, "npc"),
                  height = grid::unit(1, "npc"))
grDevices::dev.off()

message("Saved: ", ONCOPLOT_EPS)



cat("\n[DONE] Figure 2A oncoplot written to", OUTPUT_DIR, "\n")
