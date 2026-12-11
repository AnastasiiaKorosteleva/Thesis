#!/usr/bin/env Rscript
# =============================================================================
# add_idh1_response.R
#
# Adds an `IDH1_response` column (responder / non_responder) to the combined
# clinical file, so run_multinbs.py can test cluster-vs-IDH1-response
# enrichment (Fisher exact) automatically.
#
# Source of truth for the response label:
#   IDH1/IDH1_BTC_selected_collapsed.xlsx
#     - "Study ID"                              e.g. sample_87
#     - "Type of best response (SD, PR, CR, PD)_respect"   RECIST: CR/PR/SD/PD
#
# Classification (matches the DESeq2 "PD vs DiseaseControl" grouping):
#   PD            -> "progressive disease"
#   CR / PR / SD  -> "disease control"
#
# ID mapping:  sample_87  ->  LBR-0087   (zero-padded to 4 digits)
# LBR ids join directly to the clinical `PatID` column.
#
# Patients in the xlsx that are not present in the clinical file (no RNA /
# not in the cohort) are reported and skipped automatically.
#
# USAGE (from the code/ folder):
#     Rscript add_idh1_response.R
#
# Optional overrides (positional):
#     Rscript add_idh1_response.R <clinical_in> <idh1_xlsx> <clinical_out>
# =============================================================================

suppressWarnings(suppressMessages({
  library(readxl)
}))

# ---- Paths ------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Absolute paths on the server (edit these two lines if the project moves).
# Hardcoded on purpose: auto-detecting the script dir is unreliable when the
# file is run via source()/reticulate rather than `Rscript <file>`.
project_root <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS"
main_root    <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main"

# Layout:
#   <project_root>/code/add_idh1_response.R      <- this script
#   <project_root>/Data/Combined_clinical.csv
#   <main_root>/IDH1/IDH1_BTC_selected_collapsed.xlsx
clinical_in  <- if (length(args) >= 1) args[1] else
  file.path(project_root, "Data", "Combined_clinical.csv")
idh1_xlsx    <- if (length(args) >= 2) args[2] else
  file.path(main_root, "IDH1", "IDH1_BTC_selected_collapsed.xlsx")
clinical_out <- if (length(args) >= 3) args[3] else
  file.path(project_root, "Data", "Combined_clinical_IDH1.csv")

cat("Clinical in :", clinical_in,  "\n")
cat("IDH1 xlsx   :", idh1_xlsx,    "\n")
cat("Clinical out:", clinical_out, "\n\n")

stopifnot(file.exists(clinical_in), file.exists(idh1_xlsx))

# ---- Read the IDH1 response table -------------------------------------------
idh1 <- as.data.frame(read_excel(idh1_xlsx))

# Identify columns robustly (names contain special characters).
id_col   <- names(idh1)[1]                                  # "Study ID"
resp_col <- grep("best response", names(idh1),
                 ignore.case = TRUE, value = TRUE)[1]
if (is.na(resp_col))
  stop("Could not find a 'best response' column in ", idh1_xlsx)

idh1 <- idh1[, c(id_col, resp_col)]
names(idh1) <- c("sample", "recist")
idh1 <- unique(idh1[!is.na(idh1$sample), ])

# sample_87 -> LBR-0087
num <- as.integer(gsub("\\D", "", idh1$sample))
idh1$PatID <- sprintf("LBR-%04d", num)

# RECIST -> responder / non_responder
recist <- toupper(trimws(as.character(idh1$recist)))
idh1$IDH1_response <- ifelse(recist == "PD", "progressive disease",
                             ifelse(recist %in% c("CR", "PR", "SD"), "disease control", NA))
idh1 <- idh1[!is.na(idh1$IDH1_response), ]

# Collapse any duplicate PatID (keep one; warn if labels disagree).
dup <- idh1$PatID[duplicated(idh1$PatID)]
if (length(dup)) {
  for (p in unique(dup)) {
    labs <- unique(idh1$IDH1_response[idh1$PatID == p])
    if (length(labs) > 1)
      warning("Conflicting response labels for ", p, ": ",
              paste(labs, collapse = "/"))
  }
}
idh1 <- idh1[!duplicated(idh1$PatID), c("PatID", "recist", "IDH1_response")]

cat("IDH1 patients in xlsx:", nrow(idh1), "\n")
print(idh1, row.names = FALSE)

# ---- Read clinical and join -------------------------------------------------
clin <- read.csv(clinical_in, check.names = FALSE,
                 stringsAsFactors = FALSE)
pat_col <- names(clin)[1]                 # first column is the patient ID
cat("\nClinical rows:", nrow(clin),
    "| patient-ID column:", pat_col, "\n")

resp_vec <- idh1$IDH1_response[match(clin[[pat_col]], idh1$PatID)]
clin$IDH1_response <- resp_vec

matched   <- idh1$PatID[idh1$PatID %in% clin[[pat_col]]]
unmatched <- idh1$PatID[!idh1$PatID %in% clin[[pat_col]]]

cat("\nMatched to clinical:", length(matched), "of", nrow(idh1), "\n")
cat("  disease control    :", sum(clin$IDH1_response == "disease control",
                                  na.rm = TRUE), "\n")
cat("  progressive disease:", sum(clin$IDH1_response == "progressive disease",
                                  na.rm = TRUE), "\n")
if (length(unmatched))
  cat("  NOT in clinical (skipped):",
      paste(unmatched, collapse = ", "), "\n")

# ---- Write ------------------------------------------------------------------
write.csv(clin, clinical_out, row.names = FALSE)
cat("\nWrote ->", clinical_out, "\n")
cat("New column 'IDH1_response' added (", ncol(clin), "columns total ).\n")
