# =============================================================================
# 00_build_dataset.R
# MultiNBS iCCA -- harmonise RNA, DNA, clinical, cluster, response and mIHC
# into a single analysis object.
#
# Every downstream script (01..07) reads ONLY the object written here.
# To change the clustering used throughout the analysis, edit CLUSTER_CSV.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(readr); library(ggplot2)
})

# ----------------------------- CONFIGURATION ---------------------------------
BASE    <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia"
OUT_RES <- "results"
OUT_FIG <- "figures"

DATA_DIR <- file.path(BASE, "Projects/Main/MultiNBS/Data")
RES_DIR  <- file.path(BASE, "Projects/Main/MultiNBS/results")

EXPR_RDS     <- file.path(BASE, "Projects/Other/GRN_Hanover_Canada",
                          "counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds")

# DNA and clinical are taken from MultiNBS/Data so that both come from the same
# ID namespace. A copy of Combined_binary_matrix.csv also exists under
# Stratification_paper_final/data -- do not mix the two.
DNA_BINARY   <- file.path(DATA_DIR, "Combined_binary_matrix.csv")
CLINICAL_CSV <- file.path(DATA_DIR, "Combined_clinical.csv")

# >>> THE CLUSTERING USED THROUGHOUT <<<
# The beta = 0.80 Ideker GRN1000 HC run behind the deck figures (25/59/29/27/43).
CLUSTER_DIR <- file.path(RES_DIR, "sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct")
CLUSTER_CSV <- file.path(CLUSTER_DIR,
                         "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv")
# If that exact filename differs, fall back to the only *cluster_assignments.csv
# in the directory rather than failing on a name mismatch.
if (!file.exists(CLUSTER_CSV)) {
  hits <- Sys.glob(file.path(CLUSTER_DIR, "*cluster_assignments.csv"))
  if (length(hits) == 1) {
    CLUSTER_CSV <- hits
    message("cluster file resolved by glob: ", basename(CLUSTER_CSV))
  } else if (length(hits) > 1) {
    stop("several *cluster_assignments.csv in ", CLUSTER_DIR, ":\n  ",
         paste(basename(hits), collapse = "\n  "), "\nSet CLUSTER_CSV explicitly.")
  }
}

# Optional inputs -- all three exist on this server, so nothing is skipped.
RESPONSE_CSV  <- file.path(DATA_DIR, "Combined_clinical_IDH1.csv")        # PatID + IDH1_response
PANEL_ONE_RDS <- file.path(BASE, "processed_data/panel_one_raw_data_prop.rds")  # slide-level
PANEL_TWO_RDS <- file.path(BASE, "processed_data/panel_two_raw_data_prop.rds")  # patient-level

# ---- fail early and legibly if a path is wrong ------------------------------
.req <- c(EXPR_RDS = EXPR_RDS, DNA_BINARY = DNA_BINARY,
          CLINICAL_CSV = CLINICAL_CSV, CLUSTER_CSV = CLUSTER_CSV)
.bad <- .req[!file.exists(.req)]
if (length(.bad))
  stop("required file(s) not found:\n  ",
       paste(sprintf("%s -> %s", names(.bad), .bad), collapse = "\n  "))
for (.o in c("RESPONSE_CSV", "PANEL_ONE_RDS", "PANEL_TWO_RDS")) {
  .p <- get(.o)
  if (!is.na(.p) && !file.exists(.p)) {
    message("optional file missing, disabling: ", .o, " -> ", .p)
    assign(.o, NA_character_)
  }
}

dir.create(OUT_RES, showWarnings = FALSE); dir.create(OUT_FIG, showWarnings = FALSE)

# ------------------------------- HELPERS -------------------------------------
clean_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "no sequencing", "No sequencing", "-")] <- NA_character_
  x
}
qc <- list()
note <- function(key, value) { qc[[key]] <<- value; cat(sprintf("%-42s %s\n", key, value)) }

# ------------------------------- 1. CLINICAL ---------------------------------
# Combined_clinical.csv is the ID authority: PatID (ORD/LBR, = DNA + RNA column id),
# PatID_RNA (19094-xxxx), mIHC_Slide_ID (SP_xxx_x). No separate IDs.xlsx needed.
# Accepts .csv or .xlsx, and tolerates the column-name variants that exist
# between the local Combined_clinical.csv and the server-side
# Clinical_and_FMI_Data_*.xlsx ("PatID (RNAseq)" vs "PatID_RNA").
read_any <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("install.packages('readxl')")
    readxl::read_excel(path, guess_max = 10000)
  } else read_csv(path, show_col_types = FALSE, guess_max = 10000)
}
pick_col <- function(df, candidates, label, required = TRUE) {
  hit <- candidates[candidates %in% names(df)]
  if (!length(hit)) {
    if (required) stop(label, ": none of these columns found -> ",
                       paste(candidates, collapse = " | "),
                       "\n  available: ", paste(names(df), collapse = ", "))
    return(NA_character_)
  }
  if (hit[1] != candidates[1]) message("  using '", hit[1], "' as ", label)
  hit[1]
}

clin_raw <- read_any(CLINICAL_CSV)
c_pat   <- pick_col(clin_raw, c("PatID", "PatID_FMI", "FMI_Order_ID", "Patient_ID"), "PatID")
c_rna   <- pick_col(clin_raw, c("PatID_RNA", "PatID (RNAseq)", "PatID_RNAseq",
                                "PatID.RNAseq", "RNAseq_ID"), "PatID_RNA")
c_slide <- pick_col(clin_raw, c("mIHC_Slide_ID", "mIHC_SlideID", "Slide_ID"),
                    "mIHC_Slide_ID", required = FALSE)

clin <- clin_raw %>%
  mutate(PatID        = clean_id(.data[[c_pat]]),
         PatID_RNA    = clean_id(.data[[c_rna]]),
         mIHC_SlideID = if (is.na(c_slide)) NA_character_ else clean_id(.data[[c_slide]]))
stopifnot(!anyDuplicated(clin$PatID))
note("clinical rows", nrow(clin))

# --------------------------------- 2. RNA ------------------------------------
expr <- as.matrix(readRDS(EXPR_RDS)); storage.mode(expr) <- "numeric"
stopifnot(!anyDuplicated(rownames(expr)), !anyDuplicated(colnames(expr)))
if (anyNA(expr)) stop("expression matrix contains NA")
note("expression genes x samples", paste(dim(expr), collapse = " x "))
note("RNA samples found in clinical", sum(colnames(expr) %in% clin$PatID))

# --------------------------------- 3. DNA ------------------------------------
dna_raw <- read_csv(DNA_BINARY, show_col_types = FALSE, guess_max = 10000)
names(dna_raw)[1] <- "PatID"
dna_raw <- dna_raw %>% mutate(PatID = clean_id(PatID))
stopifnot(!anyDuplicated(dna_raw$PatID))
gene_cols <- setdiff(names(dna_raw), "PatID")
dna_mat <- as.matrix(dna_raw[, gene_cols]); storage.mode(dna_mat) <- "numeric"
rownames(dna_mat) <- dna_raw$PatID
if (!all(is.na(dna_mat) | dna_mat %in% c(0, 1))) stop("DNA matrix must be 0/1/NA")
note("DNA patients x genes", paste(dim(dna_mat), collapse = " x "))

# ------------------------------- 4. CLUSTERS ---------------------------------
clusters <- read_csv(CLUSTER_CSV, show_col_types = FALSE) %>%
  rename(PatID = 1, Cluster = 2) %>%
  mutate(PatID   = clean_id(PatID),
         Cluster = factor(paste0("C", sub("^C", "", as.character(Cluster)))))
stopifnot(!anyDuplicated(clusters$PatID))
note("cluster run", basename(CLUSTER_CSV))
note("clustered patients", nrow(clusters))
note("cluster sizes", paste(sprintf("%s=%d", levels(clusters$Cluster),
                                    as.integer(table(clusters$Cluster))), collapse = " "))
note("clustered patients with RNA", sum(clusters$PatID %in% colnames(expr)))
note("clustered patients with DNA", sum(clusters$PatID %in% rownames(dna_mat)))

# ------------------------------- 5. RESPONSE ---------------------------------
response <- NULL
if (!is.na(RESPONSE_CSV) && file.exists(RESPONSE_CSV)) {
  response <- read_csv(RESPONSE_CSV, show_col_types = FALSE) %>%
    transmute(PatID = clean_id(PatID),
              Response = case_when(
                tolower(trimws(IDH1_response)) == "disease control"    ~ "DC",
                tolower(trimws(IDH1_response)) == "progressive disease" ~ "PD",
                TRUE ~ NA_character_)) %>%
    filter(!is.na(Response)) %>% distinct(PatID, .keep_all = TRUE)
  note("ivosidenib-treated patients", nrow(response))
  note("  DC / PD", paste(sum(response$Response == "DC"), "/", sum(response$Response == "PD")))
} else note("ivosidenib response", "NOT SUPPLIED - response steps skipped")

# --------------------------------- 6. mIHC -----------------------------------
# The two panels do NOT share an ID namespace: one is keyed by slide (SP_xxx_x),
# the other by RNA-seq ID (19094-xxxx), and the canonical key is PatID
# (ORD-/LBR-). Joining them without translating first silently produces a union
# of two disjoint sets instead of a merge. resolve_to_patid() detects which
# namespace a column is in and converts it, then refuses to continue if the
# match rate is too low to be a real mapping.
resolve_to_patid <- function(ids, label) {
  ids <- clean_id(ids)
  cand <- list(
    PatID     = clin$PatID,
    PatID_RNA = clin$PatID_RNA,
    SlideID   = clin$mIHC_SlideID
  )
  hit <- vapply(cand, function(ref) mean(ids %in% ref[!is.na(ref)], na.rm = TRUE), numeric(1))
  best <- names(hit)[which.max(hit)]
  message(sprintf("  %s: ID namespace = %s (%.0f%% matched)", label, best, 100 * max(hit)))
  if (max(hit) < 0.5)
    stop(label, ": only ", round(100 * max(hit)), "% of IDs match any clinical column.\n",
         "  examples: ", paste(head(unique(ids), 4), collapse = ", "),
         "\n  Fix the ID column before continuing.")
  # match() treats NA as a matchable value: match(NA, c("a", NA)) returns 2.
  # Left alone, every blank ID in a panel silently acquires the PatID of the
  # first clinical row with a missing key, inventing a patient. Force NA in,
  # NA out.
  map_via <- function(from) {
    out <- clin$PatID[match(ids, from)]
    out[is.na(ids)] <- NA_character_
    out
  }
  n_na <- sum(is.na(ids))
  if (n_na) message(sprintf("  %s: %d row(s) with no ID, dropped", label, n_na))
  switch(best,
         PatID     = ids,
         PatID_RNA = map_via(clin$PatID_RNA),
         SlideID   = map_via(clin$mIHC_SlideID))
}

# Replicate slices are collapsed to the per-patient median, never counted as patients.
prep_panel <- function(path, prefix) {
  df <- as_tibble(readRDS(path))
  id_col <- pick_col(df, c("PatID", "PatientID", "SlideID", "mIHC_Slide_ID", "Sample"),
                     paste0(prefix, " ID column"))
  df$.pid <- resolve_to_patid(df[[id_col]], prefix)
  feats <- grep("_[Pp]rop$", names(df), value = TRUE)
  if (!length(feats)) stop(prefix, ": no columns ending in _Prop/_prop found")
  out <- df %>% select(PatID = .pid, all_of(feats)) %>% filter(!is.na(PatID)) %>%
    group_by(PatID) %>%
    summarise(across(all_of(feats), ~ {
      a <- suppressWarnings(as.numeric(.x)); if (all(is.na(a))) NA_real_ else median(a, na.rm = TRUE)
    }), .groups = "drop") %>%
    rename_with(~ paste0(prefix, "__", .x), all_of(feats))
  message(sprintf("  %s: %d features, %d patients after collapsing replicates",
                  prefix, length(feats), nrow(out)))
  out
}
mihc <- NULL
if (!is.na(PANEL_ONE_RDS) && file.exists(PANEL_ONE_RDS)) {
  p1 <- prep_panel(PANEL_ONE_RDS, "P1")
  p2 <- if (!is.na(PANEL_TWO_RDS) && file.exists(PANEL_TWO_RDS)) prep_panel(PANEL_TWO_RDS, "P2") else NULL
  if (is.null(p2)) {
    mihc <- p1
  } else {
    overlap <- length(intersect(p1$PatID, p2$PatID))
    note("mIHC patients in both panels", overlap)
    if (overlap == 0)
      stop("panels share no patient after ID resolution -- the merge would be a union, not a join.")
    mihc <- full_join(p1, p2, by = "PatID")
  }
  note("mIHC patients", nrow(mihc))
  note("mIHC features", ncol(mihc) - 1)
  note("mIHC patients also clustered", sum(mihc$PatID %in% clusters$PatID))
  # mIHC was stained for one cohort only, so the number of patients carrying an
  # mIHC_Slide_ID in the clinical table is a hard upper bound. Exceeding it means
  # the IDs did not resolve and the "merge" is really a union of two namespaces.
  n_slide <- sum(!is.na(clin$mIHC_SlideID))
  note("patients with a slide ID in clinical", n_slide)
  if (nrow(mihc) > n_slide)
    stop("mIHC table has ", nrow(mihc), " patients but only ", n_slide,
         " carry a slide ID in the clinical table.\n",
         "  IDs did not resolve -- see the namespace lines above.")
} else note("mIHC panels", "NOT SUPPLIED - mIHC steps skipped")

# --------------------------- 7. PATIENT-LEVEL TABLE --------------------------
# any_of() so a clinical file missing some of these columns still works; the
# downstream scripts check for them individually and skip what is absent.
WANTED <- c("PatID", "Cohort", "Gender", "AGE", "TUMOR_GRADE", "DUCT_TYPE",
            "Tumor_stage", "OS_MONTHS", "OS_STATUS", "PatID_RNA", "mIHC_SlideID",
            "Estimate.Stroma", "Estimate.Immune", "Tumor_percent_CK", "Stroma_CK",
            "TMB", "TLS presence", "Bao iCCA class", "Sia iCCA class",
            "Serrano iCCA class", "Sulpice iCCA class", "Anderson CCA class")
missing_cols <- setdiff(WANTED, names(clin))
if (length(missing_cols))
  note("clinical columns NOT found", paste(missing_cols, collapse = ", "))

pheno <- clusters %>%
  left_join(clin %>% select(any_of(WANTED)), by = "PatID") %>%
  mutate(has_RNA  = PatID %in% colnames(expr),
         has_DNA  = PatID %in% rownames(dna_mat),
         has_mIHC = if (is.null(mihc)) FALSE else PatID %in% mihc$PatID,
         IDH1     = if ("IDH1" %in% colnames(dna_mat)) dna_mat[match(PatID, rownames(dna_mat)), "IDH1"] else NA_real_)
if (!is.null(response)) pheno <- pheno %>% left_join(response, by = "PatID") else pheno$Response <- NA_character_

note("IDH1-altered among clustered", sum(pheno$IDH1 == 1, na.rm = TRUE))

# ---- QC: are the subtypes confounded with the contributing cohort? ----------
# Batch correction is applied upstream, but a cluster drawn entirely from one
# cohort is a technical cluster until proven otherwise. Flag it here rather
# than discovering it in the biology.
cohort_tab <- table(pheno$Cluster, pheno$Cohort)
print(cohort_tab)
if (all(dim(cohort_tab) > 1)) {
  cs <- suppressWarnings(chisq.test(cohort_tab))
  cramer_v <- sqrt(as.numeric(cs$statistic) / (sum(cohort_tab) * (min(dim(cohort_tab)) - 1)))
  note("cluster x cohort chi-square p", signif(cs$p.value, 3))
  note("cluster x cohort Cramer's V", round(cramer_v, 3))
  pure <- rownames(cohort_tab)[apply(cohort_tab, 1, function(r) any(r == 0))]
  if (length(pure))
    note("WARNING single-cohort clusters", paste(pure, collapse = ", "))
}
write.csv(as.data.frame.matrix(cohort_tab),
          file.path(OUT_RES, "00_cluster_by_cohort.csv"))

# --------------------------------- 8. SAVE -----------------------------------
dat <- list(expr = expr, dna = dna_mat, pheno = pheno, mihc = mihc,
            clinical = clin, cluster_file = CLUSTER_CSV)
saveRDS(dat, file.path(OUT_RES, "icca_analysis_set.rds"))
write_csv(enframe(unlist(qc), "check", "value"), file.path(OUT_RES, "00_ID_overlap_QC.csv"))
write_csv(pheno, file.path(OUT_RES, "00_patient_table.csv"))

# ----------------------- 9. FIGURE: modality availability --------------------
flow <- pheno %>%
  select(PatID, Cluster, RNA = has_RNA, DNA = has_DNA, mIHC = has_mIHC) %>%
  mutate(Response = !is.na(pheno$Response), IDH1 = pheno$IDH1 == 1) %>%
  pivot_longer(c(RNA, DNA, mIHC, Response, IDH1), names_to = "Modality", values_to = "Available") %>%
  mutate(Available = replace_na(Available, FALSE),
         Modality = factor(Modality, levels = c("RNA", "DNA", "mIHC", "IDH1", "Response")))

p <- ggplot(filter(flow, Available), aes(Cluster, fill = Cluster)) +
  geom_bar() +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.35, size = 3) +
  facet_wrap(~ Modality, nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "Data availability by MultiNBS subtype",
       subtitle = paste0("cluster run: ", basename(CLUSTER_CSV)),
       y = "patients with the modality", x = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "none")
ggsave(file.path(OUT_FIG, "fig00_cohort_flow.png"), p, width = 10, height = 3.2, dpi = 200)

cat("\nDone. Analysis object -> results/icca_analysis_set.rds\n")
