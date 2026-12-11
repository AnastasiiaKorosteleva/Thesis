################################################################################
# sbinbs_recompute_logrank_OSmonths.R
#
# Recompute the multivariate log-rank p for EVERY sbiNBS model WITHOUT rerunning
# the pipeline. The clustering is fixed (each model already wrote its
# _cluster_assignments.csv); the log-rank only depends on (cluster labels +
# survival), so we just re-run survdiff() against full-cohort survival.
#
# The original sweep resolved survival via --surv-file in 'auto' mode, which
# picked 'OS (days)' -- a column populated for Hanover only (~137 pts). Here we
# use OS_MONTHS / OS_STATUS from Combined_clinical.csv, which cover the full
# combined cohort, and add the result as a new column next to the old one.
#
# Reads:   results/*/iCCA-sbiNBS_*_cluster_assignments.csv  (every model)
#          Data/Combined_clinical.csv                       (OS_MONTHS, OS_STATUS)
#          results/sbinbs_summary_table.csv                 (to merge onto; optional)
# Writes:  results/sbinbs_summary_table_OSmonths.csv        (old + new log-rank)
#          results/logrank_OSmonths_per_model.csv           (just the recompute)
################################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(survival)
})

################################################################################
# PATHS  -- EDIT to match the server layout
################################################################################

project_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS"
results_dir <- file.path(project_dir, "results")
data_dir    <- file.path(project_dir, "Data")

clinical_file <- file.path(data_dir, "Combined_clinical.csv")
summary_file  <- file.path(results_dir, "sbinbs_summary_table.csv")   # original

os_time_col  <- "OS_MONTHS"    # overall-survival time (months)
os_event_col <- "OS_STATUS"    # 0 = censored/alive, 1 = event/death

################################################################################
# SURVIVAL (full cohort)
################################################################################

clin <- readr::read_csv(clinical_file, show_col_types = FALSE,
                        progress = FALSE, guess_max = 100000)
stopifnot("PatID" %in% names(clin),
          os_time_col %in% names(clin),
          os_event_col %in% names(clin))

surv <- clin %>%
  dplyr::transmute(
    PatID = str_trim(as.character(PatID)),
    time  = suppressWarnings(as.numeric(.data[[os_time_col]])),
    event = suppressWarnings(as.integer(.data[[os_event_col]]))
  ) %>%
  dplyr::filter(!is.na(time), !is.na(event))
message("Survival rows with OS data: ", nrow(surv))

################################################################################
# ONE MODEL -> log-rank p
################################################################################

logrank_for_assignments <- function(assign_file, surv) {
  asg <- readr::read_csv(assign_file, show_col_types = FALSE, progress = FALSE)
  id_col <- c("PatientID","PatID","Sample.ID","SampleID","sample")
  id_col <- id_col[id_col %in% names(asg)][1]
  cl_col <- c("Cluster","ConsensusCluster","class")
  cl_col <- cl_col[cl_col %in% names(asg)][1]
  if (is.na(id_col) || is.na(cl_col))
    return(list(p = NA_real_, n = 0L, k = 0L))
  
  asg <- asg %>%
    dplyr::transmute(PatID   = str_trim(as.character(.data[[id_col]])),
                     Cluster = str_trim(as.character(.data[[cl_col]])))
  
  dat <- dplyr::inner_join(asg, surv, by = "PatID") %>%
    dplyr::filter(!is.na(Cluster), Cluster != "")
  k <- dplyr::n_distinct(dat$Cluster)
  if (nrow(dat) < 2L || k < 2L)
    return(list(p = NA_real_, n = nrow(dat), k = k))
  
  lr <- survival::survdiff(survival::Surv(time, event) ~ Cluster, data = dat)
  p  <- 1 - stats::pchisq(lr$chisq, df = length(lr$n) - 1)
  list(p = p, n = nrow(dat), k = k)
}

################################################################################
# ALL MODELS
################################################################################

assign_files <- Sys.glob(file.path(results_dir, "*",
                                   "iCCA-sbiNBS_*_cluster_assignments.csv"))
if (length(assign_files) == 0L)
  stop("No *_cluster_assignments.csv found under ", results_dir)
message("Models found: ", length(assign_files))

rows <- lapply(assign_files, function(f) {
  model <- sub("_cluster_assignments\\.csv$", "", basename(f))
  r <- logrank_for_assignments(f, surv)
  data.frame(model = model,
             logrank_p_OSmonths = r$p,
             n_patients_OSmonths = r$n,
             n_clusters_OSmonths = r$k,
             stringsAsFactors = FALSE)
})
recompute <- dplyr::bind_rows(rows) %>% dplyr::arrange(logrank_p_OSmonths)

readr::write_csv(recompute, file.path(results_dir, "logrank_OSmonths_per_model.csv"))
message("Wrote per-model recompute -> ",
        file.path(results_dir, "logrank_OSmonths_per_model.csv"))

################################################################################
# OVERWRITE logrank_p IN-PLACE IN THE ORIGINAL SUMMARY
#
# Replaces the existing logrank_p column (old = OS-in-days / Hanover only) with
# the recomputed OS_MONTHS full-cohort values, keeping the same column name and
# writing back to the SAME file. A one-time backup of the original is saved.
################################################################################

if (file.exists(summary_file)) {
  summ <- readr::read_csv(summary_file, show_col_types = FALSE, progress = FALSE)
  
  # one-time backup of the original (only if not already backed up)
  backup_file <- file.path(results_dir, "sbinbs_summary_table_ORIGINAL_OSdays.csv")
  if (!file.exists(backup_file)) {
    readr::write_csv(summ, backup_file)
    message("Backed up original -> ", backup_file)
  }
  
  # map model -> new p, then overwrite logrank_p in place (column name unchanged)
  new_p <- setNames(recompute$logrank_p_OSmonths, recompute$model)
  matched <- summ$model %in% names(new_p)
  summ$logrank_p[matched] <- unname(new_p[summ$model[matched]])
  n_missing <- sum(!matched)
  if (n_missing > 0)
    message(n_missing, " model(s) in the summary had no assignment file -> ",
            "logrank_p left unchanged for those rows.")
  
  readr::write_csv(summ, summary_file)   # SAME file, same columns
  message("Overwrote logrank_p in -> ", summary_file,
          " (", sum(matched), " of ", nrow(summ), " rows updated)")
  cat("\nTop 10 models by updated logrank_p:\n")
  print(utils::head(summ[order(summ$logrank_p),
                         c("model", "logrank_p", "pac")], 10))
} else {
  message("Original summary not found at ", summary_file,
          " -- wrote per-model recompute only.")
}
