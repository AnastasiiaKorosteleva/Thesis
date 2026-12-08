library(readr)
Hanover_binary <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/Hanover/iCCA_mutations.csv")
dim(Hanover_binary)
#] 131 292

library(readr)
Canada_binary_matrix <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/Hanover_Canada/Canada_binary_matrix.csv")
dim(Canada_binary_matrix)
#87 260

library(readr)
MSK_binary_matrix <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/MSK/input/MSK_binary_matrix.csv")
dim(MSK_binary_matrix)
#446 425


library(readr)
Binary_Matrix_FMI_iCCA <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/iCCA_datasets/FMI/data/Binary_Matrix_FMI_iCCA.csv")
dim(Binary_Matrix_FMI_iCCA)
#8257  306


library(readr)
binary_matrix_Harvard_data <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/iCCA_datasets/Harvard_data/binary_matrix_Harvard_data.csv")
dim(binary_matrix_Harvard_data)
#100  62


## ---------------------------------------------------------------- STEP 0 ---
BASE <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia"

PANEL_FILES <- c(
  FMI     = file.path(BASE, "iCCA_datasets/FMI/data/Binary_Matrix_FMI_iCCA.csv"),
  MSK     = file.path(BASE, "Projects/Main/pyNBS_development/MSK/input/MSK_binary_matrix.csv"),
  Hanover = file.path(BASE, "Projects/Main/pyNBS_development/Hanover/iCCA_mutations.csv"),
  Canada  = file.path(BASE, "Projects/Main/pyNBS_development/Hanover_Canada/Canada_binary_matrix.csv"),
  Harvard = file.path(BASE, "iCCA_datasets/Harvard_data/binary_matrix_Harvard_data.csv"))

MERGED   <- file.path(BASE, "Projects/Main/pyNBS_development/Combined/input/Combined_binary_matrix.csv")
CLINICAL <- file.path(BASE, "Projects/Main/pyNBS_development/Combined/input/Combined_clinical.csv")
OUT_DIR  <- file.path(BASE, "Projects/Main/Stratification_paper_final/code/Supplementary_Figure_7/intersect_input")

## Which panels define the shared gene set. Harvard's panel has ~61 genes, so
## including it would collapse the intersection; Canada is small too.
MAJOR <- c("FMI", "MSK", "Hanover")

## Keep only patients of the MAJOR cohorts. With this TRUE every 0 in the output
## is unambiguous for every patient in it. Set FALSE to keep all 8915 patients,
## at the cost of ambiguous zeros for Canada and Harvard patients.
RESTRICT_PATIENTS <- TRUE

## Excel date-mangled gene names, same map as the propagation notebook
GENE_RECODE <- c("2-Mar" = "MARCH2", "3-Mar" = "MARCH3", "6-Mar" = "MARCH6",
                 "6-Sep" = "SEPT6",  "9-Mar" = "MARCH9")

.msg <- function(...) message(sprintf(...))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- STEP 1 ---
## read the merged matrix (authoritative for the values)
stopifnot(file.exists(MERGED), file.exists(CLINICAL))
mg  <- as.data.frame(readr::read_csv(MERGED, show_col_types = FALSE,
                                     progress = FALSE))
ids <- as.character(mg[[1]])
M   <- as.matrix(mg[, -1, drop = FALSE]); storage.mode(M) <- "double"
rownames(M) <- ids
colnames(M) <- ifelse(colnames(M) %in% names(GENE_RECODE),
                      GENE_RECODE[colnames(M)], colnames(M))
M[is.na(M)] <- 0; M[M != 0] <- 1
.msg("[merged] %d patients x %d genes, %d alterations", nrow(M), ncol(M), sum(M))

clin <- as.data.frame(readr::read_csv(CLINICAL, show_col_types = FALSE,
                                      progress = FALSE, guess_max = 20000))
clin <- clin[!duplicated(clin$PatID), ]
cohort <- setNames(as.character(clin$Cohort), as.character(clin$PatID))
cohort <- cohort[intersect(names(cohort), rownames(M))]
.msg("[cohorts] %s", paste(sprintf("%s=%d", names(table(cohort)),
                                   as.integer(table(cohort))), collapse = ", "))

## ---------------------------------------------------------------- STEP 2 ---
## panel gene sets = column names of each per-dataset matrix
read_panel <- function(path, label) {
  stopifnot(file.exists(path))
  df <- as.data.frame(readr::read_csv(path, show_col_types = FALSE,
                                      progress = FALSE))
  ## first column is the patient id when it is not numeric
  if (!is.numeric(df[[1]])) df <- df[, -1, drop = FALSE]
  g <- colnames(df)
  g <- ifelse(g %in% names(GENE_RECODE), GENE_RECODE[g], g)
  g <- unique(g[nzchar(g) & !is.na(g)])
  not_in_union <- setdiff(g, colnames(M))
  .msg("[panel] %-8s %4d genes | %4d also in the 511 union | %d not in the union%s",
       label, length(g), length(intersect(g, colnames(M))), length(not_in_union),
       if (length(not_in_union)) paste0(": ", paste(head(not_in_union, 10), collapse = ", ")) else "")
  g
}
panels <- lapply(names(PANEL_FILES), function(n) read_panel(PANEL_FILES[[n]], n))
names(panels) <- names(PANEL_FILES)

## ---------------------------------------------------------------- STEP 3 ---
## what every combination would give
.msg("\n[intersections] (restricted to the 511-gene union)")
combos <- list(MAJOR, c("FMI", "MSK"), c("FMI", "MSK", "Hanover", "Canada"),
               names(panels))
for (cb in combos) {
  g <- Reduce(intersect, panels[cb]); g <- intersect(g, colnames(M))
  ids_c <- names(cohort)[cohort %in% cb]
  kept <- if (length(g)) sum(M[ids_c, g, drop = FALSE]) else 0
  tot  <- sum(M[ids_c, , drop = FALSE])
  .msg("  %-34s %4d genes | %d patients | %.1f%% of their alterations kept",
       paste(cb, collapse = " & "), length(g), length(ids_c), 100 * kept / tot)
}

## ---------------------------------------------------------------- STEP 4 ---
## build the chosen matrix
shared <- intersect(Reduce(intersect, panels[MAJOR]), colnames(M))
stopifnot(length(shared) > 50)
shared <- sort(shared)

keep_ids <- if (RESTRICT_PATIENTS) names(cohort)[cohort %in% MAJOR] else rownames(M)
keep_ids <- intersect(rownames(M), keep_ids)

OUT <- M[keep_ids, shared, drop = FALSE]
burden <- rowSums(OUT)
.msg("\n[output] %d patients x %d genes", nrow(OUT), ncol(OUT))
.msg("[output] alterations kept %d of %d = %.1f%%",
     sum(OUT), sum(M[keep_ids, , drop = FALSE]),
     100 * sum(OUT) / sum(M[keep_ids, , drop = FALSE]))
.msg("[output] burden median %g (IQR %g-%g); %d patient(s) with no alteration left",
     median(burden), quantile(burden, .25), quantile(burden, .75), sum(burden == 0))
.msg("[output] per cohort: %s",
     paste(sprintf("%s=%d", names(table(cohort[keep_ids])),
                   as.integer(table(cohort[keep_ids]))), collapse = ", "))

## ---------------------------------------------------------------- STEP 5 ---
## write, in the same layout as Combined_binary_matrix.csv
out_csv <- file.path(OUT_DIR, "Intersect_binary_matrix.csv")
write.csv(data.frame(PatID = rownames(OUT), OUT, check.names = FALSE),
          out_csv, row.names = FALSE)
writeLines(shared, file.path(OUT_DIR, "shared_panel_genes.txt"))
write.csv(data.frame(panel = names(panels),
                     n_genes = lengths(panels),
                     n_in_union = vapply(panels, function(g) length(intersect(g, colnames(M))), 1L),
                     in_shared_set = vapply(panels, function(g) length(intersect(g, shared)), 1L),
                     used_for_intersection = names(panels) %in% MAJOR),
          file.path(OUT_DIR, "panel_report.csv"), row.names = FALSE)
.msg("\n[out] %s", out_csv)
.msg("[out] %s", file.path(OUT_DIR, "shared_panel_genes.txt"))
.msg("[out] %s", file.path(OUT_DIR, "panel_report.csv"))
.msg("\nFeed Intersect_binary_matrix.csv to the propagation notebook as")
.msg("sm_data_filepath, tag the run 'Ideker_sharedpanel', keep alpha = 0.5.")
