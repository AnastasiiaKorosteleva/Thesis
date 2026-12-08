# Supplementary Figure 4 — AACR cohort validation of the classifier

Validation of the DNA-cluster signature on the AACR GENIE cohort.
Scripts copied verbatim from the dev `Classificator/` tree (not restyled).

## Panels → scripts
| Panel | Content | Script | Output |
|-------|---------|--------|--------|
| 4A | NTP leak-free 5-fold CV — balanced accuracy per (distance × N_TOP) grid | `build_signature.R` (PART 1) | `NTP_cv_balacc_grid.png` |
| 4B | Supervised methods (pamr / sda / glmnet): 8915 CV accuracy vs AACR FDR-significance | `CMSCaller_NTP.R` (PART 2) | `PART2_supervised_summary.png` |

## Run order (4A before 4B)
`build_signature.R` builds the NTP signature and the CV grid (4A) and writes the
signature RDS that `CMSCaller_NTP.R` then reads to produce the supervised-methods
comparison (4B).

```bash
cd <this folder>
Rscript build_signature.R   # Supp 4A + signature__alpha0_5__K6.rds
Rscript CMSCaller_NTP.R      # Supp 4B
```

## Shared helper
- `signature_functions.R` — sourced by both scripts (local copy; CN1 absolute
  `source()` path is also present in the scripts and resolves on CN1). Do not modify.

## Inputs (CN1 absolute paths)
- cluster assignments (alpha 0.5, K=6) + AACR + training expression proportion tables
- `.../Classificator/signature/signature__alpha0_5__K6.rds` (written by 4A, read by 4B)
- `.../Classificator/CMSCaller_NTP_summary_table_ranked.xlsx`

## Outputs (written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Supplementary_Figure_4/AACR_validation/`)
- 4A: `NTP_cv_balacc_grid.png`, `NTP_cv_confusion_best.png`, `NTP_cv_5fold_summary.csv`, `NTP_cv_5fold.rds`
- 4B: `PART2_supervised_summary.png/.csv/.xlsx`, `PART2_supervised.rds`

## Note
These same classifier scripts also appear under `Figure_7/Classificator/` as
supporting code for the Figure 7 classifier comparison. Here they are the
dedicated generators for Supplementary Figure 4.
