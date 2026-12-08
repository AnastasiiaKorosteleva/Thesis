# Figure 6 — Top mutated genes by cluster across validation cohorts

Per-cluster top-mutated-gene frequency bars for the three external validation
cohorts, using the GLMNET classifier (Ideker network, alpha = 0.5, K = 6).
Scripts copied verbatim from the dev `Classificator/` tree (not restyled).

## Panels → scripts
| Panel | Cohort | Script | Output |
|-------|--------|--------|--------|
| 6A | AACR GENIE | `apply_glmnet_AACR.R` | `Gene_Freg_GLMNET_Ideker_05_k6.png` |
| 6B | FU China (n=241, conf >0.05) | `apply_GLMNET_FU_China.R` | `Gene_Freq_GLMNET_FU_China_Ideker_05_k6.png` |
| 6C | MD Anderson (n=64) | `Apply_GLMNET_MD_Anderson.R` | `Gene_Freq_GLMNET_MD_Anderson_Ideker_05_k6.png` |

Each script trains the GLMNET model on the labelled 8915 Combined cohort,
assigns the validation cohort's patients to the 6 clusters, then plots the
top-mutated-gene frequencies per cluster.

## Run order
Independent — run in any order:
```bash
cd <this folder>
Rscript apply_glmnet_AACR.R          # 6A
Rscript apply_GLMNET_FU_China.R      # 6B
Rscript Apply_GLMNET_MD_Anderson.R   # 6C
```

## Outputs (written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_6/`)
- 6A → `Figure_6/AACR_validation_CGI/Gene_Freg_GLMNET_Ideker_05_k6.png`
- 6B → `Figure_6/Fu_China_validation/Gene_Freq_GLMNET_FU_China_Ideker_05_k6.png`
- 6C → `Figure_6/MD_Anderson_validation/Gene_Freq_GLMNET_MD_Anderson_Ideker_05_k6.png`

Propagated-mutation inputs and trained-model/signature objects are read from the
live `pyNBS_development` tree (kept at source).

## Notes
- **MD Anderson**: there are two scripts in the dev tree (`Apply_MD_Anderson.R`
  and `Apply_GLMNET_MD_Anderson.R`). The newer one (`Apply_GLMNET_MD_Anderson.R`,
  Oct 8, "Option B quantile normalization") is used here — it matches the
  Figure 6 PowerPoint date. The older `Apply_MD_Anderson.R` is not included.
- These are self-contained (no local helper sourced); they read their inputs
  from the live `pyNBS_development` tree and the trained-model / signature objects.
- The original assembled `Figure_6.pptx` lays out panels A/B/C; this folder
  provides the R generators for each.
