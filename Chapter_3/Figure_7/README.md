# Figure 7 — RNA-based classifier comparison & external validation

## Main script
- `RNA_Classifiers.R` — compares the DNA-cluster assignment against published
  iCCA RNA classifiers (Serrano, Bao, Sia, Sulpice, Andersen, Collision, Chiang,
  Hoshida, ESTIMATE, MANA). Produces the two publication panels (7A/7B) plus
  cross-tabs and association residual tables.

## Supporting code (copied from the dev Classificator tree)
- `Classificator/` — signature build/apply + CMSCaller NTP classifier:
  `build_signature.R`, `signature_functions.R`, `apply_signature_AACR.R`,
  `apply_glmnet_AACR.R`, `CMSCaller_NTP.R`
- `Classificator/Fu_China_validation/` and `.../MD_Anderson_validation/` —
  external-cohort apply scripts (incl. `RNA_seq/` KM + rnaseq steps for Fu China)
- `Other_Classifiers/Compare_with_RNA.R` — cross-classifier comparison helper

## Inputs (CN1 absolute paths, read by `RNA_Classifiers.R`)
- `.../Stroma_paper/figure1B_code/Annotation_Fig1B_Anastasiia_SM.xlsx`
- `.../result_files/Clinical_STIM_Hanover.rds`
- `.../Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv`

## Outputs (written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_7`)
- `Fig1B_by_DNAcluster.png/.eps` (7A), `Fig_association_residuals.png/.eps` (7B)
- `DNAcluster_vs_classifiers_crosstab.csv`, `..._fisher.csv`,
  `DNAcluster_association_residuals.csv` (in `Other_Classifiers/` outdir)

## How to run
```bash
cd <this folder>
Rscript RNA_Classifiers.R
```
The validation subfolders are supporting analyses (run individually as needed);
`RNA_Classifiers.R` is the figure generator and is self-contained.
