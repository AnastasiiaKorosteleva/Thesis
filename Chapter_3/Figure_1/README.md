# Figure 1 — DNA-based molecular stratification (Combined cohort)

Self-sufficient split from the original `Figures_1&2/code/Figure_1.R`
(one 4,955-line monolith → three linear per-figure scripts).

## Panels
| Panel | Content | STEP in script |
|-------|---------|----------------|
| 1A | Consensus co-association heatmap (K = 6) | STEP 4 |
| 1B | Gene mutation frequency per cluster | STEP 5 |
| 1C | Kaplan-Meier OS + global/pairwise log-rank, clinical-annotated | STEP 6-8 |

## Script
- `Figure_1.R` — linear, numbered `# STEP` sections; all parameters/paths in STEP 0.

## Inputs (CN1 absolute paths, read by the script)
- `.../pyNBS/Combined/8915/best_models/Combined/Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv` (CLUSTER_FILE)
- `.../pyNBS/Combined/8915/best_models/Combined/Combined_Ideker/0_5/K_6/coassociation_matrix_alpha_0_5_K_6.csv` (COASSOCIATION_FILE)
- `.../pyNBS/Combined/input/Combined_binary_matrix.csv` (BINARY_MATRIX_FILE)
- `.../pyNBS/Combined/input/Combined_clinical.csv` (CLINICAL_FILE)

## Outputs (written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_1/`)
- `Consensus_clustering_heatmap_Combined_ID_alpha_0_5_K6.eps/.png` (1A)
- `Gene_Freq_Combined_ID_alpha_0_5_K6.png/.eps` (1B)
- `KM_with_statistical_significance_Combined_ID_alpha_0_5_K6.png/.eps` (1C)

## How to run
On the CN1 server (inputs read from the live `pyNBS_development` tree; outputs written under `Stratification_paper_final/`):
```bash
cd <this folder>
Rscript Figure_1.R
```
Inputs read from the live `pyNBS_development` tree; figures written to
`/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_1/` (created at launch).

## Notes
- Panels 1A and 1B are mutually independent given the shared cluster object.
- Panel 1C annotates the KM curves with per-cluster clinical enrichment
  (computed in STEP 7 from the same clinical table).
