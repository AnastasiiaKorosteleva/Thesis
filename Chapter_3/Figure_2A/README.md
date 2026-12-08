# Figure 2A — Oncoplot of top altered genes per molecular cluster (non-FMI)

Self-sufficient split from the original `Figures_1&2/code/Figure_1.R`.

## Script
- `Figure_2A.R` — linear `# STEP` sections; loads clusters + clinical, then draws
  the ComplexHeatmap oncoplot. FMI samples are excluded entirely (display, gene
  selection, and frequency denominators).

## Inputs (CN1 absolute paths)
- `.../Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv`
- `.../pyNBS/Combined/input/Combined_clinical.csv`
- `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper/archive/combined.rds` (mutation RDS)

## Outputs (written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_2A/`)
- `Oncoplot_non_FMI_Combined_ID_alpha_0_5_K6.png/.pdf`
- mutation-frequency CSV(s)

## How to run
On the CN1 server (inputs read from the live `pyNBS_development` tree; outputs written under `Stratification_paper_final/`):
```bash
cd <this folder>
Rscript Figure_2A.R
```
Input RDS read from the old `Stratification_paper/archive/`; figure written to
`/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_2A/` (created at launch).
