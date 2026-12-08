# Figure 3 — RNA-seq pathway/signature landscape (Hanover + Canada)

Cross-cohort RNA-seq pipeline. **Copied verbatim from the dev tree — not restyled.**
The shared engine `00_common_rnaseq.R` has genuine 3+ reuse (DESeq2 one-vs-rest,
cross-cohort unify logic, heatmap drawing) across all modules, so it is kept as a
function engine and a byte-identical copy lives in this folder.

## Panels → modules
| Panel | Module | Output stem |
|-------|--------|-------------|
| 3A | `01_hallmark.R`      | `Figure_A_Hallmark_Hanover_Canada_<TAG>` |
| 3B | `02_progeny.R`       | `Figure_B_PROGENy_Hanover_Canada_<TAG>` |
| 3C | `05_stimpathways.R`  | `Figure_STIM_Signatures_Hanover_Canada_<TAG>` |

## Shared engine
- `00_common_rnaseq.R` — sourced automatically by each module (it looks first in
  the module's own directory, then the working directory). **Do not modify.**

## Inputs (CN1 absolute paths, via the engine defaults)
- cluster assignments: `.../Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv`
- Hanover counts: `.../input_data/all.patients.raw.gene.counts.Rds`
- Canada counts: `.../code/Canada/Amir_27_Jul/lcm.patients.raw.gene.counts.canada.Rds`
- cohort IDs: `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper/IDs.xlsx`
- STIM signatures (3C only): `.../input_data/signatures_iCCA_Martin-Serrano_STIM.xlsx`

## Outputs
Written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_3/` as `.png` + `.eps`, with intermediate `.rds`
caches under `cache/` and per-class DE CSVs (reused across modules).

## How to run
```bash
cd <this folder>
Rscript 01_hallmark.R      # 3A
Rscript 02_progeny.R       # 3B
Rscript 05_stimpathways.R  # 3C
```
First run populates the `cache/` RDS files; later modules reuse them.
