# Figure 4 — RNA-seq immune / stromal deconvolution (Hanover + Canada)

Same cross-cohort RNA-seq pipeline as Figure 3. **Copied verbatim — not restyled.**
A byte-identical `00_common_rnaseq.R` engine copy lives in this folder.

## Panels → modules
| Panel | Module | Output stem |
|-------|--------|-------------|
| 4A | `03_xcell.R`          | `Figure_C_xCell2_LM22_Hanover_Canada_<TAG>` |
| 4B | `04_mcpcounter.R`     | `Figure_D_MCP_counter_Hanover_Canada_<TAG>` |
| 4C | `06_caf_subtypes_v2.R`| `caf_ssgsea_by_cluster_box` |
| 4D / 4E | `07_mihc_v4.R`    | `mihc_proportions_by_cluster_boxplot_main2` / `_main1` |

## Shared engine
- `00_common_rnaseq.R` — sourced automatically by each module. **Do not modify.**

## Inputs (CN1 absolute paths)
- same cohort counts + cluster assignments + IDs.xlsx as Figure 3 (via the engine)
- mIHC panels (4D/4E): `.../processed_data/panel_one_raw_data_prop.rds`,
  `.../processed_data/panel_two_raw_data_prop.rds`

## Outputs
Written to `/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/Figure_4/` as `.png` + `.eps` + supporting CSVs
(`caf_ssgsea_*`, `mihc_proportions_*`).

## How to run
```bash
cd <this folder>
Rscript 03_xcell.R           # 4A
Rscript 04_mcpcounter.R      # 4B
Rscript 06_caf_subtypes_v2.R # 4C
Rscript 07_mihc_v4.R         # 4D + 4E
```
Reuses the `cache/` RDS files created by the Figure 3 run if present.
