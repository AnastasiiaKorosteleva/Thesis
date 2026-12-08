# Supplementary Figure 2 — RNA-cohort Kaplan-Meier (A: Hanover, B: Canada)

## Script
- `08_K_M_Plot.R` — KM overall-survival plots for the two RNA cohorts, using the
  same RNA-seq engine as Figures 3 & 4. **Copied verbatim — not restyled.**
  - Panel A: `KM_Hanover`
  - Panel B: `KM_Canada`

## Shared engine
- `00_common_rnaseq.R` — byte-identical copy of the Figures 3/4 engine, sourced
  automatically. **Do not modify.**

## Inputs (CN1 absolute paths, via the engine)
- cohort counts + cluster assignments + clinical (same as Figures 3 & 4)

## How to run
```bash
cd <this folder>
Rscript 08_K_M_Plot.R
```
Reuses the Figures 3/4 `cache/` RDS files if present.
