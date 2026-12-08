#!/usr/bin/env Rscript
# =============================================================================
# 01_hallmark.R  --  Hallmark GSEA cross-cohort heatmap
#
# Produces: Figure_A_Hallmark_Hanover_Canada_<TAG>.png
# Sources 00_common_rnaseq.R for all shared machinery. Run from this folder,
# or set the path in source() below.
# =============================================================================

suppressWarnings(source(file.path(
  dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
  "00_common_rnaseq.R"
)))
if (!exists("prepare_pipeline")) source("00_common_rnaseq.R")

dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

prep <- prepare_pipeline()
cluster_order_ref <- prep[[1]]$cluster_order

message("\nLoading Hallmark gene sets from msigdbr")
hallmark_sets <- load_hallmark_sets()

raw_by_cohort <- list()
for (cn in names(prep)) {
  p <- prep[[cn]]
  res <- run_hallmark_gsea(p$de_tables, p$cluster_order, cn, hallmark_sets)
  raw_by_cohort[[cn]] <- gsea_full(res, p$cluster_order)
}

panels_by_cohort <- assemble_panels(
  raw_by_cohort   = raw_by_cohort,
  panel_letter    = "A",
  collection      = "Hallmark GSEA",
  title           = "A: Hallmark GSEA",
  padj_cut        = PADJ_CUT,
  positive_blocks = TRUE,
  top_per_class   = TOP_PATHWAYS_PER_CLASS,
  cluster_order_ref = cluster_order_ref
)

write_cross_cohort_panel(
  panel_letter = "A",
  panels_by_cohort = panels_by_cohort,
  computed = prep,
  figure_title = "A: Hallmark GSEA",
  stem = sprintf("Figure_A_Hallmark_Hanover_Canada_%s", TAG),
  cohorts = c("Hanover", "Canada")
  # Canvas is sized automatically from the fixed cell size (RNA_CELL_SIZE_MM),
  # so every coloured square is identical across A / B / STIM.
)
message("\nHallmark figure: ",
        file.path(OUT_DIR, sprintf("Figure_A_Hallmark_Hanover_Canada_%s.png", TAG)))
