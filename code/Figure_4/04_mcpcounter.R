#!/usr/bin/env Rscript
# =============================================================================
# 04_mcpcounter.R  --  MCP-counter cross-cohort heatmap
#
# Produces: Figure_D_MCP_counter_Hanover_Canada_<TAG>.png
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

raw_by_cohort <- list()
for (cn in names(prep)) {
  p <- prep[[cn]]
  est <- run_mcp_estimate(p$expr, cn)
  raw_by_cohort[[cn]] <- score_full(est, p$sample_clusters, p$cluster_order, tag = "MCP-counter")
}

panels_by_cohort <- assemble_panels(
  raw_by_cohort   = raw_by_cohort,
  panel_letter    = "D",
  collection      = "MCP-counter",
  title           = "D: MCP counter",
  padj_cut        = SCORE_PADJ_CUT,
  positive_blocks = FALSE,
  top_n           = TOP_DECONV_CELLTYPES,
  cluster_order_ref = cluster_order_ref
)

write_cross_cohort_panel(
  panel_letter = "D",
  panels_by_cohort = panels_by_cohort,
  computed = prep,
  figure_title = "D: MCP counter",
  stem = sprintf("Figure_D_MCP_counter_Hanover_Canada_%s", TAG),
  cohorts = c("Hanover", "Canada")
)
message("\nMCP-counter figure: ",
        file.path(OUT_DIR, sprintf("Figure_D_MCP_counter_Hanover_Canada_%s.png", TAG)))
