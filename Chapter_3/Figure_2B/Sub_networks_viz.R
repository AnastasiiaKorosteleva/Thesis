library(igraph)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(ggtext)       
library(patchwork)
library(dplyr)
library(readr)

## ---- PATHS ------------------------------------------------------------------
OUT_DIR      <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_2B/"
NETWORK_FILE <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/data/Ideker_lab_Network.txt"

WILCOXON_CSV <-  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_2B/robust_wilcoxon_all_genes_all_clusters.csv"

## ---- PREAMBLE: rebuild res + clusters from the saved table ------------------
res <- readr::read_csv(WILCOXON_CSV, show_col_types = FALSE, progress = FALSE) |>
  dplyr::mutate(
    cluster = as.character(cluster),   # build_core compares to as.character(c_id)
    gene    = trimws(gene)
  )

need_cols <- c("cluster", "gene", "z", "AUC", "cliffs_delta",
               "direction", "significant")
stopifnot(all(need_cols %in% names(res)))

if (!is.logical(res$significant))
  res$significant <- as.logical(res$significant)

stopifnot(all(res$direction %in% c("enriched_in_cluster", "depleted_in_cluster")))

clusters <- sort(as.integer(unique(res$cluster)))
message("Loaded res: ", nrow(res), " rows across clusters {",
        paste(clusters, collapse = ", "), "}")

## how many enriched (up) and depleted (down) genes to DRAW per cluster.
SPEC <- list(
  "1" = c(up = 40, down = 0),
  "2" = c(up = 40, down = 0),
  "3" = c(up = 25, down = 15),
  "4" = c(up =  9, down = 31),
  "5" = c(up = 40, down = 0),
  "6" = c(up = 40, down = 0)
)

## ---- Per-cluster label + banner colour (attached-figure style) --------------
## LABEL shown after "Cluster N  |  ..." in the coloured header.
CLUSTER_LABELS <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_TERT",
  "3" = "IDH1_ARID1A",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_PBRM1"
)

## banner fill colours, matching the attached example
HEADER_COLS <- c(
  "1" = "#E8000B",   # red
  "2" = "#5AAE61",   # green
  "3" = "#1B9E8A",   # teal
  "4" = "#3B7DB5",   # blue
  "5" = "#9B4F96",   # purple
  "6" = "#E8A200"    # gold
)

## Node fill by direction (opaque -> EPS-safe)
DIR_COLS <- c(Enriched = "#D7301F", Depleted = "#2166AC")

## ---- PPI graph, built once --------------------------------------------------
el <- readr::read_tsv(NETWORK_FILE, col_names = c("g1", "g2"),
                      show_col_types = FALSE, progress = FALSE) |>
  dplyr::mutate(g1 = trimws(g1), g2 = trimws(g2)) |>
  dplyr::filter(g1 != g2)
g_full <- igraph::graph_from_data_frame(el, directed = FALSE) |> igraph::simplify()

hit <- mean(res$gene[res$significant] %in% V(g_full)$name)
message(sprintf("Significant genes found in network: %.1f%%", 100 * hit))
if (hit < 0.2)
  warning("Very low gene overlap between res and the network — ",
          "check that both use the same gene-symbol namespace.")

## ---- build a per-cluster core from `res` ------------------------------------
build_core <- function(c_id) {
  spec <- SPEC[[as.character(c_id)]]
  df   <- res |> dplyr::filter(cluster == as.character(c_id), significant)
  up   <- df |> dplyr::filter(direction == "enriched_in_cluster") |>
    dplyr::arrange(dplyr::desc(z)) |> head(as.integer(spec["up"]))
  down <- df |> dplyr::filter(direction == "depleted_in_cluster") |>
    dplyr::arrange(z) |> head(as.integer(spec["down"]))
  sel   <- dplyr::bind_rows(up, down)
  genes <- base::intersect(sel$gene, V(g_full)$name)
  sub   <- igraph::induced_subgraph(g_full, vids = genes)
  nodes <- sel |> dplyr::filter(gene %in% genes) |>
    dplyr::transmute(gene, z, AUC, cliffs_delta,
                     direction = ifelse(direction == "enriched_in_cluster",
                                        "Enriched", "Depleted"))
  nodes$degree_in_core <- igraph::degree(sub)[nodes$gene]
  list(cid = as.character(c_id), n_up = nrow(up), n_down = nrow(down),
       nodes = nodes, edges = igraph::as_data_frame(sub, what = "edges"))
}
cores <- lapply(clusters, build_core); names(cores) <- clusters

## ---- one panel: fill = direction, size = |z|  (NO GO ring) ------------------
set.seed(42)
make_panel <- function(core, label_size = 3.6, show_legend = TRUE) {
  nodes  <- core$nodes
  n_edge <- nrow(core$edges)
  nodes$absz <- abs(nodes$z)
  cid    <- core$cid
  hdr    <- HEADER_COLS[[cid]]
  ttl    <- sprintf("Cluster %s\u2003|\u2003%s", cid, CLUSTER_LABELS[[cid]])
  subttl <- sprintf("%d genes: %d enriched, %d depleted; %d PPI edges",
                    core$n_up + core$n_down, core$n_up, core$n_down, n_edge)
  
  g <- tidygraph::tbl_graph(nodes = nodes, edges = core$edges,
                            directed = FALSE, node_key = "gene")
  
  p <- ggraph(g, layout = if (n_edge > 0) "stress" else "circle") +
    {if (n_edge > 0) geom_edge_link(colour = "grey78", width = 0.3, alpha = 0.6)} +
    geom_node_point(aes(size = absz, fill = direction), shape = 21,
                    colour = "grey25", stroke = 0.4) +
    geom_node_text(aes(label = gene), size = label_size, fontface = "bold",
                   repel = TRUE, max.overlaps = Inf, seed = 1,
                   box.padding = 0.5, point.padding = 0.3,
                   min.segment.length = 0, segment.size = 0.25,
                   segment.colour = "grey55") +
    scale_fill_manual(values = DIR_COLS, name = "Direction",
                      breaks = c("Enriched", "Depleted")) +
    scale_size_continuous(name = "|Wilcoxon z|", range = c(2.5, 8)) +
    labs(title = ttl, subtitle = subttl) +
    theme_graph(base_size = 12, base_family = "sans") +
    theme(
      plot.title = ggtext::element_textbox_simple(
        fill = hdr, colour = "white", face = "bold", size = 13,
        halign = 0.5, width = unit(1, "npc"),
        padding = margin(5, 6, 5, 6), margin = margin(b = 4),
        r = unit(2, "pt")),
      plot.subtitle = element_text(size = 10.5, hjust = 0.5, colour = "grey20"),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.title = element_text(face = "bold", size = 10),
      plot.margin = margin(6, 14, 6, 14))
  
  p
}

## ---- helper: write one plot to PNG + EPS ------------------------------------
save_png_eps <- function(plot, stem, width, height, dpi = 600) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")),
         plot = plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(stem, ".eps")),
         plot = plot, width = width, height = height,
         device = cairo_ps, fallback_resolution = dpi, bg = "white")
}

## ---- 6 separate figures (PNG + EPS) -----------------------------------------
for (c_id in clusters)
  save_png_eps(make_panel(cores[[as.character(c_id)]], label_size = 4.0,
                          show_legend = TRUE),
               stem = sprintf("Cluster_%s_network", c_id),
               width = 10, height = 6.7)

## ---- 1 combined 3x2 figure (attached example style; PNG + EPS) --------------
combined <- patchwork::wrap_plots(
  lapply(clusters, function(c_id)
    make_panel(cores[[as.character(c_id)]], label_size = 3.2,
               show_legend = FALSE)),
  ncol = 3)

save_png_eps(combined, stem = "Combined_networks",
             width = 16, height = 11.5, dpi = 300)

message("Wrote 6 per-cluster (PNG+EPS) + 1 combined (PNG+EPS) to ",
        normalizePath(OUT_DIR))
