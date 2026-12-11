MODELS <- c(
  "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5"
)

library(readr)
iCCA_sbiNBS_Ideker_full_GRN1000_HC_BETA_0_80_CL_5_cluster_assignments <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results/sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct/iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv")



# library(dplyr)
# 
# patients <- tibble(
#   PatientID = c("LBR-0015", "LBR-0087", "LBR-0123", "LBR-0154",
#                 "LBR-0164", "LBR-0168", "LBR-0242", "LBR-0272"),
#   Response = c("PD", "DC", "DC", "DC", "PD", "PD", "PD", "PD")
# )
# 
# result <- patients %>%
#   left_join(
#     iCCA_sbiNBS_Ideker_full_GRN1000_HC_BETA_0_80_CL_5_cluster_assignments %>%
#       select(PatientID, Cluster),
#     by = "PatientID"
#   )
# 
# print(result)
# 



counts_corrected_log_final_hanover_Canada_batch_cor_ORDids <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Other/GRN_Hanover_Canada/counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds")




suppressPackageStartupMessages({
  library(limma); library(fgsea); library(msigdbr)
  library(dplyr); library(tidyr); library(ggplot2); library(readr)
})

## ------------------------------- config ------------------------------------
MODEL      <- "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5"
ASSIGN_CSV <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results/sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct/iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv"   # <- swap for your

EXPR_RDS   <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Other/GRN_Hanover_Canada/counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds"
OUTDIR     <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results/RNASEQ"
MIN_FRAC   <- 0.20    # gene kept if expressed (>0) in >= this fraction of samples
PADJ_CUT   <- 0.05
set.seed(42)


## ------------------------------- input -------------------------------------
cl   <- readr::read_csv(ASSIGN_CSV, show_col_types = FALSE)
expr <- as.matrix(readRDS(EXPR_RDS))

common <- intersect(cl$PatientID, colnames(expr))
message(sprintf("assignments: %d | expression columns: %d | common: %d",
                nrow(cl), ncol(expr), length(common)))
#assignments: 183 | expression columns: 191 | common: 183
cl   <- cl[match(common, cl$PatientID), ]
expr <- expr[, common, drop = FALSE]
grp  <- factor(paste0("C", cl$Cluster), levels = paste0("C", sort(unique(cl$Cluster))))
print(table(grp))

# 
# grp
# C1 C2 C3 C4 C5 
# 25 59 29 27 43 

## gene filter: expressed in a minimum fraction of samples, non-constant
keep <- rowMeans(expr > 0) >= MIN_FRAC & matrixStats::rowSds(expr) > 0
expr <- expr[keep, ]
message(sprintf("genes retained: %d of %d", sum(keep), length(keep)))

## --------------------------- gene set collections --------------------------
gs_list <- function(df) split(unique(df$gene_symbol), df$gs_name)[
  unique(df$gs_name)]
H_df <- msigdbr(species = "Homo sapiens", collection = "H")
R_df <- msigdbr(species = "Homo sapiens", collection = "C2",
                subcollection = "CP:REACTOME")
SETS <- list(
  HALLMARK = split(H_df$gene_symbol, H_df$gs_name),
  REACTOME = split(R_df$gene_symbol, R_df$gs_name)
)
SETS <- lapply(SETS, function(s) lapply(s, unique))

## ---------------------- limma: each cluster vs the rest ---------------------
design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
fit    <- lmFit(expr, design)
others <- function(k) setdiff(levels(grp), k)
contr  <- makeContrasts(
  contrasts = vapply(levels(grp), function(k)
    sprintf("%s - (%s)/%d", k, paste(others(k), collapse = " + "),
            length(others(k))), character(1)),
  levels = design)
colnames(contr) <- levels(grp)
fit2 <- eBayes(contrasts.fit(fit, contr), trend = TRUE)

de <- bind_rows(lapply(levels(grp), function(k)
  topTable(fit2, coef = k, number = Inf, sort.by = "t") |>
    tibble::rownames_to_column("gene") |> mutate(Cluster = k)))
#write_csv(de, file.path(OUTDIR, sprintf("%s_limma_oneVsRest.csv", MODEL)))

## ------------------------------- fgsea -------------------------------------
run_fgsea <- function(k, coll) {
  tt   <- topTable(fit2, coef = k, number = Inf, sort.by = "none")
  rnk  <- sort(setNames(tt$t, rownames(tt)), decreasing = TRUE)
  fgsea(SETS[[coll]], rnk, minSize = 15, maxSize = 500, nPermSimple = 10000) |>
    as_tibble() |>
    mutate(Cluster = k, Collection = coll,
           leadingEdge = vapply(leadingEdge, paste, character(1), collapse = ";"))
}
res <- bind_rows(lapply(names(SETS), function(coll)
  bind_rows(lapply(levels(grp), run_fgsea, coll = coll))))

res <- res |>
  dplyr::mutate(pathway_label = pathway |>
           sub("^HALLMARK_", "", x = _) |> sub("^REACTOME_", "", x = _) |>
           gsub("_", " ", x = _)) |>
  dplyr::arrange(Collection, Cluster, padj) |>
  relocate(Collection, Cluster, pathway, pathway_label, NES, pval, padj, size)

# for (coll in names(SETS))
#   write_csv(filter(res, Collection == coll),
#             file.path(OUTDIR, sprintf("%s_fgsea_%s.csv", MODEL, tolower(coll))))

message("significant sets (padj < ", PADJ_CUT, ") per cluster:")
print(res |> dplyr::filter(padj < PADJ_CUT) |> dplyr::count(Collection, Cluster, direction =
                                                ifelse(NES > 0, "up", "down")) |> pivot_wider(names_from = direction,
                                                                                              values_from = n, values_fill = 0) |> as.data.frame())


## ------------------------------- figures -----------------------------------
base <- theme_minimal(base_size = 8) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(hjust = 0, face = "plain", size = 8),
        plot.subtitle = element_text(hjust = 0, size = 7, colour = "grey30"),
        axis.text = element_text(size = 6), legend.text = element_text(size = 6),
        legend.title = element_text(size = 7), strip.text = element_text(size = 7))

## (1) Hallmark NES heatmap -- pathways significant in >= 1 cluster
hm  <-dplyr:: filter(res, Collection == "HALLMARK")
sel <- hm |> group_by(pathway_label) |> dplyr::filter(any(padj < PADJ_CUT)) |> ungroup()
ord <- sel |> group_by(pathway_label) |> summarise(a = NES[which.max(abs(NES))]) |>
  dplyr:: arrange(a) |> pull(pathway_label)
sel <-dplyr:: mutate(sel, pathway_label = factor(pathway_label, levels = ord),
              lab = ifelse(is.na(padj), "n.d.",
                           ifelse(padj < PADJ_CUT, sprintf("%.1f", NES), "")))
lim <- max(abs(sel$NES), na.rm = TRUE)
p1 <- ggplot(sel, aes(Cluster, pathway_label, fill = NES)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, colour = lab == "n.d."), size = 1.9,
            show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "grey45")) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-lim, lim), na.value = "grey94",
                       name = "NES\n(+ = enriched\nin cluster)") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL,
                                            title = "Hallmark programmes separate the five sbiNBS clusters",
                                            subtitle = sprintf("limma one-vs-rest t-statistics, fgsea; NES printed where FDR < %g; n.d. = not estimable (n = %d patients)",
                                                               PADJ_CUT, length(common))) + base
ggsave(file.path(OUTDIR, "hallmark_NES_heatmap.png"), p1,
       width = 6.0, height = 0.17 * length(ord) + 1.2, dpi = 300, bg = "white")

## (2) Reactome: top 6 sets per cluster by FDR
top <- res |> filter(Collection == "REACTOME", padj < PADJ_CUT) |>
  group_by(Cluster) |> slice_min(padj, n = 6, with_ties = FALSE) |> ungroup() |>
  mutate(pathway_label = stringr::str_trunc(tolower(pathway_label), 60),
         pathway_label = tidytext::reorder_within(pathway_label, NES, Cluster))
p2 <- ggplot(top, aes(NES, pathway_label, colour = NES, size = -log10(padj))) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_point() + tidytext::scale_y_reordered() +
  facet_wrap(~ Cluster, scales = "free_y", ncol = 1) +
  scale_colour_gradient2(low = "#2166AC", mid = "grey80", high = "#B2182B",
                         midpoint = 0, guide = "none") +
  scale_size_continuous(range = c(1, 3.2), name = expression(-log[10]~FDR)) +
  labs(x = "Normalised enrichment score", y = NULL,
       title = "Strongest Reactome pathways per cluster",
       subtitle = "Top 6 sets by FDR; positive NES = up in that cluster vs the rest") + base
ggsave(file.path(OUTDIR, "reactome_top_per_cluster.png"), p2,
       width = 6.4, height = 8.0, dpi = 300, bg = "white")

message("done -> ", normalizePath(OUTDIR))

################################################################################
TOP_N    <- 5
top5 <- res |>
  dplyr::filter(!is.na(padj), padj < PADJ_CUT, NES > 0) |>
  dplyr:: group_by(Collection, Cluster) |>
  slice_max(NES, n = TOP_N, with_ties = FALSE) |>
  dplyr::  mutate(rank = row_number()) |>
  ungroup() |>
  dplyr:: select(Collection, Cluster, rank, pathway, pathway_label, NES, pval, padj,
         size, leadingEdge)

#write_csv(top5, file.path(OUTDIR, sprintf("%s_top%d_pathways.csv", MODEL, TOP_N)))

## console view
top5 |>  dplyr:: mutate(pathway_label = str_trunc(pathway_label, 52),
               NES = round(NES, 2), FDR = signif(padj, 2)) |>
  select(Collection, Cluster, rank, pathway_label, NES, FDR, size) |>
  as.data.frame() |> print(row.names = FALSE)
cat("\nsets passing FDR <", PADJ_CUT, "with NES > 0 (available to rank):\n")
res |>  dplyr:: filter(!is.na(padj), padj < PADJ_CUT, NES > 0) |>
  dplyr:: count(Collection, Cluster) |> pivot_wider(names_from = Cluster, values_from = n,
                                            values_fill = 0) |> as.data.frame() |> print(row.names = FALSE)

## ------------------------------- figure ------------------------------------
pal <- c(C1 = "#4477AA", C2 = "#228833", C3 = "#CCBB44", C4 = "#AA3377", C5 = "#66CCEE")
plt <- top5 |>
  mutate(lab = pathway_label |> tolower() |> str_trunc(46),
         lab = paste0(lab, "  "),                       # keeps text off the point
         key = paste(Collection, Cluster, lab),
         key = factor(key, levels = rev(unique(key[order(Collection, Cluster, -NES)]))))

p <- ggplot(plt, aes(NES, key, colour = Cluster)) +
  geom_segment(aes(x = 0, xend = NES, yend = key), linewidth = 0.4, alpha = 0.6) +
  geom_point(aes(size = -log10(padj))) +
  geom_text(aes(label = sprintf("%.2f", NES)), hjust = -0.45, size = 1.9,
            colour = "grey20") +
  scale_y_discrete(labels = function(x) sub("^\\S+ C[0-9] ", "", x)) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_size_continuous(range = c(1.2, 3.4), name = expression(-log[10]~FDR)) +
  ggh4x::facet_grid2(Cluster ~ Collection, scales = "free", independent = "y",
                     switch = "y") +
  expand_limits(x = 0) + scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(x = "Normalised enrichment score (one cluster vs the other four)", y = NULL,
       title = sprintf("Top %d up-enriched pathways in each sbiNBS cluster", TOP_N),
       subtitle = sprintf("fgsea on limma one-vs-rest t-statistics; FDR < %g only, ranked by NES (n = 183 patients)",
                          PADJ_CUT)) +
  theme_minimal(base_size = 8) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing.y = unit(0.4, "lines"),
        strip.text.y.left = element_text(angle = 0, size = 7),
        strip.text.x = element_text(size = 7),
        axis.text.y = element_text(size = 6), axis.text.x = element_text(size = 6),
        plot.title = element_text(size = 8), plot.subtitle = element_text(size = 7, colour = "grey30"),
        legend.position = "bottom", legend.text = element_text(size = 6),
        legend.title = element_text(size = 7))

ggsave(file.path(OUTDIR, sprintf("top%d_pathways_per_cluster.png", TOP_N)), p,
       width = 8.2, height = 5.2, dpi = 300, bg = "white")
message("done")
