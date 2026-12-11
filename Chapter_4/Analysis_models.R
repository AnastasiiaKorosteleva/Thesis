library(readr)
sbinbs_summary_table <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results/sbinbs_summary_table.csv")
dim(sbinbs_summary_table)

table(sbinbs_summary_table$network)


new <- subset(sbinbs_summary_table, grepl("top10000var|GRN1000_HC", network))
new$arm <- ifelse(grepl("GRN1000_HC", new$network), "GRN1000", "HVG10k")

# top 5
do.call(rbind, lapply(split(new, new$arm), function(d)
  head(d[order(d$pac, d$logrank_p), c("network","k","beta","pac","logrank_p","idh1_separation")], 5)))

# 
# do.call(rbind, lapply(split(new, new$arm), function(d)
#   +   head(d[order(d$pac, d$logrank_p), c("network","k","beta","pac","logrank_p","idh1_separation")], 5)))
# # A tibble: 10 × 6
# network                       k  beta    pac logrank_p idh1_separation                                                  
# * <chr>                     <dbl> <dbl>  <dbl>     <dbl> <chr>                                                            
#   1 HumIntV2_full_GRN1000_HC      5   0.8 0.0994  0.000377 out of 8 IDH1 pts: cl2=5 (PD=4, DC=1), cl3=3 (DC=2, PD=1)        
# 2 Ideker_full_GRN1000_HC        5   0.8 0.113   0.00183  out of 8 IDH1 pts: cl2=5 (PD=4, DC=1), cl3=1 (PD=1), cl5=2 (DC=2)
# 3 HumIntV2_full_GRN1000_HC      8   0.8 0.118   0.0150   out of 8 IDH1 pts: cl2=2 (PD=2), cl5=4 (PD=3, DC=1), cl6=2 (DC=2)
# 4 Ideker_full_GRN1000_HC        5   0.5 0.134   0.000286 out of 8 IDH1 pts: cl1=1 (PD=1), cl2=7 (PD=4, DC=3)              
# 5 CancerSub_full_GRN1000_HC     6   0.2 0.137   0.120    out of 8 IDH1 pts: cl5=6 (DC=3, PD=3), cl6=2 (PD=2)              
# 6 Ideker_full_top10000var       6   0.2 0.0689  0.0164   out of 8 IDH1 pts: cl4=2 (PD=2), cl6=6 (DC=3, PD=3)              
# 7 Ideker_full_top10000var       6   0.3 0.0692  0.0153   out of 8 IDH1 pts: cl3=2 (PD=2), cl6=6 (DC=3, PD=3)              
# 8 Ideker_full_top10000var       6   0.4 0.0701  0.104    out of 8 IDH1 pts: cl3=2 (PD=2), cl5=6 (DC=3, PD=3)              
# 9 Ideker_full_top10000var       5   0.2 0.0721  0.0558   out of 8 IDH1 pts: cl2=6 (DC=3, PD=3), cl3=2 (PD=2)              
# 10 Ideker_full_top10000var       6   0.5 0.0722  0.104    out of 8 IDH1 pts: cl3=2 (PD=2), cl5=6 (DC=3, PD=3)      


library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

args    <- commandArgs(trailingOnly = TRUE)
RESULTS <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/results"
sum_fp  <- if (length(args) >= 1) args[1] else file.path(RESULTS, "sbinbs_summary_table.csv")
outdir  <- if (length(args) >= 2) args[2] else dirname(sum_fp)

# Gene-set arms to show. Set to NULL to keep everything in the table.
ARMS <- c("top10000var", "GRN1000_HC")


# Reference lines on the overview figure. PAC has NO formal cut-off (it is a
# relative measure: lower is better within one sweep), so by default the line
# is the 25th percentile of THIS sweep = "best quarter by stability".
# Set a number instead (e.g. 0.10) to use a fixed value.
PAC_THRESH <- 0.13      # fixed; set to NULL to use the PAC_QUANTILE below
PAC_QUANTILE <- 0.25
P_THRESH   <- 0.05
NLP_CAP    <- 6         # colour scale of the p-panel saturates here (numbers
# in the cells always show the true value)

# How many models to label per panel (the rest stay ringed only).
LABEL_N <- 3


has_repel <- requireNamespace("ggrepel", quietly = TRUE)

# --- load & parse ------------------------------------------------------------
tab <- read_csv(sum_fp, show_col_types = FALSE)
stopifnot(all(c("network", "k", "beta", "pac", "logrank_p") %in% names(tab)))

tab <- tab %>%
  mutate(
    net     = sub("^([A-Za-z0-9]+)_.*$", "\\1", network),
    netmode = sub("^[A-Za-z0-9]+_([a-z]+)_.*$", "\\1", network),
    geneset = sub("^[A-Za-z0-9]+_[a-z]+_", "", network),
    k = as.integer(k), beta = as.numeric(beta),
    pac = as.numeric(pac), logrank_p = as.numeric(logrank_p),
    # how many clusters the IDH1 patients spread over
    idh1_clusters = lengths(regmatches(idh1_separation,
                                       gregexpr("cl[0-9]+=", idh1_separation)))
  )

if (!is.null(ARMS)) {
  keep <- tab %>% filter(geneset %in% ARMS)
  if (nrow(keep) == 0) {
    warning("none of ARMS (", paste(ARMS, collapse = ", "),
            ") found in the table -- plotting every gene-set instead: ",
            paste(unique(tab$geneset), collapse = ", "))
  } else tab <- keep
}
tab <- tab %>% filter(!is.na(pac))
stopifnot(nrow(tab) > 0)
tab$geneset <- factor(tab$geneset, levels = intersect(
  c(ARMS, sort(unique(tab$geneset))), unique(tab$geneset)))

pac_from_quantile <- is.null(PAC_THRESH)
if (pac_from_quantile)
  PAC_THRESH <- unname(quantile(tab$pac, PAC_QUANTILE, na.rm = TRUE))
pac_lab <- paste0("PAC = ", signif(PAC_THRESH, 2),
                  if (pac_from_quantile)
                    paste0(" (", PAC_QUANTILE * 100, "th pct)") else "")

cat("Models plotted:", nrow(tab), "| PAC line at", signif(PAC_THRESH, 3), "\n")
print(table(tab$geneset, tab$net))

# --- Pareto front: no other model is better on BOTH pac and logrank_p --------
pareto_flag <- function(d) {
  p <- ifelse(is.na(d$logrank_p), 1, d$logrank_p)
  vapply(seq_len(nrow(d)), function(i)
    !any(d$pac <= d$pac[i] & p <= p[i] &
           (d$pac < d$pac[i] | p < p[i])), logical(1))
}
tab <- tab %>% group_by(geneset) %>% mutate(pareto = pareto_flag(pick(everything()))) %>% ungroup()
tab <- tab %>% mutate(
  ok_pac = pac <= PAC_THRESH,
  ok_p   = !is.na(logrank_p) & logrank_p < P_THRESH,
  mark   = factor(ifelse(ok_pac & ok_p, "both",
                         ifelse(ok_pac, "stability only",
                                ifelse(ok_p, "survival only", "none"))),
                  levels = c("stability only", "survival only", "both", "none")))
tab <- tab %>% mutate(nlp = -log10(pmax(logrank_p, .Machine$double.xmin)),
                      label = paste0(net, " K", k, " \u03b2", beta),
                      score = rank(pac) + rank(-nlp))

# =============================================================================
# FIGURE 1 -- stability vs survival separation
# =============================================================================
p1 <- ggplot(tab, aes(pac, nlp)) +
  geom_hline(yintercept = -log10(P_THRESH), linetype = "dashed",
             colour = "grey45", linewidth = 0.4) +
  geom_vline(xintercept = PAC_THRESH, linetype = "dashed",
             colour = "grey45", linewidth = 0.4) +
  geom_point(aes(colour = net, shape = factor(k)), size = 2.6, alpha = 0.85) +
  facet_wrap(~ geneset, nrow = 1) +
  scale_colour_brewer(palette = "Dark2", name = "Network") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "K") +
  annotate("text", x = Inf, y = -log10(P_THRESH), label = "log-rank p = 0.05 ",
           hjust = 1.02, vjust = -0.6, size = 3, colour = "grey35") +
  annotate("text", x = PAC_THRESH, y = Inf, label = paste0(pac_lab, " "),
           hjust = 1.03, vjust = 1.4, size = 3, colour = "grey35", angle = 90) +
  labs(title = paste0("sbiNBS sweep - ", nrow(tab), " models"),
       subtitle = paste0("dashed lines = thresholds; labelled = best ", LABEL_N,
                         " models per panel inside the upper-left quadrant ",
                         "(stable AND separating)"),
       x = "PAC  (lower = more stable clustering)",
       y = expression(-log[10]~"log-rank p  (higher = better separation)")) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold"))

# Label the best LABEL_N models per panel inside the good quadrant
# (PAC <= threshold AND p < threshold), ranked by rank(pac) + rank(-nlp).
# If the quadrant is empty, fall back to the best models overall.
lab_df <- tab %>%
  group_by(geneset) %>%
  group_modify(function(d, key) {
    cand <- d %>% filter(pac <= PAC_THRESH, logrank_p < P_THRESH)
    if (nrow(cand) == 0) cand <- d
    cand %>% arrange(score) %>% head(LABEL_N)
  }) %>% ungroup()
cat("Labelled models:\n"); print(as.data.frame(
  lab_df[, c("geneset", "net", "k", "beta", "pac", "logrank_p")]))
p1 <- if (has_repel) {
  p1 + ggrepel::geom_text_repel(data = lab_df, aes(label = label), size = 2.9,
                                box.padding = 0.6, min.segment.length = 0.3,
                                segment.colour = "grey65", segment.alpha = 0.7,
                                max.overlaps = 20)
} else {
  p1 + geom_text(data = lab_df, aes(label = label), size = 2.9,
                 vjust = -1.1, hjust = 0.5)
}

ggsave(file.path(outdir, "sbinbs_sweep_overview.png"), p1,
       width = 11, height = 5.2, dpi = 200, bg = "white")

# =============================================================================
# FIGURE 2 -- the full K x beta grid, PAC and log-rank side by side
# =============================================================================
heat <- function(fill_var, label_var, title, lab, thresh, digits,
                 flip_legend = FALSE) {
  d <- tab %>% mutate(.val = .data[[fill_var]],
                      .lab = formatC(.data[[label_var]], format = "f",
                                     digits = digits),
                      .fc  = ifelse(pareto, "bold", "plain"))
  ggplot(d, aes(factor(beta), factor(k))) +
    geom_tile(aes(fill = .val), colour = "white", linewidth = 0.8) +
    geom_text(aes(label = .lab, fontface = .fc), size = 2.5, colour = "grey10") +
    facet_grid(net ~ geneset) +
    scale_fill_gradient2(name = lab, midpoint = thresh,
                         low = "#2166AC", mid = "grey96", high = "#B2182B",
                         labels = if (flip_legend) function(x) -x else waiver()) +
    labs(title = title, x = expression(beta~"(weight on mutations)"), y = "K") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(face = "bold"),
          legend.key.height = unit(1.0, "cm"))
}

# PAC: small = good -> blue below the threshold, red above it.
h1 <- heat("pac", "pac",
           paste0("Clustering stability (PAC, threshold ", PAC_THRESH, ")"),
           "PAC", PAC_THRESH, 2)
# -log10(p): large = good, so colour by the negated value (blue = better than
# the threshold) while the printed number stays the true -log10(p).
tab$nlp_neg <- -tab$nlp
h2 <- heat("nlp_neg", "nlp",
           paste0("Survival separation (-log10 p, threshold p = ", P_THRESH, ")"),
           expression(-log[10](p)), -(-log10(P_THRESH)), 1, flip_legend = TRUE)

p2 <- (h1 | h2) + plot_layout(guides = "collect") +
  plot_annotation(caption = paste0(
    "blue = better than the threshold (PAC <= ", PAC_THRESH, " / p < ", P_THRESH,
    "), red = worse | bold number = Pareto-optimal"))
ggsave(file.path(outdir, "sbinbs_sweep_grid.png"), p2,
       width = 14, height = 8, dpi = 200, bg = "white")

# =============================================================================
# best-models table
# =============================================================================
best <- tab %>%
  group_by(geneset) %>%
  arrange(pac, logrank_p, .by_group = TRUE) %>%
  mutate(rank_pac = row_number()) %>%
  filter(pareto | rank_pac <= 5) %>%
  select(geneset, net, k, beta, pac, logrank_p, nlp, pareto, mark,
         idh1_clusters, idh1_separation, model) %>%
  ungroup()
# write_csv(best, file.path(outdir, "sbinbs_best_models.csv"))

cat("\nSaved:\n ", file.path(outdir, "sbinbs_sweep_overview.png"),
    "\n ", file.path(outdir, "sbinbs_sweep_grid.png"),
    "\n ", file.path(outdir, "sbinbs_best_models.csv"), "\n\n")
print(as.data.frame(best %>% filter(pareto) %>%
                      select(geneset, net, k, beta, pac, logrank_p)))





#############################################################################


MODELS <- c(
  "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5",
  "iCCA-sbiNBS_HumIntV2_full_GRN1000_HC_BETA_0.80_CL_8"
)

#############################################################################

project_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS"
data_dir    <- file.path(project_dir, "Data")
results_dir <- file.path(project_dir, "results")

binary_file        <- file.path(data_dir, "Combined_binary_matrix.csv")
clinical_file      <- file.path(data_dir, "Combined_clinical.csv")       # OS
clinical_idh1_file <- file.path(data_dir, "Combined_clinical_IDH1.csv")  # IDH1_response
idh1_response_col  <- "IDH1_response"
os_time_col  <- "OS_MONTHS"
os_event_col <- "OS_STATUS"
time_unit    <- "months"

top_n_genes_per_cluster  <- 20L
gene_frequency_name_size <- 10

################################################################################
# PACKAGES
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(stringr); library(ggplot2); library(tidytext)
  library(survival); library(survminer)
})
has_ggh4x <- requireNamespace("ggh4x", quietly = TRUE)   # coloured facet strips

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0L) MODELS <- args

gene_dir <- file.path(results_dir, "gene_freq_plots")
km_dir   <- file.path(results_dir, "km_plots")


cluster_colors <- c("1" = "red",     "2" = "#4DAF4A", "3" = "#1B9E77",
                    "4" = "#377EB8", "5" = "#984EA3", "6" = "#E6AB02",
                    "7" = "#A6CEE3", "8" = "#FF7F00")

################################################################################
# HELPERS
################################################################################

sort_cluster_values <- function(x) {
  v <- unique(as.character(x)); n <- suppressWarnings(as.numeric(v))
  if (length(v) > 0L && all(!is.na(n))) v[order(n)] else sort(v)
}

# Find a model file inside the dated results sub-folder (no date pasting).
find_model_file <- function(model_tag, suffix) {
  m <- Sys.glob(file.path(results_dir, "*", paste0(model_tag, suffix)))
  if (length(m) == 0L)
    m <- Sys.glob(file.path(results_dir, paste0(model_tag, suffix)))
  if (length(m) == 0L)
    stop("No ", model_tag, suffix, " found under ", results_dir)
  m[length(m)]
}

read_cluster_assignments <- function(input_file) {
  x <- readr::read_csv(input_file, show_col_types = FALSE, progress = FALSE)
  id_col <- c("PatientID", "PatID", "Sample.ID", "SampleID", "sample")
  cl_col <- c("Cluster", "ConsensusCluster", "spectralClustering_mutation", "class")
  id_col <- id_col[id_col %in% names(x)][1]
  cl_col <- cl_col[cl_col %in% names(x)][1]
  if (is.na(id_col) || is.na(cl_col))
    stop("Could not identify patient-ID / cluster columns in: ", input_file)
  x <- x %>%
    dplyr::transmute(PatID   = str_trim(as.character(.data[[id_col]])),
                     Cluster = str_trim(as.character(.data[[cl_col]]))) %>%
    dplyr::mutate(Cluster = sub("^Class[_ ]?", "", Cluster)) %>%
    dplyr::filter(!is.na(PatID), PatID != "", !is.na(Cluster), Cluster != "")
  if (anyDuplicated(x$PatID)) stop("Duplicated patient IDs in: ", input_file)
  lv <- sort_cluster_values(x$Cluster)
  x$Cluster <- factor(x$Cluster, levels = lv)
  x
}

palette_for <- function(levels_chr) {
  pal <- cluster_colors[levels_chr]
  if (any(is.na(pal)))
    pal[is.na(pal)] <- grDevices::hcl.colors(sum(is.na(pal)), "Dark 3")
  unname(pal)
}

save_ggplot_png <- function(plot_object, filename, width, height, res = 600) {
  grDevices::png(filename, width = width, height = height, units = "in", res = res)
  print(plot_object); grDevices::dev.off()
}

# "progressive disease" -> "PD", "disease control" -> "DC" (pipeline convention)
resp_to_short <- function(x) {
  x <- str_trim(as.character(x))
  x[is.na(x) | x == "" | tolower(x) %in% c("na", "nan")] <- NA_character_
  out <- vapply(strsplit(x, "\\s+"), function(p) {
    p <- p[p != ""]
    if (length(p) == 0L) NA_character_
    else paste0(toupper(substr(p, 1, 1)), collapse = "")
  }, character(1))
  out[is.na(x)] <- NA_character_
  out
}

# Per-cluster IDH1 PD/DC counts -> strip label suffix + strip fill colour.
idh1_strip_table <- function(clusters) {
  lv <- levels(clusters$Cluster)
  tbl <- tibble(Cluster = lv, PD = 0L, DC = 0L)
  if (file.exists(clinical_idh1_file)) {
    clin <- readr::read_csv(clinical_idh1_file, show_col_types = FALSE,
                            progress = FALSE, guess_max = 100000)
    cid <- c("PatID", "PatientID", "Sample.ID", "SampleID", "sample")
    cid <- cid[cid %in% names(clin)][1]
    if (!is.na(cid) && idh1_response_col %in% names(clin)) {
      idh1 <- clin %>%
        dplyr::transmute(PatID = str_trim(as.character(.data[[cid]])),
                         resp  = resp_to_short(.data[[idh1_response_col]])) %>%
        dplyr::filter(!is.na(resp)) %>%
        dplyr::inner_join(clusters, by = "PatID")
      if (nrow(idh1) > 0L) {
        cnt <- idh1 %>% dplyr::count(Cluster, resp, name = "n") %>%
          tidyr::pivot_wider(names_from = resp, values_from = n, values_fill = 0) %>%
          dplyr::mutate(Cluster = as.character(Cluster))
        if (!"PD" %in% names(cnt)) cnt$PD <- 0L
        if (!"DC" %in% names(cnt)) cnt$DC <- 0L
        tbl <- tibble(Cluster = lv) %>%
          dplyr::left_join(cnt, by = "Cluster") %>%
          dplyr::mutate(PD = tidyr::replace_na(PD, 0L),
                        DC = tidyr::replace_na(DC, 0L))
        message("  IDH1 patients mapped to clusters: ", nrow(idh1))
      }
    }
  }
  tbl %>% dplyr::mutate(
    idh1_class = dplyr::case_when(PD == 0 & DC == 0 ~ "none",
                                  PD >  DC          ~ "PD-dominant",
                                  DC >  PD          ~ "DC-dominant",
                                  TRUE              ~ "mixed PD/DC"),
    strip_fill = dplyr::case_when(idh1_class == "PD-dominant" ~ "#F4A582",
                                  idh1_class == "DC-dominant" ~ "#4DAF9A",
                                  idh1_class == "mixed PD/DC" ~ "#E6AB02",
                                  TRUE                        ~ "grey95"),
    idh1_suffix = dplyr::if_else(PD + DC > 0,
                                 paste0("  [IDH1: PD=", PD, ", DC=", DC, "]"), ""))
}

################################################################################
# A. TOP MUTATED GENES PER CLUSTER
################################################################################

gene_freq_plot <- function(model_tag) {
  clusters <- read_cluster_assignments(
    find_model_file(model_tag, "_cluster_assignments.csv"))
  
  bm <- readr::read_csv(binary_file, show_col_types = FALSE, progress = FALSE)
  bm_id <- c("Tumor_Sample_Barcode", "PatientID", "PatID", "SampleID",
             "Sample.ID", "sample")
  bm_id <- bm_id[bm_id %in% names(bm)][1]
  if (is.na(bm_id)) bm_id <- names(bm)[1]          # unnamed first column
  bm <- bm %>% dplyr::rename(PatID = dplyr::all_of(bm_id)) %>%
    dplyr::mutate(PatID = str_trim(as.character(PatID)))
  
  merged <- dplyr::inner_join(bm, clusters, by = "PatID")
  if (nrow(merged) == 0L)
    stop("No overlap between the binary matrix and cluster assignments.")
  message("  patients matched to the mutation matrix: ", nrow(merged))
  
  sizes <- merged %>% dplyr::distinct(PatID, Cluster) %>%
    dplyr::count(Cluster, name = "cluster_size")
  
  counts <- merged %>%
    tidyr::pivot_longer(-c(PatID, Cluster), names_to = "Gene",
                        values_to = "Mutated") %>%
    dplyr::mutate(Mutated = suppressWarnings(as.numeric(Mutated))) %>%
    dplyr::filter(Mutated == 1) %>%
    dplyr::count(Cluster, Gene, name = "n") %>%
    dplyr::left_join(sizes, by = "Cluster") %>%
    dplyr::mutate(percentage = 100 * n / cluster_size)
  
  top <- counts %>% dplyr::group_by(Cluster) %>%
    dplyr::slice_max(order_by = n, n = top_n_genes_per_cluster,
                     with_ties = FALSE) %>%
    dplyr::mutate(Gene  = tidytext::reorder_within(Gene, n, Cluster),
                  label = paste0(n, " (", round(percentage, 1), "%)")) %>%
    dplyr::ungroup()
  
  readr::write_csv(
    top %>% dplyr::mutate(Gene = sub("___.*$", "", as.character(Gene))),
    file.path(gene_dir, paste0("top_gene_frequencies_", model_tag, ".csv")))
  
  facet_lv <- levels(clusters$Cluster)
  facet_lv <- facet_lv[facet_lv %in% as.character(top$Cluster)]
  strip <- idh1_strip_table(clusters) %>%
    dplyr::filter(Cluster %in% facet_lv) %>%
    dplyr::arrange(match(Cluster, facet_lv)) %>%
    dplyr::left_join(sizes %>% dplyr::mutate(Cluster = as.character(Cluster)),
                     by = "Cluster")
  strip_labels <- setNames(
    paste0("Cluster ", strip$Cluster, " (n=", strip$cluster_size, ")",
           strip$idh1_suffix), strip$Cluster)
  
  p <- ggplot(top, aes(x = n, y = Gene, fill = Cluster)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = label), hjust = -0.08, size = 2.6) +
    tidytext::scale_y_reordered() +
    scale_fill_manual(values = cluster_colors, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.32))) +
    labs(title = paste0("Top mutated genes by cluster\n", model_tag),
         subtitle = paste0("strip colour = IDH1 content: PD-dominant (salmon) / ",
                           "DC-dominant (teal) / mixed (gold) / none (grey)"),
         x = "Number of altered patients", y = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          strip.background = element_rect(colour = "grey40"),
          strip.text = element_text(face = "bold", size = 9),
          axis.text.y = element_text(size = gene_frequency_name_size,
                                     face = "bold", colour = "black"),
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 8.5),
          plot.margin = margin(10, 30, 10, 10))
  
  p <- p + if (has_ggh4x) {
    ggh4x::facet_wrap2(
      ~Cluster, scales = "free_y", ncol = 2,
      labeller = labeller(Cluster = function(x) strip_labels[as.character(x)]),
      strip = ggh4x::strip_themed(
        background_x = ggh4x::elem_list_rect(fill = strip$strip_fill)))
  } else {
    facet_wrap(~Cluster, scales = "free_y", ncol = 2,
               labeller = labeller(Cluster = function(x) strip_labels[as.character(x)]))
  }
  
  h <- max(6, 3.4 * ceiling(length(facet_lv) / 2))
  save_ggplot_png(p, file.path(gene_dir,
                               paste0("A_gene_frequencies_", model_tag, ".png")),
                  width = 7, height = h)
  invisible(p)
}

################################################################################
# B. KAPLAN-MEIER BY CLUSTER
################################################################################

km_plot <- function(model_tag) {
  clusters <- read_cluster_assignments(
    find_model_file(model_tag, "_cluster_assignments.csv"))
  
  clin <- readr::read_csv(clinical_file, show_col_types = FALSE,
                          progress = FALSE, guess_max = 100000)
  stopifnot("PatID" %in% names(clin), os_time_col %in% names(clin),
            os_event_col %in% names(clin))
  surv_df <- clin %>%
    dplyr::transmute(PatID = str_trim(as.character(PatID)),
                     time  = suppressWarnings(as.numeric(.data[[os_time_col]])),
                     event = suppressWarnings(as.integer(.data[[os_event_col]]))) %>%
    dplyr::filter(!is.na(time), !is.na(event))
  
  dat <- dplyr::inner_join(clusters, surv_df, by = "PatID") %>%
    dplyr::mutate(Cluster = droplevels(Cluster))
  message("  patients in KM: ", nrow(dat), " across ",
          nlevels(dat$Cluster), " clusters")
  
  fit <- survival::survfit(survival::Surv(time, event) ~ Cluster, data = dat)
  lr  <- survival::survdiff(survival::Surv(time, event) ~ Cluster, data = dat)
  lr_p <- 1 - stats::pchisq(lr$chisq, df = length(lr$n) - 1)
  message(sprintf("  multivariate log-rank p = %.4g", lr_p))
  
  gg <- survminer::ggsurvplot(
    fit, data = dat, palette = palette_for(levels(dat$Cluster)),
    legend.title = "Cluster",
    legend.labs = paste("Cluster", levels(dat$Cluster)),
    pval = TRUE, pval.method = TRUE, conf.int = FALSE,
    risk.table = TRUE, risk.table.height = 0.30, risk.table.y.text = FALSE,
    censor.shape = "|", censor.size = 3,
    xlab = paste0("Overall survival (", time_unit, ")"),
    ylab = "Survival probability",
    title = paste0("Kaplan-Meier by cluster\n", model_tag),
    ggtheme = theme_classic(base_size = 12))
  
  grDevices::png(file.path(km_dir, paste0("KM_", model_tag, ".png")),
                 width = 8, height = 8, units = "in", res = 600)
  print(gg); grDevices::dev.off()
  
  # per-cluster n / events / median OS (median comes from the survfit table)
  st <- as.data.frame(summary(fit)$table)
  st$Cluster <- sub("^Cluster=", "", rownames(st))
  tbl <- dat %>% dplyr::group_by(Cluster) %>%
    dplyr::summarise(n = dplyr::n(), events = sum(event), .groups = "drop") %>%
    dplyr::mutate(Cluster = as.character(Cluster)) %>%
    dplyr::left_join(st[, c("Cluster", "median")], by = "Cluster") %>%
    dplyr::rename(median_OS = median)
  readr::write_csv(tbl, file.path(km_dir, paste0("KM_table_", model_tag, ".csv")))
  print(as.data.frame(tbl))
  
  tibble(model = model_tag, n_patients = nrow(dat),
         n_clusters = nlevels(dat$Cluster), logrank_p = lr_p,
         min_cluster_size = min(tbl$n), max_cluster_size = max(tbl$n))
}

################################################################################
# RUN
################################################################################

summaries <- lapply(MODELS, function(tag) {
  message("\n=== ", tag, " ===")
  gene_freq_plot(tag)
  km_plot(tag)
})
summary_tbl <- dplyr::bind_rows(summaries)
readr::write_csv(summary_tbl,
                 file.path(km_dir, "KM_summary_selected_models.csv"))
message("\nDone. Figures in:\n  ", gene_dir, "\n  ", km_dir)
print(as.data.frame(summary_tbl))
