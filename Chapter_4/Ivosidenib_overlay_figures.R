suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(readr)
  library(readxl); library(ggplot2); library(msigdbr); library(patchwork)
})

cfg <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}

# -----------------------------------------------------------------------------
# 0. CONFIGURATION
# -----------------------------------------------------------------------------
BASE <- cfg("IVO_BASE", "/mnt/8TB/Projects/PRECEDENCE/Anastasiia")

CLUSTER_CSV <- cfg("IVO_CLUSTER_CSV", file.path(
  BASE, "Projects/Main/MultiNBS/results",
  "sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct",
  "iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv"))

EXPR_RDS <- cfg("IVO_EXPR_RDS", file.path(
  BASE, "Projects/Other/GRN_Hanover_Canada",
  "counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds"))

ID_MAP_XLSX <- cfg("IVO_ID_MAP_XLSX", file.path(
  BASE, "Projects/Main/Stratification_paper_final/data/IDs.xlsx"))

RESPONSE_CSV <- cfg("IVO_RESPONSE_CSV", file.path(
  BASE, "Projects/Main/MultiNBS/Data/Combined_clinical_IDH1.csv"))

# Optional: patient-by-gene binary alteration matrix, used only to label IDH1
# status. Set to "" to skip; the IDH1 column name is taken from IDH1_COLUMN.
DNA_BINARY_CSV <- cfg("IVO_DNA_BINARY_CSV", file.path(
  BASE, "Projects/Main/Stratification_paper_final/data/Combined_binary_matrix.csv"))
IDH1_COLUMN <- "IDH1"

# Background cohort drawn behind the treated patients:
#   "all"     every RNA-seq patient
#   "IDH1mut" only IDH1-altered patients (needs DNA_BINARY_CSV); the treated
#             patients are IDH1-mutant by definition, so this is the matched
#             comparator. Falls back to "all" with a message if status is absent.
BACKGROUND <- cfg("IVO_BACKGROUND", "all")

OUT_DIR <- cfg("IVO_OUT_DIR", file.path(
  BASE, "Projects/Main/MultiNBS/results/Ivosidenib_overlay"))

# --- what gets plotted -------------------------------------------------------
# Hallmark entries are taken from MSigDB; "genes" entries are literal lists and
# are never orthogonalised. Edit freely: every figure and table below is driven
# by this object, so adding an entry adds it everywhere.
SIGNATURES <- list(
  IFN_ALPHA = list(label = "IFN-alpha score (Hallmark)",
                   hallmark = "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
  IFN_GAMMA = list(label = "IFN-gamma score (Hallmark)",
                   hallmark = "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
  MHC_I     = list(label = "MHC-I / antigen presentation",
                   genes = c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "B2M",
                             "TAP1", "TAP2", "TAPBP", "PSMB8", "PSMB9",
                             "NLRC5", "CALR", "CANX", "ERAP1")),
  MHC_II    = list(label = "MHC-II / antigen presentation",
                   genes = c("CIITA", "HLA-DRA", "HLA-DRB1", "HLA-DPA1",
                             "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DMA",
                             "HLA-DMB", "CD74")),
  T_CHEMOKINES = list(label = "T-cell chemokines (CXCL9/10/11)",
                      genes = c("CXCL9", "CXCL10", "CXCL11")),
  CYTOLYTIC = list(label = "Cytotoxic T / NK programme",
                   genes = c("CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1",
                             "NKG7", "KLRD1", "IFNG")),
  CHECKPOINT = list(label = "Immune checkpoints",
                    genes = c("CTLA4", "PDCD1", "CD274", "PDCD1LG2", "LAG3",
                              "HAVCR2", "TIGIT", "BTLA")),
  TGF_BETA  = list(label = "TGF-beta score (Hallmark)",
                   hallmark = "HALLMARK_TGF_BETA_SIGNALING"),
  CAF       = list(label = "CAF / fibroblast TGF-beta response",
                   genes = c("FAP", "POSTN", "ACTA2", "COL11A1", "COL1A1",
                             "COL5A1", "TAGLN", "THBS2", "PDGFRB")),
  HYPOXIA   = list(label = "Hypoxia score (Hallmark)",
                   hallmark = "HALLMARK_HYPOXIA"),
  HIF_TARGETS = list(label = "HIF target genes",
                     genes = c("VEGFA", "CA9", "SLC2A1", "LDHA", "PGK1",
                               "ADM", "NDRG1", "EGLN3")),
  HEPATOCYTE = list(label = "Hepatocyte differentiation",
                    genes = c("ALB", "APOA1", "APOB", "TTR", "TF", "SERPINA1",
                              "CYP2E1", "HNF4A", "HNF1A")),
  BILIARY   = list(label = "Biliary / progenitor markers",
                   genes = c("KRT19", "KRT7", "SOX9", "PROM1", "EPCAM", "CD24"))
)

# Single genes: all are plotted in the faceted overview, GENE_FOCUS genes also
# get a figure of their own.
GENE_PANEL <- c("EGLN3", "TET2", "IFNGR1", "CXCL9", "CXCL10", "CXCL11",
                "CTLA4", "CD274", "PDCD1", "CD8A", "HNF4A", "IDH1", "IDH2",
                "D2HGDH", "L2HGDH", "NAMPT", "NAPRT", "VEGFA", "CA9", "FGFR2")
GENE_FOCUS <- c("EGLN3")

# Optional CollecTRI / PROGENy activities (decoupleR), as in Additional_Analysis.R.
USE_DECOUPLER <- as.logical(cfg("IVO_USE_DECOUPLER", "TRUE"))
TF_OF_INTEREST   <- c("HNF4A", "STAT1", "IRF1", "SMAD3", "HIF1A", "MYC")
PATH_OF_INTEREST <- c("TGFb", "JAK-STAT", "MAPK", "Hypoxia")

# --- look and feel -----------------------------------------------------------
BASE_SIZE    <- 15           # global font size
TITLE_SIZE   <- 16           # signature / gene caption, identical on every figure
TITLE_COLOUR <- "grey15"
POINT_SIZE   <- 2.4
POINT_ALPHA  <- 0.9
MARK_SIZE    <- 5.4          # DC / PD symbols
MARK_STROKE  <- 2.0
DPI          <- 400
WRITE_EPS    <- TRUE         # vector EPS alongside PNG/PDF
# Bright, high-contrast cluster palette (points are drawn as filled circles with
# a thin white edge, which keeps them saturated without turning the panel muddy).
CLUSTER_COLORS <- c(C1 = "#2E6FE8", C2 = "#17B26A", C3 = "#F5B301",
                    C4 = "#E8368F", C5 = "#00BCD4")

DC_LABEL <- cfg("IVO_DC_LABEL", "disease control (1 CR, 2 SD)")
PD_LABEL <- "progressive disease"

ORTHOGONALISE <- TRUE        # Hallmark sets reduced to genes unique within the panel
SELECTED_PROGRAMMES <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_BILE_ACID_METABOLISM",
  "HALLMARK_XENOBIOTIC_METABOLISM", "HALLMARK_FATTY_ACID_METABOLISM"
)

MIN_GENES_PER_SCORE <- 3L
JITTER_SEED <- 42
set.seed(JITTER_SEED)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

clean_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "no sequencing", "No sequencing", "-")] <- NA_character_
  x
}

# -----------------------------------------------------------------------------
# 1. INPUT: clusters, expression, ID map, ivosidenib responses, IDH1 status
# -----------------------------------------------------------------------------
clusters0 <- readr::read_csv(CLUSTER_CSV, show_col_types = FALSE)
stopifnot(all(c("PatientID", "Cluster") %in% names(clusters0)))
clusters <- clusters0 %>%
  transmute(FMI_Order_ID = clean_id(PatientID),
            Cluster = paste0("C", sub("^C", "", as.character(Cluster)))) %>%
  filter(!is.na(FMI_Order_ID))
if (anyDuplicated(clusters$FMI_Order_ID)) stop("duplicated IDs in cluster assignments")

expr0 <- as.matrix(readRDS(EXPR_RDS))
storage.mode(expr0) <- "numeric"
if (anyDuplicated(rownames(expr0)) || anyDuplicated(colnames(expr0)))
  stop("duplicate gene or sample IDs in the expression matrix")

common <- intersect(clusters$FMI_Order_ID, colnames(expr0))
message(sprintf("expression columns: %d | cluster assignments: %d | matched: %d",
                ncol(expr0), nrow(clusters), length(common)))
if (!length(common)) stop("no overlap between cluster IDs and expression columns")
expr <- expr0[, common, drop = FALSE]
clusters <- clusters %>% slice(match(common, FMI_Order_ID))
stopifnot(identical(colnames(expr), clusters$FMI_Order_ID))
print(table(clusters$Cluster))

idmap <- readxl::read_excel(ID_MAP_XLSX) %>%
  transmute(FMI_Order_ID = clean_id(FMI_Order_ID),
            PatID_RNAseq = clean_id(PatID_RNAseq)) %>%
  filter(!is.na(FMI_Order_ID), !is.na(PatID_RNAseq)) %>%
  distinct()

response_raw <- readr::read_csv(RESPONSE_CSV, show_col_types = FALSE)
resp_id_col <- intersect(c("PatID", "PatientID", "PatID_RNAseq", "FMI_Order_ID"),
                         names(response_raw))[1]
resp_val_col <- intersect(c("IDH1_response", "Response"), names(response_raw))[1]
if (is.na(resp_id_col) || is.na(resp_val_col))
  stop("response file needs a patient ID column and an IDH1_response column")

response <- response_raw %>%
  transmute(resp_id = clean_id(.data[[resp_id_col]]),
            Response = case_when(
              tolower(trimws(.data[[resp_val_col]])) %in% c("disease control", "dc") ~ "DC",
              tolower(trimws(.data[[resp_val_col]])) %in% c("progressive disease", "pd") ~ "PD",
              TRUE ~ NA_character_)) %>%
  filter(!is.na(resp_id), !is.na(Response)) %>%
  distinct(resp_id, .keep_all = TRUE)

# The response file may carry RNAseq IDs or FMI order IDs; resolve both ways.
resolve_to_expr <- function(ids) {
  out <- ifelse(ids %in% colnames(expr), ids, NA_character_)
  need <- is.na(out)
  if (any(need)) out[need] <- idmap$FMI_Order_ID[match(ids[need], idmap$PatID_RNAseq)]
  need <- is.na(out)
  if (any(need)) out[need] <- idmap$PatID_RNAseq[match(ids[need], idmap$FMI_Order_ID)]
  out[!out %in% colnames(expr)] <- NA_character_
  out
}
response <- response %>% mutate(FMI_Order_ID = resolve_to_expr(resp_id))
if (any(is.na(response$FMI_Order_ID)))
  message("treated patients without an expression column: ",
          paste(response$resp_id[is.na(response$FMI_Order_ID)], collapse = ", "))
response <- response %>% filter(!is.na(FMI_Order_ID))
message(sprintf("treated patients overlaid: %d (DC %d, PD %d)",
                nrow(response), sum(response$Response == "DC"),
                sum(response$Response == "PD")))

# IDH1 status, for the matched-background option and for the values table.
idh1 <- tibble(FMI_Order_ID = colnames(expr), IDH1_status = NA_character_)
if (nzchar(DNA_BINARY_CSV) && file.exists(DNA_BINARY_CSV)) {
  dna0 <- readr::read_csv(DNA_BINARY_CSV, show_col_types = FALSE)
  dna_id <- intersect(c("PatientID", "PatID", "Patient_ID", "FMI_Order_ID"), names(dna0))[1]
  if (!is.na(dna_id) && IDH1_COLUMN %in% names(dna0)) {
    dna <- dna0 %>%
      transmute(dna_id = clean_id(.data[[dna_id]]),
                IDH1 = suppressWarnings(as.numeric(.data[[IDH1_COLUMN]]))) %>%
      filter(!is.na(dna_id)) %>%
      mutate(FMI_Order_ID = resolve_to_expr(dna_id)) %>%
      filter(!is.na(FMI_Order_ID)) %>%
      distinct(FMI_Order_ID, .keep_all = TRUE)
    idh1 <- idh1 %>%
      select(-IDH1_status) %>%
      left_join(dna %>% transmute(FMI_Order_ID,
                                  IDH1_status = ifelse(IDH1 > 0, "IDH1-mut", "IDH1-wt")),
                by = "FMI_Order_ID")
    message(sprintf("IDH1 status available for %d patients (%d mutant)",
                    sum(!is.na(idh1$IDH1_status)),
                    sum(idh1$IDH1_status == "IDH1-mut", na.rm = TRUE)))
  } else message("DNA matrix has no usable ID or ", IDH1_COLUMN, " column; IDH1 status skipped")
} else message("DNA_BINARY_CSV not found; IDH1 status skipped")

# -----------------------------------------------------------------------------
# 2. SCORES: mean cohort-wide z-score per signature, single genes, activities
# -----------------------------------------------------------------------------
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H") %>%
  select(gs_name, gene_symbol) %>% distinct()
hm_sets <- split(hallmark$gene_symbol, hallmark$gs_name)
hm_sets <- hm_sets[intersect(SELECTED_PROGRAMMES, names(hm_sets))]
if (ORTHOGONALISE) {
  unique_genes <- names(which(table(unlist(hm_sets, use.names = FALSE)) == 1))
  hm_sets <- lapply(hm_sets, function(x) intersect(x, unique_genes))
}

sig_genes <- lapply(SIGNATURES, function(s) {
  if (!is.null(s$hallmark)) {
    if (!s$hallmark %in% names(hm_sets))
      stop("Hallmark set not in SELECTED_PROGRAMMES: ", s$hallmark)
    hm_sets[[s$hallmark]]
  } else s$genes
})

expr_z <- t(scale(t(expr)))            # z-score each gene across the cohort
expr_z[!is.finite(expr_z)] <- 0

score_one <- function(genes) {
  hits <- intersect(genes, rownames(expr_z))
  if (length(hits) < MIN_GENES_PER_SCORE) return(rep(NA_real_, ncol(expr_z)))
  colMeans(expr_z[hits, , drop = FALSE])
}
scores <- as_tibble(lapply(sig_genes, score_one))

coverage <- tibble(Signature = names(sig_genes),
                   n_genes_in_set = vapply(sig_genes, length, integer(1)),
                   n_genes_found = vapply(sig_genes, function(g)
                     length(intersect(g, rownames(expr_z))), integer(1)))
print(as.data.frame(coverage))
readr::write_csv(coverage, file.path(OUT_DIR, "Signature_gene_coverage.csv"))
dropped <- coverage$Signature[coverage$n_genes_found < MIN_GENES_PER_SCORE]
if (length(dropped)) message("signatures with too few genes, dropped: ",
                             paste(dropped, collapse = ", "))

genes_missing <- setdiff(GENE_PANEL, rownames(expr))
if (length(genes_missing))
  message("genes absent from the expression matrix: ", paste(genes_missing, collapse = ", "))
genes_use <- intersect(GENE_PANEL, rownames(expr))
gene_vals <- as_tibble(t(expr[genes_use, , drop = FALSE]))

act <- NULL
if (USE_DECOUPLER && requireNamespace("decoupleR", quietly = TRUE)) {
  ok <- all(c("get_collectri", "get_progeny", "run_ulm") %in%
              getNamespaceExports("decoupleR"))
  if (ok) {
    act <- tryCatch({
      tf_net   <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
      path_net <- decoupleR::get_progeny(organism = "human", top = 500)
      tf_acts <- decoupleR::run_ulm(mat = expr, network = tf_net, .source = "source",
                                    .target = "target", .mor = "mor", minsize = 5)
      path_acts <- decoupleR::run_ulm(mat = expr, network = path_net, .source = "source",
                                      .target = "target", .mor = "weight", minsize = 5)
      wide <- function(d, prefix, keep) {
        d %>% filter(source %in% keep) %>%
          transmute(FMI_Order_ID = as.character(condition),
                    key = paste0(prefix, source), score = as.numeric(score)) %>%
          pivot_wider(names_from = key, values_from = score)
      }
      full_join(wide(tf_acts, "TF_", TF_OF_INTEREST),
                wide(path_acts, "PATH_", PATH_OF_INTEREST), by = "FMI_Order_ID")
    }, error = function(e) { message("decoupleR step skipped: ", conditionMessage(e)); NULL })
  } else message("installed decoupleR lacks get_collectri/get_progeny/run_ulm; skipped")
} else if (USE_DECOUPLER) message("decoupleR not installed; TF / PROGENy panels skipped")

dat <- bind_cols(tibble(FMI_Order_ID = colnames(expr), Cluster = clusters$Cluster),
                 scores, gene_vals) %>%
  left_join(idh1, by = "FMI_Order_ID") %>%
  left_join(response %>% select(FMI_Order_ID, Response), by = "FMI_Order_ID")
if (!is.null(act)) dat <- dat %>% left_join(act, by = "FMI_Order_ID")
dat <- dat %>% mutate(Cluster = factor(Cluster, levels = sort(unique(Cluster))))

act_feats <- if (is.null(act)) character(0) else setdiff(names(act), "FMI_Order_ID")
sig_feats <- setdiff(names(scores), dropped)
all_feats <- c(sig_feats, act_feats, genes_use)

# Labels used in titles and facet strips.
act_label <- function(f) ifelse(grepl("^TF_", f),
                                paste0(sub("^TF_", "", f), " activity (CollecTRI)"),
                                paste0(sub("^PATH_", "", f), " activity (PROGENy)"))
FEATURE_LABEL <- c(vapply(SIGNATURES, function(s) s$label, character(1)),
                   setNames(act_label(act_feats), act_feats),
                   setNames(paste0(genes_use, " (log2 expression)"), genes_use))
lab_of <- function(f) ifelse(f %in% names(FEATURE_LABEL), FEATURE_LABEL[f], f)

# Background cohort actually drawn behind the marks.
bg <- dat
if (identical(BACKGROUND, "IDH1mut")) {
  if (all(is.na(dat$IDH1_status))) {
    message("BACKGROUND='IDH1mut' requested but IDH1 status is missing; using all patients")
  } else {
    bg <- dat %>% filter(IDH1_status == "IDH1-mut" | !is.na(Response))
    message("background restricted to IDH1-mutant patients: ", nrow(bg))
  }
}
readr::write_csv(dat, file.path(OUT_DIR, "Ivosidenib_overlay_values.csv"))

# -----------------------------------------------------------------------------
# 3. STATISTICS
# -----------------------------------------------------------------------------
feature_stats <- function(df, feature) {
  v <- df[[feature]]; ok <- is.finite(v)
  kw <- if (sum(ok) > 5 && n_distinct(df$Cluster[ok]) > 1)
    kruskal.test(v[ok] ~ droplevels(df$Cluster[ok])) else list(p.value = NA_real_)
  tr <- df %>% filter(!is.na(Response), is.finite(.data[[feature]]))
  n1 <- sum(tr$Response == "DC"); n2 <- sum(tr$Response == "PD")
  if (n1 > 0 && n2 > 0) {
    wt <- suppressWarnings(wilcox.test(tr[[feature]][tr$Response == "DC"],
                                       tr[[feature]][tr$Response == "PD"], exact = TRUE))
    p_floor <- 2 / choose(n1 + n2, min(n1, n2))
    delta <- median(tr[[feature]][tr$Response == "DC"]) -
      median(tr[[feature]][tr$Response == "PD"])
  } else { wt <- list(p.value = NA_real_); p_floor <- NA_real_; delta <- NA_real_ }
  tibble(feature = feature, label = unname(lab_of(feature)), n_cohort = sum(ok),
         kruskal_p = kw$p.value, n_DC = n1, n_PD = n2,
         median_diff_DC_minus_PD = delta, wilcox_DC_vs_PD_p = wt$p.value,
         p_floor = p_floor)
}
stats_tbl <- bind_rows(lapply(all_feats, function(f) feature_stats(bg, f))) %>%
  mutate(kruskal_q_BH = p.adjust(kruskal_p, "BH"),
         wilcox_q_BH = p.adjust(wilcox_DC_vs_PD_p, "BH"))
print(as.data.frame(stats_tbl %>% select(feature, kruskal_p, wilcox_DC_vs_PD_p) %>% head(12)))
readr::write_csv(stats_tbl, file.path(OUT_DIR, "Ivosidenib_overlay_statistics.csv"))

# Percentile of each treated patient inside its own cluster, per signature.
pct_tbl <- bg %>%
  select(FMI_Order_ID, Cluster, Response, all_of(c(sig_feats, act_feats))) %>%
  pivot_longer(all_of(c(sig_feats, act_feats)), names_to = "feature", values_to = "value") %>%
  filter(is.finite(value)) %>%
  group_by(Cluster, feature) %>%
  mutate(percentile = 100 * (rank(value, ties.method = "average") - 0.5) / n()) %>%
  ungroup() %>%
  filter(!is.na(Response))
readr::write_csv(pct_tbl, file.path(OUT_DIR, "Treated_patient_percentiles.csv"))

# Are the treated patients distributed across clusters like the rest of cohort?
mix <- dat %>% mutate(grp = ifelse(is.na(Response), "rest of cohort", "treated")) %>%
  count(Cluster, grp) %>% pivot_wider(names_from = grp, values_from = n, values_fill = 0)
fisher_p <- tryCatch(
  fisher.test(as.matrix(mix[, c("rest of cohort", "treated")]),
              simulate.p.value = TRUE, B = 1e5)$p.value,
  error = function(e) NA_real_)
message(sprintf("cluster distribution treated vs rest: Fisher p = %.3g", fisher_p))
readr::write_csv(mix %>% mutate(fisher_p = fisher_p),
                 file.path(OUT_DIR, "Treated_cluster_distribution.csv"))

# -----------------------------------------------------------------------------
# 4. STYLE AND PLOT HELPERS
# -----------------------------------------------------------------------------
theme_pub <- function(base_size = BASE_SIZE) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
      axis.line.x = element_line(colour = "grey35", linewidth = 0.5),
      axis.title.x = element_blank(),
      axis.title.y = element_text(colour = "grey15", size = base_size),
      axis.text = element_text(colour = "grey25", size = base_size - 1),
      axis.ticks.x = element_line(colour = "grey35", linewidth = 0.4),
      axis.ticks.y = element_blank(),
      plot.title = element_text(hjust = 0.5, size = TITLE_SIZE, face = "bold",
                                colour = TITLE_COLOUR, margin = margin(b = 4)),
      plot.subtitle = element_text(hjust = 0.5, size = base_size - 2,
                                   colour = "grey30", margin = margin(b = 8)),
      plot.caption = element_text(hjust = 0, size = base_size - 4, colour = "grey40"),
      strip.text = element_text(size = base_size - 1, face = "bold", colour = TITLE_COLOUR),
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1, colour = "grey15"),
      legend.key.width = unit(1.3, "lines"),
      plot.margin = margin(6, 10, 6, 10)
    )
}

# Cohort points plus the DC/PD marks; a white halo under each mark keeps it
# readable over the bright cluster points.
overlay_layers <- function(d, feature) {
  marked <- d %>% filter(!is.na(Response))
  jit_bg <- position_jitter(width = 0.2, height = 0, seed = JITTER_SEED)
  jit_mk <- position_jitter(width = 0.075, height = 0, seed = JITTER_SEED)
  list(
    geom_point(data = d, aes(fill = Cluster), shape = 21, colour = "white",
               size = POINT_SIZE, stroke = 0.3, alpha = POINT_ALPHA, position = jit_bg),
    geom_point(data = marked, aes(shape = Response), colour = "white",
               size = MARK_SIZE + 0.9, stroke = MARK_STROKE + 1.4, position = jit_mk),
    geom_point(data = marked, aes(shape = Response), colour = "black",
               size = MARK_SIZE, stroke = MARK_STROKE, position = jit_mk),
    scale_fill_manual(values = CLUSTER_COLORS, guide = "none"),
    scale_shape_manual(values = c(DC = 1, PD = 4), breaks = c("DC", "PD"),
                       labels = c(DC = DC_LABEL, PD = PD_LABEL)),
    guides(shape = guide_legend(override.aes = list(size = MARK_SIZE,
                                                    stroke = MARK_STROKE,
                                                    colour = "black")))
  )
}

overlay_panel <- function(df, feature, title = lab_of(feature), subtitle = NULL,
                          ylab = NULL) {
  d <- df %>% filter(is.finite(.data[[feature]]))
  ggplot(d, aes(x = Cluster, y = .data[[feature]])) +
    overlay_layers(d, feature) +
    labs(title = title, subtitle = subtitle, y = ylab) +
    theme_pub()
}

# Same style, many features at once.
overlay_facets <- function(df, features, ylab, ncol = 4, title = NULL, subtitle = NULL) {
  d <- df %>% select(Cluster, Response, all_of(features)) %>%
    pivot_longer(all_of(features), names_to = "feature", values_to = "value") %>%
    filter(is.finite(value)) %>%
    mutate(feature = factor(lab_of(feature), levels = unname(lab_of(features))))
  marked <- d %>% filter(!is.na(Response))
  jit_bg <- position_jitter(width = 0.2, height = 0, seed = JITTER_SEED)
  jit_mk <- position_jitter(width = 0.075, height = 0, seed = JITTER_SEED)
  ggplot(d, aes(x = Cluster, y = value)) +
    geom_point(aes(fill = Cluster), shape = 21, colour = "white",
               size = POINT_SIZE - 0.7, stroke = 0.25, alpha = POINT_ALPHA, position = jit_bg) +
    geom_point(data = marked, aes(shape = Response), colour = "white",
               size = MARK_SIZE - 1.3, stroke = MARK_STROKE + 0.6, position = jit_mk) +
    geom_point(data = marked, aes(shape = Response), colour = "black",
               size = MARK_SIZE - 1.8, stroke = MARK_STROKE - 0.4, position = jit_mk) +
    scale_fill_manual(values = CLUSTER_COLORS, guide = "none") +
    scale_shape_manual(values = c(DC = 1, PD = 4), breaks = c("DC", "PD"),
                       labels = c(DC = DC_LABEL, PD = PD_LABEL)) +
    guides(shape = guide_legend(override.aes = list(size = MARK_SIZE - 1.4,
                                                    stroke = MARK_STROKE - 0.4,
                                                    colour = "black"))) +
    facet_wrap(~ feature, scales = "free_y", ncol = ncol) +
    labs(title = title, subtitle = subtitle, y = ylab) +
    theme_pub()
}

# Collect the shared legend above the titles; single panels use the same
# wrapper so the caption sits at the same height in every file.
compose <- function(..., ncol = NULL) {
  patchwork::wrap_plots(list(...), ncol = if (is.null(ncol)) NULL else ncol) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "top", legend.justification = "center")
}

# EPS has no transparency: opaque copy for the vector export, patchwork included.
strip_alpha <- function(p) {
  strip_one <- function(g) {
    for (i in seq_along(g$layers))
      if (!is.null(g$layers[[i]]$aes_params$alpha)) g$layers[[i]]$aes_params$alpha <- 1
    g
  }
  if (inherits(p, "patchwork") && !is.null(p$patches$plots))
    p$patches$plots <- lapply(p$patches$plots, strip_alpha)
  strip_one(p)
}

save_fig <- function(p, name, width, height) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = width, height = height,
         dpi = DPI, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = width, height = height,
         device = cairo_pdf, bg = "white")
  if (WRITE_EPS) {
    dir.create(file.path(OUT_DIR, "EPS"), showWarnings = FALSE)
    try(ggsave(file.path(OUT_DIR, "EPS", paste0(name, ".eps")), strip_alpha(p),
               width = width, height = height, device = "eps"), silent = TRUE)
  }
  message("wrote ", name, ".{png,pdf", if (WRITE_EPS) ",eps" else "", "}")
}

fmt_p <- function(p) ifelse(is.na(p), "NA",
                            ifelse(p < 1e-4, format(signif(p, 2), scientific = TRUE),
                                   format(signif(p, 2), scientific = FALSE, trim = TRUE)))
st <- function(f) stats_tbl[stats_tbl$feature == f, ]
stat_sub <- function(f) {
  s <- st(f)
  if (!nrow(s)) return(NULL)
  sprintf("Cluster differences: Kruskal p = %s.\nTreated patients, DC vs PD: p = %s (exact Wilcoxon, %d vs %d; floor %s).",
          fmt_p(s$kruskal_p), fmt_p(s$wilcox_DC_vs_PD_p), s$n_DC, s$n_PD, fmt_p(s$p_floor))
}
ZLAB <- "mean z-score across cohort"
have <- function(f) f %in% names(bg) && any(is.finite(bg[[f]]))

# -----------------------------------------------------------------------------
# 5. FIGURES
# -----------------------------------------------------------------------------
# ---- original three ---------------------------------------------------------
save_fig(compose(overlay_panel(bg, "IFN_ALPHA", ylab = ZLAB),
                 overlay_panel(bg, "MHC_I")),
         "Fig_overlay_IFNa_MHCI", width = 13.5, height = 6)

save_fig(compose(overlay_panel(bg, "TGF_BETA", subtitle = stat_sub("TGF_BETA"),
                               ylab = ZLAB)),
         "Fig_overlay_TGFb", width = 9.5, height = 7)

for (g in intersect(GENE_FOCUS, genes_use))
  save_fig(compose(overlay_panel(bg, g, ylab = "log2 expression")),
           paste0("Fig_overlay_", g), width = 8, height = 7)

# ---- immune axis ------------------------------------------------------------
imm <- intersect(c("IFN_GAMMA", "T_CHEMOKINES", "CYTOLYTIC", "CHECKPOINT"), names(bg))
if (length(imm))
  save_fig(overlay_facets(bg, imm, ylab = ZLAB, ncol = 2,
                          subtitle = "IFN-gamma / TET2 axis and the T-cell compartment"),
           "Fig_overlay_immune_axis", width = 12.5, height = 10)

# ---- lineage and metabolism -------------------------------------------------
lin <- intersect(c("TF_HNF4A", "HEPATOCYTE", "BILIARY", "HYPOXIA", "HIF_TARGETS"),
                 names(bg))
if (length(lin))
  save_fig(overlay_facets(bg, lin, ylab = "score (z or activity)", ncol = 3,
                          subtitle = "Hepatocyte-lineage block and the 2-HG / HIF axis"),
           "Fig_overlay_lineage_metab", width = 16, height = 6.5)

# ---- stroma -----------------------------------------------------------------
str_f <- intersect(c("TGF_BETA", "PATH_TGFb", "CAF"), names(bg))
if (length(str_f))
  save_fig(overlay_facets(bg, str_f, ylab = "score (z or activity)", ncol = 3,
                          subtitle = "Tumour-intrinsic versus stromal TGF-beta read-outs"),
           "Fig_overlay_stroma", width = 16, height = 6.5)

# ---- overviews --------------------------------------------------------------
ov <- c(sig_feats, act_feats)
save_fig(overlay_facets(bg, ov, ylab = ZLAB, ncol = 4,
                        subtitle = sprintf("All signatures; treated patients marked (DC %d, PD %d). Exploratory, p-values unadjusted.",
                                           sum(response$Response == "DC"),
                                           sum(response$Response == "PD"))),
         "Fig_overlay_all_signatures", width = 17, height = 4.2 * ceiling(length(ov) / 4))

save_fig(overlay_facets(bg, genes_use, ylab = "log2 expression", ncol = 5,
                        subtitle = "Single genes; treated patients marked"),
         "Fig_overlay_all_genes", width = 19, height = 3.8 * ceiling(length(genes_use) / 5))

# ---- percentile inside own cluster ------------------------------------------
if (nrow(pct_tbl)) {
  pl <- pct_tbl %>%
    mutate(feature = factor(lab_of(feature), levels = rev(unname(lab_of(c(sig_feats, act_feats))))),
           patient = paste0(FMI_Order_ID, " (", Cluster, ")"),
           patient = factor(patient, levels = unique(patient[order(Response, Cluster)])))
  p_pct <- ggplot(pl, aes(x = patient, y = feature, fill = percentile)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = round(percentile)), size = 3.4,
              colour = ifelse(pl$percentile > 55, "white", "grey10")) +
    facet_grid(~ Response, scales = "free_x", space = "free_x",
               labeller = labeller(Response = c(DC = DC_LABEL, PD = PD_LABEL))) +
    scale_fill_gradientn(colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
                         limits = c(0, 100), name = "percentile within own cluster") +
    labs(title = "Treated patients ranked inside their own cluster",
         subtitle = "100 = highest score in that cluster; cluster membership is already accounted for",
         y = NULL) +
    theme_pub() +
    theme(axis.text.x = element_text(size = BASE_SIZE - 4, angle = 45, hjust = 1),
          panel.grid = element_blank(), axis.line.x = element_blank(),
          legend.title = element_text(size = BASE_SIZE - 2, colour = "grey15"),
          legend.key.width = unit(3, "lines"))
  save_fig(p_pct, "Fig_treated_percentiles", width = 13.5, height = 9.5)
}

# ---- cluster distribution ---------------------------------------------------
lighten <- function(col, f = 0.55)
  grDevices::rgb(t((1 - f) * grDevices::col2rgb(col) + f * 255), maxColorValue = 255)
mix_long <- mix %>%
  pivot_longer(c("rest of cohort", "treated"), names_to = "grp", values_to = "n") %>%
  group_by(grp) %>% mutate(frac = n / sum(n)) %>% ungroup() %>%
  mutate(key = paste(Cluster, grp, sep = " | "))
bar_cols <- c(setNames(lighten(CLUSTER_COLORS[levels(dat$Cluster)]),
                       paste(levels(dat$Cluster), "rest of cohort", sep = " | ")),
              setNames(unname(CLUSTER_COLORS[levels(dat$Cluster)]),
                       paste(levels(dat$Cluster), "treated", sep = " | ")))
p_mix <- ggplot(mix_long, aes(x = Cluster, y = frac, fill = key, group = grp)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "white") +
  geom_text(aes(label = n), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 4, colour = "grey20", show.legend = FALSE) +
  scale_fill_manual(values = bar_cols, guide = "none") +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Cluster distribution: treated patients versus the rest of the cohort",
       subtitle = sprintf("Fisher exact p = %s (Monte-Carlo, 1e5 replicates).\nPale bar: rest of cohort; saturated bar: treated. Labels are patient counts.",
                          fmt_p(fisher_p)),
       y = "share of group") +
  theme_pub()
save_fig(p_mix, "Fig_treated_cluster_mix", width = 10, height = 6.5)

message("Complete. Output: ", normalizePath(OUT_DIR))