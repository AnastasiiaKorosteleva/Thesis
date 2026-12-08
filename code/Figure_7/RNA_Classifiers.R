#In this script I want copmare our classifier with
#Serrano
#Bao
#Sia
#Sulpice
#Andersen
#Collision
#Chiang
#Hoshida
#Estimate
#MANA

library(readr)
library(readxl)
Annotation_Fig1B_Anastasiia_SM <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stroma_paper/figure1B_code/Annotation_Fig1B_Anastasiia_SM.xlsx",
                                             sheet = "Sheet1")



signatures <- Annotation_Fig1B_Anastasiia_SM[, c(
  "PatID",
  "FMI Order ID",
  "Gender",
  "Bao iCCA class",
  "Sia iCCA class",
  "Sulpice iCCA class",
  "Anderson CCA class",
  "Collison PDAC class",
  "Chiang HCC class",
  "Hoshida HCC class",
  "Estimate.Stroma",
  "Estimate.Immune", "CD80", "CD86")]

signatures <- na.omit(signatures)
dim(signatures)

Clinical  <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds")


Clinical_STIM <- Clinical[, c(
  "PatID",
  "STIM_Class")]

dim(Clinical_STIM)

Hanover <- merge(signatures, Clinical_STIM, by="PatID")


cluster_assignments_alpha_0_5_K_6 <- read_csv("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/pyNBS_development/Combined/8915/best_models/Combined/Combined_Ideker/0_5/K_6/cluster_assignments_alpha_0_5_K_6.csv")

names(cluster_assignments_alpha_0_5_K_6)[
  names(cluster_assignments_alpha_0_5_K_6) == "PatientID"] <- "FMI Order ID"

Hanover <- merge(Hanover,cluster_assignments_alpha_0_5_K_6, by ="FMI Order ID")

dim(Hanover)


#simular to stroma figure -- prepare a comparison with other classes -- separate patient by dna class "Cluster" Hanover$Cluster

################################################################################
## Fig 1B-style comparison of published transcriptomic classifiers
################################################################################
library(ComplexHeatmap)
library(circlize)
library(grid)

library(ComplexHeatmap)
library(circlize)
library(grid)

## Output directory for the cross-tab tables / CSVs (unchanged).
outdir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_7/"


## Dedicated output directory for the two publication figures (PNG + EPS, 600 dpi).
figdir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/Stratification_paper_final/code/Figure_7"


## ----------------------------------------------------------------------------
## 0.  Clean copy; map the messy Excel headers to short internal names.
##     Adjust the RIGHT-hand strings only if your column headers differ.
## ----------------------------------------------------------------------------
H <- as.data.frame(Hanover, stringsAsFactors = FALSE, check.names = FALSE)

colmap <- c(
  Cluster   = "Cluster",
  STIM      = "STIM_Class",
  Bao       = "Bao iCCA class",
  Sia       = "Sia iCCA class",
  Sulpice   = "Sulpice iCCA class",
  Andersen  = "Anderson CCA class",
  Collisson = "Collison PDAC class",
  Chiang    = "Chiang HCC class",
  Hoshida   = "Hoshida HCC class",
  Stroma    = "Estimate.Stroma",
  Immune    = "Estimate.Immune",
  Gender    = "Gender"
)
present <- colmap[colmap %in% colnames(H)]
missing <- colmap[!(colmap %in% colnames(H))]
if (length(missing))
  message("NOTE: columns not found and skipped: ", paste(missing, collapse = ", "))
df <- H[, present, drop = FALSE]
colnames(df) <- names(present)

## ----------------------------------------------------------------------------
## 1.  Column split = DNA-based class (Cluster). Order samples within each
##     cluster by our STIM_Class for a tidy look.
## ----------------------------------------------------------------------------
df <- df[!is.na(df$Cluster), , drop = FALSE]

## The pyNBS Cluster column is integer-coded 1..6. Recode to DNA-class NAMES.
## (Edit this map if your K / cluster->class correspondence differs.)
cluster_recode <- c(
  "1" = "KRAS_TP53",
  "2" = "TP53_TERT",
  "3" = "IDH1_ARID1A",
  "4" = "FGFR2_BAP1",
  "5" = "CDKN2A/B_MTAP",
  "6" = "ARID1A_PBRM1"
)
cl_chr <- as.character(df$Cluster)
mapped <- cluster_recode[cl_chr]
## keep any code with no mapping as its original label (won't silently vanish)
df$Cluster <- ifelse(is.na(mapped), cl_chr, mapped)

## DNA-based class palette (order here = left-to-right order of the blocks).
cluster_cols <- c(
  "KRAS_TP53"        = "red",
  "TP53_TERT"        = "#4DAF4A",
  "IDH1_ARID1A"      = "#1b9e77",
  "FGFR2_BAP1"       = "#377EB8",
  "CDKN2A/B_MTAP"    = "#984EA3",
  "ARID1A_PBRM1"     = "#e6ab02"
)
## Order Cluster levels by the palette; keep any extra observed levels at the end.
cl_levels <- c(intersect(names(cluster_cols), unique(as.character(df$Cluster))),
               setdiff(unique(as.character(df$Cluster)), names(cluster_cols)))
df$Cluster <- factor(as.character(df$Cluster), levels = cl_levels)
## fill palette for any level not in cluster_cols (grey), so titles/bar never break
cluster_cols_full <- cluster_cols[cl_levels]
names(cluster_cols_full) <- cl_levels
cluster_cols_full[is.na(cluster_cols_full)] <- "grey70"

ord <- order(df$Cluster,
             if ("STIM" %in% colnames(df)) df$STIM else seq_len(nrow(df)))
df  <- df[ord, , drop = FALSE]
col_split <- df$Cluster

## per-slice colours (in the split order) for colouring the group-header bars
slice_cols <- unname(cluster_cols_full[levels(df$Cluster)])

NA_COL <- "white"

## ----------------------------------------------------------------------------
## 1c. Clean categorical values:
##     (i)  any "N.a." / "N. a." placeholder  -> NA  (renders white)
##     (ii) recode STIM_Class underscore labels -> display names used in `pal`.
## ----------------------------------------------------------------------------
na_like <- function(x) grepl("^\\s*n\\.?\\s*a\\.?\\s*$", x, ignore.case = TRUE)
.cat_cols <- intersect(c("STIM","Bao","Sia","Sulpice","Andersen",
                         "Collisson","Chiang","Hoshida"), colnames(df))
for (cc in .cat_cols) {
  v <- as.character(df[[cc]]); v[na_like(v)] <- NA; df[[cc]] <- v
}
if ("STIM" %in% colnames(df)) {
  stim_recode <- c("Inflammatory_Stroma" = "Inflammatory Stroma",
                   "Desert_like"         = "Desert-like",
                   "Tumor_Classical"     = "Tumor Classical",
                   "Immune_Classical"    = "Immune Classical",
                   "Hepatic_Stem_like"   = "Hepatic Stem-like")
  s <- as.character(df$STIM); m <- stim_recode[s]
  df$STIM <- ifelse(is.na(m), s, m)   # leave already-display / unknown values as-is
}

## ----------------------------------------------------------------------------
## 2.  Discrete palettes (colours follow the Fig 1B legend where defined).
##     STIM is our classifier — EDIT its levels/colours to your STIM_Class
##     categories if they differ from the three assumed here.
## ----------------------------------------------------------------------------
pal <- list(
  ## our classifier (STIM). Keys are the DISPLAY names (data underscores are
  ## recoded to these in section 1c). Colours = STIM_Classifier scheme.
  STIM      = c("Inflammatory Stroma" = "#ffd475",
                "Desert-like"         = "#3a6cb5",
                "Tumor Classical"     = "#f27772",
                "Immune Classical"    = "#b485bb",
                "Hepatic Stem-like"   = "#50b95a",
                "Unknown"             = "lightgray"),
  Bao       = c("Inflammation" = "#E69F00", "Metabolism" = "#56A0D3"),
  Sia       = c("Inflammation" = "#E69F00", "Proliferation" = "lightpink"),
  Sulpice   = c("Stroma" = "#E69F00"),
  Andersen  = c("Cluster 1" = "#E69F00", "Cluster 2" = "#4CAF50"),
  ## data value is "Quasi Mesenchymal" (no hyphen)
  Collisson = c("Classical" = "#56A0D3", "Exocrine-like" = "#4CAF50",
                "Quasi Mesenchymal" = "#7B4FA3"),
  ## data values: CTNNB1 / Proliferation / Interferon / Unannotated / Chr7polysomyclass
  Chiang    = c("CTNNB1" = "#56A0D3", "Proliferation" = "#E69F00",
                "Interferon" = "#4CAF50", "Unannotated" = "#7B4FA3",
                "Chr7polysomyclass" = "#D7191C"),
  Hoshida   = c("S1" = "#E69F00", "S2" = "#4CAF50", "S3" = "#7B4FA3")
)

cat_labels <- c(STIM = "STIM Class", Bao = "Bao iCCA class",
                Sia = "Sia iCCA class", Sulpice = "Sulpice iCCA Stroma",
                Andersen = "Andersen CCA class", Collisson = "Collisson PDAC class",
                Chiang = "Chiang HCC class", Hoshida = "Hoshida HCC class")

## Order of the categorical block (matches Fig 1B "Classification").
cat_tracks <- intersect(
  c("STIM", "Bao", "Sia", "Sulpice", "Andersen", "Collisson", "Chiang", "Hoshida"),
  colnames(df))

## ----------------------------------------------------------------------------
## 3.  Helper: one 1-row Heatmap per categorical track, own discrete palette.
##     Values not present in the palette (incl. NA / "") render white = "N. a.".
## ----------------------------------------------------------------------------
mk_cat_ht <- function(track, first = FALSE) {
  vals <- as.character(df[[track]])
  vals[is.na(vals) | vals == ""] <- NA
  ## keep only observed levels for a clean legend, in palette order
  p <- pal[[track]]
  m <- matrix(vals, nrow = 1, dimnames = list(cat_labels[[track]], NULL))
  Heatmap(
    m,
    name                 = cat_labels[[track]],
    col                  = p,
    na_col               = NA_COL,
    cluster_rows         = FALSE,
    cluster_columns      = FALSE,
    show_column_names    = FALSE,
    row_names_side       = "left",
    row_names_gp         = gpar(fontsize = 9),
    column_split         = col_split,
    column_title         = rep("", nlevels(df$Cluster)),
    column_title_gp      = gpar(fontsize = 10, fontface = "bold"),
    top_annotation       = if (first) dna_block else NULL,
    border               = TRUE,
    height               = unit(5, "mm"),
    heatmap_legend_param = list(title = cat_labels[[track]],
                                border = "grey40",
                                labels_gp = gpar(fontsize = 8),
                                title_gp  = gpar(fontsize = 9, fontface = "bold"))
  )
}

## ----------------------------------------------------------------------------
## 4a. DNA-class header = a SINGLE panel of coloured blocks with the class NAME
##     centred in each block (no separate per-sample colour row underneath).
##     anno_block respects the column_split so names sit over the right block.
##     This annotation is attached as the top_annotation of the first track.
## ----------------------------------------------------------------------------
dna_block <- HeatmapAnnotation(
  `DNA class` = anno_block(
    gp     = gpar(fill = slice_cols, col = "grey30"),
    labels = levels(df$Cluster),
    labels_gp = gpar(col = "white", fontface = "bold", fontsize = 9),
    height = unit(7, "mm")),
  annotation_name_side = "left",
  annotation_name_gp   = gpar(fontsize = 9),
  show_annotation_name = TRUE)

## ----------------------------------------------------------------------------
## 4b. Gender bar (below the DNA-class bar), if present.
## ----------------------------------------------------------------------------
ht_top <- NULL
if ("Gender" %in% colnames(df)) {
  gv <- as.character(df$Gender); gv[is.na(gv) | gv == ""] <- NA
  ## normalise case: data is lowercase female/male -> Female/Male palette keys
  gv <- ifelse(is.na(gv), NA,
               paste0(toupper(substr(gv, 1, 1)), tolower(substr(gv, 2, nchar(gv)))))
  gm <- matrix(gv, nrow = 1, dimnames = list("Gender", NULL))
  ht_top <- Heatmap(
    gm, name = "Gender",
    col = c("Female" = "#404040", "Male" = "#B0B0B0"),
    na_col = NA_COL, cluster_rows = FALSE, cluster_columns = FALSE,
    show_column_names = FALSE, row_names_side = "left",
    row_names_gp = gpar(fontsize = 9),
    column_split = col_split,
    column_title = rep("", nlevels(df$Cluster)),   # no default split titles
    top_annotation = dna_block,                    # single DNA-class header here
    border = TRUE, height = unit(5, "mm"),
    heatmap_legend_param = list(title = "Gender", border = "grey40",
                                labels_gp = gpar(fontsize = 8),
                                title_gp  = gpar(fontsize = 9, fontface = "bold")))
}

## ----------------------------------------------------------------------------
## 5.  Continuous ESTIMATE block (Stroma, Immune).  min -> 50th -> max ramp.
## ----------------------------------------------------------------------------
cont_tracks <- intersect(c("Stroma", "Immune"), colnames(df))
ht_cont <- NULL
if (length(cont_tracks)) {
  cont_mat <- t(as.matrix(sapply(df[, cont_tracks, drop = FALSE], as.numeric)))
  rownames(cont_mat) <- c(Stroma = "Stroma (ESTIMATE)",
                          Immune = "Immune (ESTIMATE)")[cont_tracks]
  estimate_col <- colorRamp2(
    quantile(cont_mat, c(0, .5, 1), na.rm = TRUE),
    c("#3B0F70", "#FEE08B", "#D7191C"))          # min -> 50th quartile -> max
  ht_cont <- Heatmap(
    cont_mat, name = "ESTIMATE", col = estimate_col, na_col = NA_COL,
    cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
    row_names_side = "left", row_names_gp = gpar(fontsize = 9),
    column_split = col_split, column_title = character(0),
    border = TRUE, height = unit(12, "mm"),
    heatmap_legend_param = list(title = "ESTIMATE\nscore", border = "grey40",
                                labels_gp = gpar(fontsize = 8),
                                title_gp  = gpar(fontsize = 9, fontface = "bold")))
}

## ----------------------------------------------------------------------------
## 6.  Assemble the vertical stack:  Gender | classifiers | ESTIMATE.
## ----------------------------------------------------------------------------
parts <- list()
if (!is.null(ht_top)) {
  ## Gender is the first track and already carries the DNA-class header block.
  parts <- c(parts, list(ht_top))
  for (k in seq_along(cat_tracks))
    parts <- c(parts, list(mk_cat_ht(cat_tracks[k], first = FALSE)))
} else {
  ## No Gender: put the DNA-class header on the first categorical track.
  for (k in seq_along(cat_tracks))
    parts <- c(parts, list(mk_cat_ht(cat_tracks[k], first = (k == 1))))
}
if (!is.null(ht_cont)) parts <- c(parts, list(ht_cont))

ht_list <- Reduce(`%v%`, parts)

## Standalone legend documenting the DNA-class colour -> name mapping
## (the header blocks are labelled, but this keeps the mapping in the legend col).
dna_legend <- Legend(title = "DNA-based class",
                     labels = levels(df$Cluster),
                     legend_gp = gpar(fill = slice_cols),
                     border = "grey40",
                     labels_gp = gpar(fontsize = 8),
                     title_gp  = gpar(fontsize = 9, fontface = "bold"))

## ----------------------------------------------------------------------------
## 7.  Render Fig 1B to PNG (600 dpi) + EPS (vector, matched size) in Figure_7.
## ----------------------------------------------------------------------------
draw_all <- function()
  draw(ht_list,
       column_title = "Published classifiers grouped by DNA-based class",
       column_title_gp = gpar(fontsize = 13, fontface = "bold"),
       heatmap_legend_side = "right",
       annotation_legend_list = list(dna_legend),
       merge_legend = TRUE)

## PNG @ 600 dpi  (13 x 7.5 in  ->  7800 x 4500 px)
png(file.path(figdir, "Fig1B_by_DNAcluster.png"),
    width = 7800, height = 4500, res = 600)
draw_all(); dev.off()

## EPS (vector; physical size matches the 600-dpi PNG)
setEPS()
postscript(file.path(figdir, "Fig1B_by_DNAcluster.eps"), width = 13, height = 7.5)
draw_all(); dev.off()

message("Wrote Fig1B_by_DNAcluster .png (600 dpi) and .eps to ", figdir,
        "  (n = ", nrow(df), " patients, K = ", nlevels(df$Cluster), " DNA clusters)")

## ----------------------------------------------------------------------------
## 8.  Cross-tabs: DNA Cluster vs each classifier (counts + Fisher association),
##     written as ONE long-format CSV plus a human-readable TXT of the tables.
## ----------------------------------------------------------------------------
xtab_csv <- file.path(outdir, "DNAcluster_vs_classifiers_crosstab.csv")
xtab_txt <- file.path(outdir, "DNAcluster_vs_classifiers_crosstab.txt")

tab_rows  <- list()
fisher_rows <- list()
con <- file(xtab_txt, open = "wt")
for (tk in unique(c("STIM", cat_tracks))) {
  ct <- table(df$Cluster, df[[tk]], useNA = "ifany")
  ## human-readable block
  cat("\n== ", cat_labels[tk], " vs DNA Cluster ==\n", sep = "", file = con)
  capture.output(print(ct), file = con)
  ## Fisher (drop the NA column for the test; needs >1 level each way)
  ct_test <- table(df$Cluster, df[[tk]])
  pval <- NA_real_
  if (all(dim(ct_test) > 1)) {
    pval <- fisher.test(ct_test, simulate.p.value = TRUE, B = 1e5)$p.value
    cat("Fisher p =", signif(pval, 3), "\n", file = con)
  }
  fisher_rows[[tk]] <- data.frame(classifier = cat_labels[tk],
                                  fisher_p = pval, stringsAsFactors = FALSE)
  ## tidy long-format counts
  d <- as.data.frame(ct, stringsAsFactors = FALSE)
  names(d) <- c("DNA_Cluster", "Class", "n")
  d$classifier <- cat_labels[tk]
  tab_rows[[tk]] <- d[, c("classifier", "DNA_Cluster", "Class", "n")]
}
close(con)

write.csv(do.call(rbind, tab_rows), xtab_csv, row.names = FALSE)
write.csv(do.call(rbind, fisher_rows),
          file.path(outdir, "DNAcluster_vs_classifiers_fisher.csv"),
          row.names = FALSE)
message("Wrote cross-tab tables to ", outdir)



## ----------------------------------------------------------------------------
## 9.  WHICH DNA class correlates with WHICH subclass?
##     Standardised (adjusted Pearson) residuals from each contingency table.
##       residual r_ij  ~ N(0,1) under independence.
##       r > 0  -> that DNA class has MORE of that subclass than expected
##       r < 0  -> FEWER than expected.
##     |r| >= 1.96 / 2.58 / 3.29  ~  p < .05 / .01 / .001  (two-sided).
##     Per-cell two-sided p = 2*pnorm(-|r|); BH-adjusted across all cells.
##
##     Output:
##       - Fig_association_residuals.png/.eps : DNA class (rows) x subclass (cols),
##         one column-block per classifier, blue->white->red residual scale,
##         significance stars in each cell.  (-> Figure_7)
##       - DNAcluster_association_residuals.csv : tidy residuals + p_raw + p_BH.
## ----------------------------------------------------------------------------
stars <- function(r) ifelse(is.na(r), "",
                            ifelse(abs(r) >= 3.29, "***",
                                   ifelse(abs(r) >= 2.58, "**",
                                          ifelse(abs(r) >= 1.96, "*", ""))))

assoc_tracks <- unique(c("STIM", cat_tracks))
res_list  <- list()   # residual matrices for the figure
long_rows <- list()   # tidy output

for (tk in assoc_tracks) {
  ct <- table(df$Cluster, df[[tk]])            # rows = DNA class, cols = subclass (NA dropped)
  if (nrow(ct) < 2 || ncol(ct) < 2) next        # need a 2x2 minimum (skips Sulpice)
  cs  <- suppressWarnings(chisq.test(ct))
  res <- cs$stdres                              # adjusted standardised residuals
  exp <- cs$expected
  res_list[[tk]] <- res
  
  d <- as.data.frame(as.table(res), stringsAsFactors = FALSE)
  names(d) <- c("DNA_Cluster", "Class", "std_residual")
  d$observed <- as.data.frame(as.table(ct))$Freq
  d$expected <- as.data.frame(as.table(exp))$Freq
  d$p_raw    <- 2 * pnorm(-abs(d$std_residual))
  d$classifier <- cat_labels[tk]
  long_rows[[tk]] <- d[, c("classifier","DNA_Cluster","Class",
                           "observed","expected","std_residual","p_raw")]
}

## BH across ALL cells (all classifiers pooled), then write CSV
assoc_long <- do.call(rbind, long_rows)
assoc_long$p_BH <- p.adjust(assoc_long$p_raw, method = "BH")
assoc_long$signif <- stars(assoc_long$std_residual)
write.csv(assoc_long,
          file.path(outdir, "DNAcluster_association_residuals.csv"),
          row.names = FALSE)

## ---- Residual heatmap: one column-block per classifier, shared row order ----
if (length(res_list)) {
  rmax <- max(3.3, ceiling(max(abs(unlist(res_list)), na.rm = TRUE)))
  res_col <- colorRamp2(c(-rmax, 0, rmax), c("#2166AC", "white", "#B2182B"))
  row_ord <- levels(df$Cluster)
  
  mk_res_ht <- function(tk, first = FALSE) {
    m <- res_list[[tk]]
    m <- m[intersect(row_ord, rownames(m)), , drop = FALSE]   # fixed DNA-class order
    Heatmap(
      m, name = "Std.\nresidual", col = res_col, na_col = "grey90",
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_names_side = "left", row_names_gp = gpar(fontsize = 9),
      ## wrap the title so it never runs wider than a narrow (2-col) block
      column_title = gsub(" ", "\n", cat_labels[[tk]]),
      column_title_gp = gpar(fontsize = 8, fontface = "bold"),
      column_names_gp = gpar(fontsize = 8), column_names_rot = 45,
      show_row_names = first, border = TRUE,
      width = unit(9 * ncol(m), "mm"),
      cell_fun = function(j, i, x, y, w, h, col) {
        r <- m[i, j]
        grid.text(sprintf("%.1f", r), x, y - unit(1.4, "mm"),
                  gp = gpar(fontsize = 6.5, col = "grey20"))
        grid.text(stars(r), x, y + unit(1.6, "mm"),
                  gp = gpar(fontsize = 10, fontface = "bold",
                            col = if (!is.na(r) && r > 0) "#B2182B" else "#2166AC"))
      },
      heatmap_legend_param = list(border = "grey40",
                                  labels_gp = gpar(fontsize = 8),
                                  title_gp  = gpar(fontsize = 9, fontface = "bold")))
  }
  
  keys <- names(res_list)
  hl <- mk_res_ht(keys[1], first = TRUE)
  for (k in keys[-1]) hl <- hl + mk_res_ht(k, first = FALSE)
  
  star_lgd <- Legend(title = "Significance",
                     labels = c("*  p<.05","**  p<.01","***  p<.001"),
                     type = "points", pch = NA, background = NA,
                     labels_gp = gpar(fontsize = 8),
                     title_gp = gpar(fontsize = 9, fontface = "bold"))
  
  draw_assoc <- function()
    draw(hl, column_title = "DNA class \u00d7 subclass association (standardised residuals)",
         column_title_gp = gpar(fontsize = 13, fontface = "bold"),
         ht_gap = unit(6, "mm"),                       # space blocks so titles don't collide
         heatmap_legend_side = "right",
         annotation_legend_list = list(star_lgd), merge_legend = TRUE)
  
  ## PNG @ 600 dpi  (13 x 5.75 in  ->  7800 x 3450 px)
  png(file.path(figdir, "Fig_association_residuals.png"),
      width = 7800, height = 3450, res = 600)
  draw_assoc(); dev.off()
  
  ## EPS (vector; physical size matches the 600-dpi PNG)
  setEPS()
  postscript(file.path(figdir, "Fig_association_residuals.eps"),
             width = 13, height = 5.75)
  draw_assoc(); dev.off()
  
  message("Wrote Fig_association_residuals .png (600 dpi) and .eps to ", figdir)
}

