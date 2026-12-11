# MultiNBS: RNA regulatory programs, DNA alteration enrichment, mIHC,
# cross-omic regulatory associations, and exploratory ivosidenib overlay.


suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(readr)
  library(readxl); library(ggplot2); library(limma)
  library(msigdbr); library(decoupleR)
})

# -----------------------------------------------------------------------------
# 0. CONFIGURATION
# -----------------------------------------------------------------------------
BASE <- '/mnt/8TB/Projects/PRECEDENCE/Anastasiia'
CLUSTER_CSV <- file.path(BASE, 'Projects/Main/MultiNBS/results/sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_21Oct/iCCA-sbiNBS_Ideker_full_GRN1000_HC_BETA_0.80_CL_5_cluster_assignments.csv')
EXPR_RDS <- file.path(BASE, 'Projects/Other/GRN_Hanover_Canada/counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds')
CLINICAL_XLSX <- file.path(BASE, 'input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx')
ID_MAP_XLSX <- file.path(BASE, 'Projects/Main/Stratification_paper_final/data/IDs.xlsx')
PANEL_ONE_RDS <- file.path(BASE, 'processed_data/panel_one_raw_data_prop.rds')
PANEL_TWO_RDS <- file.path(BASE, 'processed_data/panel_two_raw_data_prop.rds')
OUT_DIR <- file.path(BASE, 'Projects/Main/MultiNBS/results/CrossOmic_Functional_Analysis')


# IMPORTANT: Set this to the *matching* patient-by-gene DNA alteration file.
# The earlier Combined_binary_matrix.csv under pyNBS/NMF may be from another
# cohort/ID namespace. Do not use it without checking overlaps.
DNA_BINARY_CSV <- NA_character_ # e.g. '/path/to/matched_DNA_binary.csv'
DNA_ID_SPACE <- 'FMI'             # 'FMI' (FMI order ID), or 'RNA' (RNAseq ID)
DNA_MIN_N <- 5L                 # min number of altered patients for gene tests
MIN_M_IHC_PER_CLUSTER <- 3L



RESPONSE_CSV <- file.path(
  BASE,
  "Projects/Main/MultiNBS/Data/Combined_clinical_IDH1.csv"
)

response_data <- readr::read_csv(
  RESPONSE_CSV,
  show_col_types = FALSE
) %>%
  dplyr::transmute(
    PatientID = trimws(as.character(PatID)),
    Response = dplyr::case_when(
      tolower(trimws(IDH1_response)) == "disease control" ~ "DC",
      tolower(trimws(IDH1_response)) == "progressive disease" ~ "PD",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(Response)) %>%
  dplyr::distinct(PatientID, .keep_all = TRUE)

# Check
table(response_data$Response)



# -----------------------------------------------------------------------------
# 1. PATIENT ID HARMONIZATION
# -----------------------------------------------------------------------------
clean_id <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c('', 'NA', 'N/A', 'no sequencing', 'No sequencing', '-')] <- NA_character_
  x
}

assert_unique <- function(df, id, label) {
  if (anyNA(df[[id]]) || anyDuplicated(df[[id]]))
    stop(label, ': missing or duplicated IDs; fix them before proceeding.')
}

clusters0 <- readr::read_csv(CLUSTER_CSV, show_col_types=FALSE)
stopifnot(all(c('PatientID', 'Cluster') %in% names(clusters0)))
clusters0 <- clusters0 %>%
  transmute(FMI_Order_ID=clean_id(PatientID), Cluster=paste0('C', sub('^C', '', as.character(Cluster))))
assert_unique(clusters0, 'FMI_Order_ID', 'clusters')

idmap0 <- readxl::read_excel(ID_MAP_XLSX)
stopifnot(all(c('FMI_Order_ID', 'PatID_RNAseq') %in% names(idmap0)))
idmap <- idmap0 %>%
  transmute(FMI_Order_ID=clean_id(FMI_Order_ID), PatientID=clean_id(PatID_RNAseq)) %>%
  filter(!is.na(FMI_Order_ID), !is.na(PatientID)) %>% distinct()
# Conflicting mapping is not safe to drop silently
assert_unique(idmap, 'FMI_Order_ID', 'FMI->RNA mapping')
assert_unique(idmap, 'PatientID', 'RNA->FMI mapping')
# -----------------------------------------------------------------------------
# 2. RNA-SEQ: orthogonal expression programs + inferred pathway/TF activities
# -----------------------------------------------------------------------------
expr0 <- as.matrix(readRDS(EXPR_RDS))
storage.mode(expr0) <- 'numeric'

if (anyNA(expr0) || !all(is.finite(expr0))) stop('Expression matrix has missing/non-finite values')
if (anyDuplicated(rownames(expr0)) || anyDuplicated(colnames(expr0))) stop('Duplicate gene or patient IDs in expression')



# ==========================================================
# Match cluster assignments to RNA-seq
# ==========================================================

# clusters0:
# FMI_Order_ID | Cluster
# ORD-1754269  | C1
# ORD-1754270  | C4

clusters <- clusters0 %>%
  dplyr::transmute(
    PatientID = trimws(as.character(FMI_Order_ID)),
    Cluster = as.character(Cluster)
  )

# Check overlap
common_rna <- intersect(
  clusters$PatientID,
  colnames(expr0)
)

cat("RNA-seq samples:", ncol(expr0), "\n")
cat("Cluster assignments:", nrow(clusters), "\n")
cat("Matched samples:", length(common_rna), "\n")

if (length(common_rna) == 0) {
  stop("No matching RNA-seq and cluster IDs.")
}

# Align expression and cluster assignments
expr <- expr0[, common_rna, drop = FALSE]

clusters_rna <- clusters %>%
  dplyr::slice(match(common_rna, PatientID))

stopifnot(
  identical(colnames(expr), clusters_rna$PatientID)
)

# Cluster sizes
table(clusters_rna$Cluster)






# Check overlap with RNA-seq
table(response_data$PatientID %in% colnames(expr))


# Hallmark single-sample orthogonal scores: mean standardized expression of
# non-overlapping genes. Not ssGSEA; gene-set overlap is documented and removed
# across this *selected* panel of programmes to reduce overlap.
hallmark <- msigdbr::msigdbr(species='Homo sapiens', collection='H') %>%
  dplyr::select(gs_name, gene_symbol) %>% distinct()
selected_programmes <- c(
  'HALLMARK_INTERFERON_ALPHA_RESPONSE', 'HALLMARK_INTERFERON_GAMMA_RESPONSE',
  'HALLMARK_OXIDATIVE_PHOSPHORYLATION', 'HALLMARK_MTORC1_SIGNALING',
  'HALLMARK_MYC_TARGETS_V1', 'HALLMARK_E2F_TARGETS',
  'HALLMARK_G2M_CHECKPOINT', 'HALLMARK_HYPOXIA',
  'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
  'HALLMARK_TGF_BETA_SIGNALING', 'HALLMARK_BILE_ACID_METABOLISM',
  'HALLMARK_XENOBIOTIC_METABOLISM', 'HALLMARK_FATTY_ACID_METABOLISM'
)
sets <- split(hallmark$gene_symbol, hallmark$gs_name)
sets <- sets[intersect(selected_programmes, names(sets))]
all_g <- unlist(sets, use.names=FALSE)
unique_genes <- names(which(table(all_g)==1))
sets_orth <- lapply(sets, function(x) intersect(x, unique_genes))
set_coverage <- tibble(Programme=names(sets_orth),
                       n_unique_genes=vapply(sets_orth,length,integer(1)),
                       n_original_genes=vapply(sets[names(sets_orth)],length,integer(1)))
#write_csv(set_coverage, file.path(OUT_DIR,'01_Programme_gene_coverage.csv'))
# Standardize each gene across samples, then average within each gene set.
expr_z <- t(scale(t(expr)))
expr_z[!is.finite(expr_z)] <- 0
score_one <- function(genes) {
  hits <- intersect(genes, rownames(expr_z))
  if (length(hits)<5) return(rep(NA_real_, ncol(expr_z)))
  colMeans(expr_z[hits,,drop=FALSE])
}
prog <- bind_cols(lapply(sets_orth, score_one))
names(prog) <- names(sets_orth)
prog <- bind_cols(tibble(PatientID=colnames(expr)), prog)
#write_csv(prog, file.path(OUT_DIR,'01_Orthogonal_programme_scores.csv'))

# Inferred activities: ULM (decoupleR) using CollecTRI / PROGENy resources.
# Wrapper availability varies between Bioconductor versions.
if (!all(c('get_collectri','get_progeny','run_ulm') %in% getNamespaceExports('decoupleR'))) {
  stop('decoupleR get_collectri/get_progeny/run_ulm not available in installed version; update decoupleR.')
}
tf_net <- decoupleR::get_collectri(organism='human', split_complexes=FALSE)
path_net <- decoupleR::get_progeny(organism='human', top=500)
tf_acts <- decoupleR::run_ulm(mat=expr, network=tf_net,
                              .source='source', .target='target', .mor='mor', minsize=5)
path_acts <- decoupleR::run_ulm(mat=expr, network=path_net,
                                .source='source', .target='target', .mor='weight', minsize=5)
#write_csv(tf_acts, file.path(OUT_DIR,'01_CollecTRI_TF_ULM_all.csv'))
#write_csv(path_acts, file.path(OUT_DIR,'01_PROGENy_pathway_ULM_all.csv'))


# ==========================================================
# Create metadata
# ==========================================================


# ==========================================================
# Create metadata
# ==========================================================


meta <- clusters_rna %>%
  dplyr::transmute(
    FMI_Order_ID = as.character(PatientID),
    Cluster = as.character(Cluster)
  ) %>%
  dplyr::left_join(
    idmap %>%
      dplyr::select(FMI_Order_ID, PatientID),
    by = "FMI_Order_ID"
  )

# Check
dim(meta)
head(meta)
sum(is.na(meta$PatientID))

# ==========================================================
# Convert decoupleR results to wide format
# ==========================================================


activity_wide <- function(dat, prefix) {
  dat %>%
    dplyr::transmute(
      FMI_Order_ID = as.character(condition),
      key = paste0(prefix, source),
      score = as.numeric(score)
    ) %>%
    tidyr::pivot_wider(
      names_from = key,
      values_from = score
    )
}

# prog currently contains ORD/LBR IDs in PatientID
prog_fixed <- prog %>%
  dplyr::rename(FMI_Order_ID = PatientID)

rna_all <- meta %>%
  dplyr::left_join(
    prog_fixed,
    by = "FMI_Order_ID"
  ) %>%
  dplyr::left_join(
    activity_wide(tf_acts, "TF_"),
    by = "FMI_Order_ID"
  ) %>%
  dplyr::left_join(
    activity_wide(path_acts, "PATH_"),
    by = "FMI_Order_ID"
  )

# Check
cat("Patients:", nrow(rna_all), "\n")
cat("Clusters:\n")
print(table(rna_all$Cluster))

rna_features <- setdiff(
  names(rna_all),
  c("PatientID", "FMI_Order_ID", "Cluster")
)

cat("RNA features:", length(rna_features), "\n")

print(
  head(
    sort(colSums(!is.na(rna_all[rna_features])), decreasing = TRUE),
    20
  )
)



# Save
# readr::write_csv(
#   rna_all,
#   file.path(OUT_DIR, "RNA_programmes_TF_PROGENy.csv")
# )



# Global differences across five clusters: Kruskal-Wallis with BH across features.
kw_tests <- function(df, features, min_n=3L) {
  bind_rows(lapply(features, function(feature) {
    sub <- df %>% select(Cluster, value=all_of(feature)) %>%
      filter(!is.na(Cluster), is.finite(value))
    valid <- names(which(table(sub$Cluster)>=min_n))
    sub <- filter(sub, Cluster %in% valid)
    if (n_distinct(sub$Cluster)<2 || n_distinct(sub$value)<2) return(NULL)
    kt <- kruskal.test(value~factor(Cluster),data=sub)
    tibble(feature=feature,n=nrow(sub),p_value=kt$p.value,
           epsilon2=as.numeric(kt$statistic)/(nrow(sub)-1))
  })) %>% mutate(p_adj_BH=p.adjust(p_value,'BH')) %>% arrange(p_adj_BH)
}
rna_features <- setdiff(names(rna_all),c('PatientID','FMI_Order_ID','Cluster'))
rna_kw <- kw_tests(rna_all, rna_features)
#write_csv(rna_kw,file.path(OUT_DIR,'01_RNA_activity_cluster_KW_BH.csv'))

key_regulators <- c('TF_STAT1','TF_IRF1','TF_IRF7','TF_SMAD3','TF_HIF1A',
                    'TF_HNF4A','TF_MYC','TF_ATF4','PATH_JAK-STAT','PATH_TGFb','PATH_MAPK')
plot_feats <- intersect(c(selected_programmes,key_regulators),names(rna_all))
plot_dat <- rna_all %>% select(PatientID,Cluster,all_of(plot_feats)) %>%
  pivot_longer(all_of(plot_feats),names_to='Feature',values_to='Score')
p <- ggplot(plot_dat,aes(x=Cluster,y=Score,fill=Cluster))+
  geom_boxplot(outlier.shape=NA,alpha=.45)+
  geom_jitter(width=.13,size=.5,alpha=.5)+
  facet_wrap(~Feature,scales='free_y',ncol=4)+
  theme_bw(base_size=9)+theme(legend.position='none')+
  labs(title='RNA programmes and regulator activity across five integrated subtypes')
ggsave(file.path(OUT_DIR,'01_RNA_programmes_regulators.pdf'),p,width=14,height=11)


# ==========================================================
# ANALYSIS 2: DNA subtype-specific alterations
# ==========================================================

DNA_BINARY_CSV <- file.path(
  BASE,
  "Projects/Main/Stratification_paper_final/data/Combined_binary_matrix.csv"
)

DNA_MIN_N <- 5L

dna0 <- readr::read_csv(
  DNA_BINARY_CSV,
  show_col_types = FALSE
)

# Identify patient ID column
dna_id <- intersect(
  c("PatientID", "PatID", "Patient_ID", "FMI_Order_ID"),
  names(dna0)
)[1]

if (is.na(dna_id)) {
  stop("DNA file requires a patient ID column.")
}

dna0 <- dna0 %>%
  dplyr::rename(PatientID = all_of(dna_id)) %>%
  dplyr::mutate(
    PatientID = clean_id(PatientID)
  )

assert_unique(dna0, "PatientID", "DNA input")

# ==========================================================
# Match DNA alterations to MultiNBS clusters
# ==========================================================

# meta:
# FMI_Order_ID = ORD/LBR identifiers
# PatientID    = 19094 identifiers
# Cluster      = C1-C5

dna <- dna0 %>%
  dplyr::inner_join(
    meta %>%
      dplyr::filter(!is.na(PatientID)) %>%
      dplyr::select(PatientID, FMI_Order_ID, Cluster),
    by = "PatientID"
  )

cat("DNA patients:", nrow(dna0), "\n")
cat("Matched DNA/RNA patients:", nrow(dna), "\n")

print(table(dna$Cluster))

if (nrow(dna) < 20) {
  stop("Insufficient overlap between DNA and MultiNBS clusters.")
}

# ==========================================================
# Identify genomic features
# ==========================================================

genes <- setdiff(
  names(dna),
  c("PatientID", "FMI_Order_ID", "Cluster")
)

dmat <- as.matrix(dna[, genes, drop = FALSE])
storage.mode(dmat) <- "numeric"

if (!all(is.na(dmat) | dmat %in% c(0, 1))) {
  stop("DNA matrix must contain only 0, 1 or NA.")
}

# ==========================================================
# Fisher exact test: cluster vs remaining clusters
# ==========================================================

dna_tests <- dplyr::bind_rows(
  lapply(genes, function(g) {
    
    values <- as.numeric(dna[[g]])
    ok <- !is.na(values)
    
    if (
      sum(values[ok] == 1) < DNA_MIN_N ||
      sum(ok) < 20
    ) {
      return(NULL)
    }
    
    dplyr::bind_rows(
      lapply(sort(unique(dna$Cluster)), function(k) {
        
        is_k <- dna$Cluster[ok] == k
        altered <- values[ok] == 1
        
        if (sum(is_k) == 0 || sum(!is_k) == 0) {
          return(NULL)
        }
        
        tab <- table(
          factor(is_k, levels = c(FALSE, TRUE)),
          factor(altered, levels = c(FALSE, TRUE))
        )
        
        ft <- fisher.test(tab)
        
        tibble::tibble(
          Gene = g,
          Cluster = k,
          n_cluster = sum(is_k),
          altered_cluster = sum(altered & is_k),
          n_rest = sum(!is_k),
          altered_rest = sum(altered & !is_k),
          freq_cluster = mean(altered[is_k]),
          freq_rest = mean(altered[!is_k]),
          odds_ratio = unname(ft$estimate),
          p_value = ft$p.value
        )
      })
    )
  })
)

# ==========================================================
# BH correction and direction
# ==========================================================

if (nrow(dna_tests) > 0) {
  
  dna_tests <- dna_tests %>%
    dplyr::mutate(
      p_adj_BH = p.adjust(p_value, method = "BH"),
      direction = dplyr::case_when(
        freq_cluster > freq_rest ~ "enriched",
        freq_cluster < freq_rest ~ "depleted",
        TRUE ~ "no_difference"
      ),
      significant_BH_0_05 = p_adj_BH < 0.05
    ) %>%
    dplyr::arrange(p_adj_BH)
  
  readr::write_csv(
    dna_tests,
    file.path(OUT_DIR, "02_DNA_subtype_enrichment_Fisher_BH.csv")
  )
  
  # Significant alterations
  dna_sig <- dna_tests %>%
    dplyr::filter(significant_BH_0_05)
  
  print(dna_sig, n = 100)
  
} else {
  warning("No DNA alterations passed the minimum frequency filter.")
}


# -----------------------------------------------------------------------------
# 4. mIHC: correlate *measured* cell proportions with RNA IFN and MHC signals
# -----------------------------------------------------------------------------
clin <- read_excel(CLINICAL_XLSX)
stopifnot(all(c('mIHC_Slide_ID','PatID (RNAseq)') %in% names(clin)))
slide_map <- clin %>% transmute(SlideID=clean_id(mIHC_Slide_ID),
                                PatientID=clean_id(`PatID (RNAseq)`)) %>%
 dplyr:: filter(!is.na(SlideID),!is.na(PatientID)) %>% distinct()
assert_unique(slide_map,'SlideID','slide mapping')

prep_panel <- function(path, panel, is_slide) {
  df <- as_tibble(readRDS(path))
  stopifnot('PatID' %in% names(df))
  df <- df %>% mutate(PatID=clean_id(PatID))
  if (is_slide) df <- df %>% rename(SlideID=PatID) %>%
    left_join(slide_map,by='SlideID')
  else df <- df %>% mutate(PatientID=PatID)
  features <- grep('_[Pp]rop$',names(df),value=TRUE)
  df <- df %>% select(PatientID,all_of(features)) %>% filter(!is.na(PatientID))
  # Replicate slices summarized as per-patient median, never counted as patients.
  df <- df %>% group_by(PatientID) %>%
    summarise(across(all_of(features),~{
      a <- suppressWarnings(as.numeric(.x)); if(all(is.na(a))) NA_real_ else median(a,na.rm=TRUE)
    }),.groups='drop')
  rename_with(df,~paste0(panel,'__',.x),all_of(features))
}
p1 <- prep_panel(PANEL_ONE_RDS,'P1',TRUE)
p2 <- prep_panel(PANEL_TWO_RDS,'P2',FALSE)
p1$PatientID
p2$PatientID
meta$PatientID

mihc <- dplyr::full_join(p1,p2,by='PatientID') %>%
  inner_join(meta %>% dplyr::select(PatientID,Cluster),by='PatientID')
#write_csv(mihc,file.path(OUT_DIR,'03_mIHC_mapped_to_clusters.csv'))
message('mIHC matched to clusters: ',nrow(mihc))
mihc_features <- setdiff(names(mihc),c('PatientID','Cluster'))
mihc_kw <- kw_tests(mihc,mihc_features,min_n=MIN_M_IHC_PER_CLUSTER)
write_csv(mihc_kw,file.path(OUT_DIR,'03_mIHC_cluster_KW_BH.csv'))

# mIHC proportions can show infiltration/phenotype, not prove IFN functionality.
selected_rna <- intersect(c('HALLMARK_INTERFERON_ALPHA_RESPONSE',
                            'HALLMARK_INTERFERON_GAMMA_RESPONSE',
                            'TF_STAT1','TF_IRF1','PATH_JAK-STAT'),names(rna_all))
matched <- mihc %>% left_join(rna_all %>% select(PatientID,all_of(selected_rna)),by='PatientID')
write_csv(matched,file.path(OUT_DIR,'03_mIHC_RNA_matched.csv'))
cor_tbl <- bind_rows(lapply(selected_rna,function(rna_feature) {
  bind_rows(lapply(mihc_features,function(mfeature) {
    ok <- complete.cases(matched[,c(rna_feature,mfeature)])
    if (sum(ok)<10 || length(unique(matched[[mfeature]][ok]))<3) return(NULL)
    ct <- suppressWarnings(cor.test(matched[[rna_feature]][ok],matched[[mfeature]][ok],method='spearman',exact=FALSE))
    tibble(RNA_feature=rna_feature,mIHC_feature=mfeature,n=sum(ok),rho=unname(ct$estimate),p_value=ct$p.value)
  }))
}))
if (nrow(cor_tbl)>0) cor_tbl <- cor_tbl %>% mutate(p_adj_BH=p.adjust(p_value,'BH')) %>% arrange(p_adj_BH)
write_csv(cor_tbl,file.path(OUT_DIR,'03_RNA_IFN_mIHC_Spearman_BH.csv'))

# -----------------------------------------------------------------------------
# 5. Cross-omic network: observed DNA -> RNA regulator -> mIHC associations
# -----------------------------------------------------------------------------
# An edge means *statistical association* only. It is not a proven mechanism.
# DNA-RNA edges use Wilcoxon, RNA-mIHC edges use Spearman.
if (exists('dna') && exists('dna_tests') && nrow(dna_tests)>0) {
  selected_genes <- dna_tests %>% filter(p_adj_BH<0.10,direction=='enriched') %>%
    distinct(Gene) %>% pull(Gene)
  if (length(selected_genes)==0) {
    selected_genes <- dna_tests %>% arrange(p_value) %>% distinct(Gene) %>% slice_head(n=25) %>% pull(Gene)
    message('No DNA alterations pass FDR<0.10; exploratory top-25 selection used')
  }
  reg_feats <- intersect(c('TF_STAT1','TF_IRF1','TF_IRF7','TF_SMAD3','TF_HNF4A','TF_MYC',
                           'PATH_MAPK','PATH_JAK-STAT','PATH_TGFb'),names(rna_all))
  dna_rna <- dna %>% left_join(rna_all %>% select(PatientID,all_of(reg_feats)),by='PatientID')
  edges <- bind_rows(lapply(selected_genes,function(g) {
    bind_rows(lapply(reg_feats,function(r) {
      a <- suppressWarnings(as.numeric(dna_rna[[g]])); b <- dna_rna[[r]]
      ok <- !is.na(a)&is.finite(b)
      if (sum(ok)<15 || sum(a[ok]==1)<5 || sum(a[ok]==0)<5) return(NULL)
      wt <- suppressWarnings(wilcox.test(b[ok & a==1],b[ok & a==0],exact=FALSE))
      tibble(from=paste0('DNA:',g),to=paste0('RNA:',r),type='DNA_RNA',n=sum(ok),
             effect=median(b[ok & a==1])-median(b[ok & a==0]),p_value=wt$p.value)
    }))
  }))
  if (nrow(edges)>0) {
    edges <- edges %>% mutate(p_adj_BH=p.adjust(p_value,'BH')) %>% arrange(p_adj_BH)
    write_csv(edges,file.path(OUT_DIR,'04_DNA_RNA_association_edges.csv'))
  }
}
if (nrow(cor_tbl)>0) {
  rna_mihc_edges <- cor_tbl %>% transmute(from=paste0('RNA:',RNA_feature),
                                          to=paste0('mIHC:',mIHC_feature),type='RNA_mIHC',n,effect=rho,p_value,p_adj_BH)
  write_csv(rna_mihc_edges,file.path(OUT_DIR,'04_RNA_mIHC_association_edges.csv'))
}

# -----------------------------------------------------------------------------
# 6. Eight treated patients: descriptive overlay only
# -----------------------------------------------------------------------------
if (!is.na(RESPONSE_CSV) && file.exists(RESPONSE_CSV)) {
  response <- read_csv(RESPONSE_CSV,show_col_types=FALSE) %>%
    mutate(PatientID=clean_id(PatientID),Response=toupper(trimws(Response)))
  stopifnot(all(c('PatientID','Response') %in% names(response)))
  assert_unique(response,'PatientID','response file')
  response_overlay <- rna_all %>% inner_join(response,by='PatientID') %>%
    left_join(mihc %>% select(-Cluster),by='PatientID')
  write_csv(response_overlay,file.path(OUT_DIR,'05_Ivosidenib_patient_overlay.csv'))
  response_features <- intersect(c(selected_programmes, 'TF_STAT1','TF_IRF1','TF_SMAD3',
                                   'PATH_JAK-STAT','PATH_MAPK','PATH_TGFb'),names(response_overlay))
  if(length(response_features)>0) {
    d <- response_overlay %>% select(PatientID,Response,Cluster,all_of(response_features)) %>%
      pivot_longer(all_of(response_features),names_to='Feature',values_to='Score')
    p <- ggplot(d,aes(x=Response,y=Score,colour=Cluster))+
      geom_point(size=2,position=position_jitter(width=.06,height=0))+
      facet_wrap(~Feature,scales='free_y',ncol=4)+theme_bw(base_size=9)+
      labs(title='Exploratory ivosidenib overlay: individual patients (no predictive claims)')
    ggsave(file.path(OUT_DIR,'05_Ivosidenib_patient_overlay.pdf'),p,width=14,height=10)
  }
} else message('Response overlay skipped: set RESPONSE_CSV with PatientID and DC/PD.')

message('Complete. Results: ',normalizePath(OUT_DIR))
