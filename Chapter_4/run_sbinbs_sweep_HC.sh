#!/usr/bin/env bash
# =====================================================================
# run_sbinbs_sweep_HC.sh -- sbiNBS (SPECTRAL) on CN1, Hanover+Canada data.
#
# ONE script, TWO sweeps over the same grid:
#   PART A  HVG10k    : unsupervised selection -- top-10000 most variable genes
#   PART B  GRN1000_HC: RNA restricted to the top-1000 variable GRN genes
#
# Inputs (both parts):
#   RNA  = counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds
#          (batch-corrected log counts; converted to CSV once and cached)
#   MUT  = Data/Combined_binary_matrix.csv  (511-gene panel; unchanged)
#   191 RNA samples (ID-harmonised) -> 183 have mutation data; that is the
#   cohort, all with survival data, including all 8 IDH1 patients.
#
# Results are tagged per part, so nothing overwrites your earlier GRN_1000 runs:
#   PART A -> sbiNBS_<Net>_full_top10000var_BETA_*_CL_*
#   PART B -> sbiNBS_<Net>_full_GRN1000_HC_BETA_*_CL_*
# =====================================================================
set -euo pipefail

# --- server layout (EDIT ONLY THESE IF YOU MOVE THINGS) --------------
PROJECT="/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS"
CODE="$PROJECT/code"                       # where run_sweep_sbinbs.py lives
SUPPORT="$PROJECT/iCCA-NBS-internship"     # pyNBS_core/, python_utils/
VENV="$PROJECT/.venv"
DATA="$PROJECT/Data"
NETDIR="$PROJECT/networks"
RESULTS="$PROJECT/results"

GRN_DIR="/mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Other/GRN_Hanover_Canada"
RNA_FILE="$GRN_DIR/counts_corrected_log_final_hanover_Canada_batch_cor_ORDids.rds"
RNA_ORIENT="auto"        # auto | genes_x_samples | samples_x_genes
# Sample IDs are already harmonised to ORD-...../LBR-.... by STEP 5c of the
# ComBat-seq R script, so no mapping is applied here. (If you ever point
# RNA_FILE at a matrix with raw 19094-.... IDs, add: --rna-id-map IDs.xlsx)
GENESET_FILE="$GRN_DIR/top1000_variable_genes_selected_clusters.csv"
# GENECOL="gene"         # uncomment + set if column auto-detection picks wrong

# --- which parts to run (1 = run, 0 = skip) --------------------------
RUN_NOFS=1               # PART A: no feature selection
RUN_GRN=1                # PART B: GRN top-1000

# --- PART A flavour --------------------------------------------------
#   top_var = the N most variable RNA genes (variance of the log2 values)
#   all_rna = every RNA gene (~19k)            <- literal "no feature selection"
#   strict  = RNA genes that are in the 511-gene mutation panel (~500)
#             (the original multiNBS baseline)
NOFS_MODE="top_var"
N_TOP_VAR=10000          # only used when NOFS_MODE="top_var"
NOFS_TAG="HVG10k"

# --- sweep grid (shared by both parts) -------------------------------
NETWORKS="ideker interactome cancersub"
NETMODE="full"            # full | intersect
KS="5 6 7 8"
BETAS="0.2 0.3 0.4 0.5 0.6 0.7 0.8"   # beta = weight on MUTATIONS, (1-beta) on RNA
NITER=2500
SUBSAMPLE=0.9
# =====================================================================

[ -f "$RNA_FILE" ]     || { echo "MISSING RNA matrix: $RNA_FILE"; exit 1; }
[ -f "$GENESET_FILE" ] || { echo "MISSING gene list: $GENESET_FILE"; exit 1; }
command -v Rscript >/dev/null || { echo "Rscript not on PATH -- needed to read the .rds"; exit 1; }

source "$VENV/bin/activate"
cd "$CODE"

# run_one <gene-mode> <tag> [extra args...]
run_one() {
  local gmode="$1"; shift
  local tag="$1"; shift
  for net in $NETWORKS; do
    for k in $KS; do
      for b in $BETAS; do
        echo; echo "####### $tag | NET=$net K=$k BETA=$b #######"
        python run_sweep_sbinbs.py \
          --nbs-repo   "$SUPPORT" \
          --base-dir   "$PROJECT" \
          --data-dir   "$DATA" \
          --net-dir    "$NETDIR" \
          --results-dir "$RESULTS" \
          --network "$net" --network-mode "$NETMODE" \
          --gene-mode "$gmode" --gene-set "$tag" --n-top-var "$N_TOP_VAR" "$@" \
          --beta "$b" -k "$k" --n-iter "$NITER" --subsample-prop "$SUBSAMPLE" \
          --sm-file Combined_binary_matrix.csv \
          --rna-file "$RNA_FILE" --rna-orient "$RNA_ORIENT" \
          --surv-file Combined_clinical.csv \
          --clinical-file Combined_clinical_IDH1.csv \
          --idh1-col IDH1_response
      done
    done
  done
}

N_MODELS=$(( $(echo $NETWORKS | wc -w) * $(echo $KS | wc -w) * $(echo $BETAS | wc -w) ))
echo "============================================================"
echo "sbiNBS SPECTRAL | networks=$NETWORKS ($NETMODE)"
echo "K: $KS   BETA: $BETAS   NITER=$NITER"
echo "RNA:  $RNA_FILE ($RNA_ORIENT)"
echo "PART A $NOFS_TAG ($NOFS_MODE, N=$N_TOP_VAR): RUN_NOFS=$RUN_NOFS"
echo "PART B GRN1000_HC:                        RUN_GRN=$RUN_GRN"
echo "models per part: $N_MODELS"
echo "results: $RESULTS"
echo "============================================================"

if [ "$RUN_NOFS" -eq 1 ]; then
  echo; echo "################ PART A -- $NOFS_TAG ($NOFS_MODE) ################"
  run_one "$NOFS_MODE" "$NOFS_TAG"
fi

if [ "$RUN_GRN" -eq 1 ]; then
  echo; echo "################ PART B -- GRN top-1000 ################"
  run_one "filter" "GRN1000_HC" \
    --gene-set-file "$GENESET_FILE" ${GENECOL:+--gene-col "$GENECOL"}
fi

echo
echo "============================================================"
echo "DONE. Cumulative table: $RESULTS/sbinbs_summary_table.csv"
echo "Sorted by PAC then log-rank (most stable + separating on top)."
echo "============================================================"
column -s, -t "$RESULTS/sbinbs_summary_table.csv" 2>/dev/null | head -25 || cat "$RESULTS/sbinbs_summary_table.csv"
