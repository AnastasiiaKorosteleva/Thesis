#!/usr/bin/env python3
"""
run_sweep_sbinbs.py -- sbiNBS (SPECTRAL clustering) on iCCA data, with GRN
feature selection. One run = one model = one row in a cumulative summary table.

This is the SPECTRAL pipeline (the one that produced the well-separated
8-cluster KM plot, p~0.009), NOT the MultiNBS/NMF pipeline. Differences:

  * Clustering     : consensus SPECTRAL clustering on a cosine Patient
                     Similarity Network (sklearn SpectralClustering, affinity=
                     'precomputed', then hierarchical cut of the co-association
                     matrix). MultiNBS used netNMF instead.
  * Feature select : a GRN gene list (GRN_1000 by default) restricts the RNA
                     gene space BEFORE combining -- this is the feature
                     selection that makes patients separate. Without it (full
                     interactome / Ideker, no gene list) the signal is smeared
                     over ~20-31k genes and everyone collapses into one cluster.
  * Network mode   : 'full' (dynamic zero-padding downstream, like the notebook)
                     or 'intersect'.

The heavy, battle-tested functions (calc_combined_matrix, network_propagation,
run_consensus spectral, cluster_KMplot, align_with_network, load_gene_set) are
IMPORTED from your repo's SBI_modified + python_utils packages -- nothing is
reimplemented, so results match the notebook exactly. On top of that this
script adds the same deliverables we built for MultiNBS:

  * cluster-vs-clinical association table (chi2/Fisher + Kruskal-Wallis, BH FDR)
  * IDH1-separation text (how the IDH1 patients spread across clusters,
    distinguishing 'progressive disease' vs 'disease control')
  * one cumulative summary row per model:
      model | network | k | beta | logrank_p | pac | idh1_separation | ...

----------------------------------------------------------------------------
PATHS -- two roots, because the CODE lives in the internship repo but the
COMBINED DATA lives in the MultiNBS project folder:

  --nbs-repo   : root of the iCCA-NBS-internship repo (contains pyNBS_core/ and
                 python_utils/, and data/reference/GRN_genes.xlsx). Needed for
                 the sbiNBS code + the GRN gene lists.
  --data-dir   : where the combined matrices + clinical file live
                 (default <base-dir>/Data).
  --net-dir    : where the network edge lists live (default <base-dir>/networks).
  --results-dir: where outputs + the cumulative table land (default
                 <base-dir>/results).

<base-dir> defaults to the parent of this script's directory (i.e. run it from
<project>/code/). GRN lists come from <nbs-repo>/data/reference/GRN_genes.xlsx.

Typical use (from inside code/)::

    python run_sweep_sbinbs.py --nbs-repo /path/to/iCCA-NBS-internship \
        --network ideker --network-mode full --gene-set GRN_1000 \
        --beta 0.7 -k 8

Sweep: see run_sweep.sh (set PIPELINE=sbinbs).
----------------------------------------------------------------------------
"""
import argparse
import os
import sys
import time
import json
import random
from datetime import datetime

# Headless backend -- must be set before pyplot is imported anywhere.
import matplotlib
matplotlib.use("Agg")

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(
        description="Run sbiNBS (spectral clustering + GRN feature selection) "
                    "on iCCA data; append one summary row per model.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # --- sbiNBS hyperparameters (were the notebook CONFIG constants) ---
    p.add_argument("--beta", type=float, default=0.7,
                   help="RNA weight when combining mutation + RNA "
                        "(sweep: 0.2 .. 0.8).")
    p.add_argument("--clusters", "-k", type=int, default=8,
                   help="Number of patient clusters K.")
    p.add_argument("--alpha", type=float, default=0.7,
                   help="Network propagation coefficient.")
    p.add_argument("--n-iter", type=int, default=2500,
                   help="Number of subsample+spectral iterations for the "
                        "consensus (notebook used 2500).")
    p.add_argument("--subsample-prop", type=float, default=0.9,
                   help="Fraction of patients sampled per consensus iteration.")
    p.add_argument("--seed", type=int, default=123,
                   help="RNG seed (notebook rnd=123).")

    # --- Feature selection (GRN / STIM / HVG gene list) ----------------
    p.add_argument("--gene-mode",
                   choices=["filter", "all_rna", "top_var", "strict"],
                   default="filter",
                   help="How the gene space is defined. "
                        "'filter' = RNA restricted to --gene-set / "
                        "--gene-set-file, unioned with the mutation panel "
                        "(feature selection; the good run). "
                        "'all_rna' = NO feature selection: every RNA gene is "
                        "kept (gene list ignored). "
                        "'top_var' = the --n-top-var most variable RNA genes, "
                        "computed from this matrix (gene list ignored). "
                        "'strict' = intersection of RNA genes and mutation-panel "
                        "genes only (original multiNBS baseline).")
    p.add_argument("--gene-set",
                   default="GRN_1000",
                   help="Gene set that restricts the RNA gene space (the "
                        "feature selection). One of the built-in names "
                        "(GRN_500, GRN_1000, STIM, GRN_CLINIC, HVG_500, "
                        "HVG_1000) loaded from --ref-dir; OR any free-text "
                        "label when --gene-set-file is given (the label is "
                        "then only used to tag output folders / job names).")
    p.add_argument("--n-top-var", type=int, default=10000,
                   help="Number of most-variable RNA genes kept when "
                        "--gene-mode top_var (variance of the log-expression "
                        "values, computed over all samples in --rna-file).")
    p.add_argument("--gene-set-file", default=None,
                   help="Path to an EXTERNAL gene list (.csv/.tsv/.txt/.xlsx). "
                        "Overrides the built-in --gene-set loader; --gene-set "
                        "is then just the tag. Gene column is auto-detected "
                        "(gene/Gene/symbol/gene_name/x/...) or set it with "
                        "--gene-col.")
    p.add_argument("--gene-col", default=None,
                   help="Column name holding gene symbols in --gene-set-file. "
                        "Default: auto-detect.")

    # --- Network ---
    p.add_argument("--network", choices=["ideker", "interactome", "cancersub"],
                   default="ideker",
                   help="Molecular network to propagate over. The good run "
                        "used 'ideker' with --network-mode full + GRN_1000.")
    p.add_argument("--network-mode", choices=["full", "intersect"],
                   default="full",
                   help="'full' = keep whole network, zero-pad missing genes "
                        "downstream (notebook default). 'intersect' = restrict "
                        "to genes present in both matrix and network.")

    # --- Paths -----------------------------------------------------------
    p.add_argument("--nbs-repo", default=None,
                   help="Root of the iCCA-NBS-internship repo (has pyNBS_core/, "
                        "python_utils/, data/reference/GRN_genes.xlsx). "
                        "REQUIRED -- the sbiNBS code + GRN lists live here.")
    p.add_argument("--base-dir", default=None,
                   help="Project root for DATA. Default: parent of this script.")
    p.add_argument("--data-dir", default=None,
                   help="Input data directory. Default: <base-dir>/Data")
    p.add_argument("--net-dir", default=None,
                   help="Networks directory. Default: <base-dir>/networks")
    p.add_argument("--results-dir", default=None,
                   help="Results directory. Default: <base-dir>/results")
    p.add_argument("--ref-dir", default=None,
                   help="Directory holding GRN_genes.xlsx etc. "
                        "Default: <nbs-repo>/data/reference")

    p.add_argument("--sm-file", default="Combined_binary_matrix.csv",
                   help="Binary somatic-mutation matrix (0/1), rel. to --data-dir.")
    p.add_argument("--rna-file", default="combined_RNA_TPM.csv",
                   help="Combined RNA matrix, rel. to --data-dir. Accepts .csv "
                        "or .rds (an .rds is converted to CSV once via Rscript "
                        "and cached in --data-dir as <stem>__from_rds.csv).")
    p.add_argument("--rna-id-map", default=None,
                   help="Sample-ID mapping table (.xlsx/.csv), rel. to "
                        "--data-dir, e.g. IDs.xlsx. Translates RNA sample IDs "
                        "(Hanover 19094-....) into the IDs used by the "
                        "mutation/clinical files (ORD-.......). IDs not in the "
                        "table are left unchanged.")
    p.add_argument("--id-map-from", default="PatID_RNAseq",
                   help="Source-ID column in --rna-id-map.")
    p.add_argument("--id-map-to", default="FMI_Order_ID",
                   help="Target-ID column in --rna-id-map.")
    p.add_argument("--rna-orient",
                   choices=["auto", "samples_x_genes", "genes_x_samples"],
                   default="auto",
                   help="Orientation of --rna-file. R expression matrices are "
                        "usually genes x samples; the combine step needs "
                        "samples x genes. 'auto' detects it from gene symbols.")
    p.add_argument("--surv-file", default="Combined_clinical.csv",
                   help="Clinical file for the KM plot. 'none' to skip KM.")
    p.add_argument("--clinical-file", default="Combined_clinical.csv",
                   help="Clinical file for the association table. 'none' to skip. "
                        "First column = patient ID.")
    p.add_argument("--idh1-col", default="IDH1_response",
                   help="IDH1 treatment-response column in the clinical file.")

    # KM survival column remap (the sbiNBS KM plotter hard-codes
    # 'overall_survival' + 'vital_status'; real files rarely use those).
    p.add_argument("--os-time-col", default="auto",
                   help="Survival TIME column. 'auto' tries overall_survival, "
                        "'OS (days)', OS_days, OS_MONTHS.")
    p.add_argument("--os-event-col", default="auto",
                   help="Event column (1=event,0=censored). 'auto' tries "
                        "vital_status, OS_STATUS, OS_EVENT.")
    p.add_argument("--os-time-unit", choices=["auto", "days", "months"],
                   default="auto",
                   help="Unit of --os-time-col; months are converted to days.")

    p.add_argument("--network-ideker-file", default="Ideker_lab_Network.txt")
    p.add_argument("--network-interactome-file",
                   default="Human_Interactome_GeneNames_v2.txt")
    p.add_argument("--network-cancersub-file", default="CancerSubnetwork.txt")

    return p.parse_args()


# ===========================================================================
# Downstream-deliverable helpers -- reused verbatim from run_sweep_multinbs.py
# so the sbiNBS summary table has the SAME columns and semantics.
# ===========================================================================
def resolve(path, base):
    """Join `path` onto `base` unless it is already absolute."""
    if path is None:
        return None
    return path if os.path.isabs(path) else os.path.join(base, path)


def rds_to_csv_cache(rds_path, cache_dir, verbose=True):
    """Convert an .rds expression matrix to CSV once and cache it.

    pandas cannot read R serialization, so the conversion is delegated to
    Rscript (handles matrix, data.frame and dgCMatrix via as.matrix); pyreadr
    is used as a fallback if Rscript is unavailable. The cache is rebuilt only
    when it is older than the .rds, so a sweep of N runs converts once.

    Returns the path of the cached CSV (rownames in the first column).
    """
    import subprocess
    import shutil

    try:
        os.makedirs(cache_dir, exist_ok=True)
        probe = os.path.join(cache_dir, ".write_probe")
        open(probe, "w").close()
        os.remove(probe)
    except OSError:
        import tempfile
        cache_dir = tempfile.gettempdir()
        if verbose:
            print(f"[rds] cache dir not writable -> caching in {cache_dir}")
    stem = os.path.splitext(os.path.basename(rds_path))[0]
    cache_fp = os.path.join(cache_dir, stem + "__from_rds.csv")

    if os.path.exists(cache_fp) and \
            os.path.getmtime(cache_fp) >= os.path.getmtime(rds_path):
        if verbose:
            print(f"[rds] using cached conversion: {cache_fp}")
        return cache_fp

    rscript = shutil.which("Rscript")
    if rscript:
        r_code = (
            'args <- commandArgs(trailingOnly=TRUE);'
            'args <- args[args != "--args"];'
            'x <- readRDS(args[1]);'
            'if (is.list(x) && !is.data.frame(x)) '
            'stop("RDS does not hold a matrix/data.frame but a list/S4 object");'
            'm <- as.matrix(x);'
            'cat("R: read", nrow(m), "rows x", ncol(m), "cols\\n");'
            'write.csv(m, args[2], quote=FALSE)'
        )
        tmp_fp = cache_fp + ".tmp"
        if verbose:
            print(f"[rds] converting via Rscript -> {cache_fp}")
        proc = subprocess.run([rscript, "-e", r_code, rds_path, tmp_fp],
                              capture_output=True, text=True)
        if proc.returncode != 0 or not os.path.exists(tmp_fp):
            raise SystemExit(
                "ERROR: Rscript failed to convert the .rds:\n"
                + (proc.stderr or proc.stdout))
        os.replace(tmp_fp, cache_fp)
        if verbose and proc.stdout:
            print("   " + proc.stdout.strip())
        return cache_fp

    try:
        import pyreadr
    except ImportError:
        raise SystemExit(
            "ERROR: cannot read .rds -- neither Rscript nor pyreadr is "
            "available. Either make Rscript visible on PATH, or "
            "`pip install pyreadr`, or export the matrix to CSV in R "
            "yourself and pass that CSV to --rna-file.")
    if verbose:
        print(f"[rds] converting via pyreadr -> {cache_fp}")
    res = pyreadr.read_r(rds_path)
    df = res[None] if None in res else list(res.values())[0]
    df.to_csv(cache_fp)
    return cache_fp


def apply_sample_id_map(rna, map_path, from_col="PatID_RNAseq",
                        to_col="FMI_Order_ID", verbose=True):
    """Translate RNA sample IDs via a mapping table (e.g. Data/IDs.xlsx).

    Replicates STEP 3 of merge_tpm_Combat.R: Hanover RNA-seq IDs (19094-....)
    become FMI order IDs (ORD-.......), which is what the mutation matrix and
    the clinical files use. 'no seq' placeholders, blank targets and duplicated
    source IDs are dropped, exactly as in the R script. Sample IDs absent from
    the map (e.g. the Canada LBR-.... IDs, which already match) are left as is.
    """
    ext = os.path.splitext(map_path)[1].lower()
    m = pd.read_excel(map_path) if ext in (".xlsx", ".xls") \
        else pd.read_csv(map_path)
    for c in (from_col, to_col):
        if c not in m.columns:
            raise SystemExit(f"ERROR: column '{c}' not in {map_path}. "
                             f"Columns: {list(m.columns)}")
    m[from_col] = m[from_col].astype(str).str.strip()
    m[to_col] = m[to_col].astype(str).str.strip()

    bad_from = (m[from_col].str.contains("no seq", case=False, na=True)
                | m[from_col].isin(["", "nan", "NaN", "None"]))
    bad_to = m[to_col].isin(["", "nan", "NaN", "None"])
    m = m[~bad_from & ~bad_to].drop_duplicates(subset=[from_col])
    mapping = dict(zip(m[from_col], m[to_col]))

    hits = [i for i in rna.index if i in mapping]
    new_index = [mapping.get(i, i) for i in rna.index]
    if pd.Index(new_index).duplicated().any():
        dup = pd.Index(new_index)[pd.Index(new_index).duplicated()].tolist()
        raise SystemExit("ERROR: sample-ID mapping produced duplicate IDs: "
                         f"{dup[:10]}")
    rna = rna.copy()
    rna.index = new_index
    if verbose:
        print(f"[rna] ID map {os.path.basename(map_path)}: "
              f"{len(mapping)} usable mappings | {len(hits)} sample IDs "
              f"translated | {len(rna) - len(hits)} left unchanged")
    return rna


def load_rna_matrix(path, cache_dir, orient="auto", gene_vocab=None,
                    id_map=None, id_map_from="PatID_RNAseq",
                    id_map_to="FMI_Order_ID", verbose=True):
    """Load the RNA matrix from .csv or .rds, returned as PATIENTS x GENES.

    Expression matrices in R are conventionally genes x samples, while
    calc_combined_matrix expects samples x genes, so orientation is resolved
    here. `orient='auto'` picks the axis whose labels overlap `gene_vocab`
    (mutation genes + the feature-selection gene list) more, and transposes if
    the gene labels are on the index.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext in (".rds",):
        csv_fp = rds_to_csv_cache(path, cache_dir, verbose=verbose)
        rna = pd.read_csv(csv_fp, index_col=0, low_memory=False)
    else:
        rna = pd.read_csv(path, sep=",", header=0, index_col=0,
                          low_memory=False)

    rna.index = rna.index.astype(str).str.strip()
    rna.columns = rna.columns.astype(str).str.strip()

    if orient == "genes_x_samples":
        transpose = True
    elif orient == "samples_x_genes":
        transpose = False
    else:
        if not gene_vocab:
            raise ValueError("orient='auto' needs gene_vocab")
        vocab = {str(g).upper().strip() for g in gene_vocab}
        hit_cols = len(vocab & {c.upper() for c in rna.columns})
        hit_rows = len(vocab & {r.upper() for r in rna.index})
        transpose = hit_rows > hit_cols
        if verbose:
            print(f"[rna] orientation auto-detect: gene-name hits on "
                  f"columns={hit_cols}, on index={hit_rows} -> "
                  f"{'genes x samples (transposing)' if transpose else 'samples x genes (as is)'}")
        if max(hit_cols, hit_rows) == 0:
            raise SystemExit(
                "ERROR: no gene symbols recognised on either axis of "
                f"{path}. Check the matrix / set --rna-orient explicitly.")

    if transpose:
        rna = rna.T

    if id_map:
        rna = apply_sample_id_map(rna, id_map, from_col=id_map_from,
                                  to_col=id_map_to, verbose=verbose)

    if verbose:
        print(f"[rna] {path} -> {rna.shape[0]} samples x {rna.shape[1]} genes")
        print(f"[rna] first 3 sample IDs: {list(rna.index[:3])}")
    return rna


def load_gene_set_file(path, gene_col=None, label="CUSTOM"):
    """Read an external gene list (.csv/.tsv/.txt/.xlsx) and return a clean,
    de-duplicated list of UPPERCASE gene symbols.

    Same output contract as python_utils.gene_set_loading.load_gene_set, so it
    can be dropped straight into calc_combined_matrix(gene_filter_list=...).

    Gene column resolution order:
      1. --gene-col if given;
      2. a column named (case-insensitively) gene, genes, gene_name,
         gene_symbol, symbol, hgnc_symbol, feature, x, V1;
      3. the only non-index column if the file has one;
      4. the first column that looks like text (fallback).
    An unnamed first column written by R (row numbers) is dropped.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    elif ext in (".tsv", ".txt"):
        df = pd.read_csv(path, sep="\t")
    else:
        df = pd.read_csv(path)

    # Drop R's unnamed row-number column.
    df = df.loc[:, [c for c in df.columns
                    if not str(c).startswith("Unnamed:")]]

    if gene_col is not None:
        if gene_col not in df.columns:
            raise SystemExit(
                f"ERROR: --gene-col '{gene_col}' not in {path}. "
                f"Columns: {list(df.columns)}")
        col = gene_col
    else:
        candidates = ["gene", "genes", "gene_name", "gene_symbol", "symbol",
                      "hgnc_symbol", "feature", "x", "v1", "gene_id"]
        lower = {str(c).lower().strip(): c for c in df.columns}
        col = next((lower[c] for c in candidates if c in lower), None)
        if col is None:
            if df.shape[1] == 1:
                col = df.columns[0]
            else:
                obj = [c for c in df.columns if df[c].dtype == object]
                col = obj[0] if obj else df.columns[0]
            print(f"[gene-set] no standard gene column name found in "
                  f"{list(df.columns)} -> using '{col}'")

    genes = df[col].dropna().tolist()
    genes = [str(g).upper().strip() for g in genes]
    genes = [g for g in genes if g and g.upper() != "NAN"]
    genes = list(dict.fromkeys(genes))  # dedupe, preserve order

    print(f"Number of genes in the {label} restricted list: {len(genes)} "
          f"(file={path}, column='{col}')")
    print("First 10:\n", genes[:10])
    return genes


def compute_pac(co_matrix, low=0.1, high=0.9):
    """Proportion of Ambiguous Clustering (Senbabaoglu 2014). Exact replica of
    compute_pac() in pyNBS_core/SBI_modified/sbiNBS_utils.py: fraction of
    patient-pairs (upper triangle, no diagonal) whose consensus co-clustering
    frequency falls strictly between `low` and `high`. Low PAC = stable."""
    M = np.asarray(co_matrix, dtype=float)
    vals = M[np.triu_indices_from(M, k=1)]
    return float(np.mean((vals > low) & (vals < high)))


def clinical_association_table(cluster_assign, clinical_fp, save_args,
                               delimiter=",", min_nonnull=3):
    """Test each clinical variable for association with cluster membership.

    numeric     -> Kruskal-Wallis across clusters
    categorical -> chi-square (Fisher's exact for 2x2) on cluster x category

    Writes <job>_cluster_clinical_association.csv and _crosstabs.csv into
    save_args['outdir']. Returns the association-table DataFrame.
    """
    import scipy.stats as stats

    clin = pd.read_csv(clinical_fp, sep=delimiter, index_col=0, low_memory=False)
    for c in clin.columns:
        if clin[c].dtype == object:
            coerced = pd.to_numeric(clin[c], errors="coerce")
            nonnull = clin[c].notna().sum()
            if nonnull > 0 and coerced.notna().sum() >= 0.9 * nonnull:
                clin[c] = coerced
    ca = cluster_assign.copy()
    ca.index = ca.index.astype(str)
    clin.index = clin.index.astype(str)
    common = [p for p in ca.index if p in clin.index]
    print(f"[clinical] cluster patients: {len(ca)} | clinical rows: {len(clin)} "
          f"| matched by ID: {len(common)}")
    if len(common) == 0:
        print("[clinical] WARNING: no patient IDs matched -> association skipped.")
        return None

    clusters = ca.loc[common]
    clin = clin.loc[common]

    assoc_rows = []
    crosstab_rows = []

    for var in clin.columns:
        col = clin[var]
        mask = col.notna()
        sub_vals = col[mask]
        sub_clust = clusters[mask]
        n_used = int(mask.sum())
        if n_used < min_nonnull or sub_clust.nunique() < 2:
            assoc_rows.append(dict(variable=var, type="(skipped)", test="none",
                                   statistic=np.nan, p_value=np.nan,
                                   n_used=n_used, n_levels=sub_vals.nunique()))
            continue

        is_numeric = pd.api.types.is_numeric_dtype(sub_vals) and sub_vals.nunique() > 6
        if is_numeric:
            groups = [sub_vals[sub_clust == c].values
                      for c in sorted(sub_clust.unique())]
            groups = [g for g in groups if len(g) > 0]
            try:
                stat, p = stats.kruskal(*groups)
                test = "kruskal-wallis"
            except ValueError:
                stat, p = np.nan, np.nan
                test = "kruskal-wallis(failed)"
            assoc_rows.append(dict(variable=var, type="numeric", test=test,
                                   statistic=stat, p_value=p,
                                   n_used=n_used, n_levels=sub_vals.nunique()))
            for c in sorted(sub_clust.unique()):
                v = sub_vals[sub_clust == c]
                crosstab_rows.append(dict(variable=var, cluster=c, type="numeric",
                                          summary=f"{v.mean():.3g} +/- {v.std():.3g}",
                                          n=len(v)))
        else:
            ct = pd.crosstab(sub_clust, sub_vals.astype(str))
            try:
                if ct.shape == (2, 2):
                    stat, p = stats.fisher_exact(ct.values)
                    test = "fisher-exact"
                else:
                    stat, p, _, _ = stats.chi2_contingency(ct.values)
                    test = "chi-square"
            except ValueError:
                stat, p = np.nan, np.nan
                test = "chi-square(failed)"
            assoc_rows.append(dict(variable=var, type="categorical", test=test,
                                   statistic=stat, p_value=p,
                                   n_used=n_used, n_levels=sub_vals.nunique()))
            for c in ct.index:
                row = ct.loc[c]
                total = row.sum()
                summary = "; ".join(
                    f"{lvl}: {int(cnt)} ({100*cnt/total:.0f}%)"
                    for lvl, cnt in row.items())
                crosstab_rows.append(dict(variable=var, cluster=c,
                                          type="categorical",
                                          summary=summary, n=int(total)))

    assoc = pd.DataFrame(assoc_rows)

    tested = assoc["p_value"].notna()
    assoc["p_adj_BH"] = np.nan
    pvals = assoc.loc[tested, "p_value"].values
    if len(pvals) > 0:
        order = np.argsort(pvals)
        ranked = pvals[order]
        m = len(pvals)
        adj = ranked * m / (np.arange(1, m + 1))
        adj = np.minimum.accumulate(adj[::-1])[::-1]
        adj = np.clip(adj, 0, 1)
        out = np.empty(m)
        out[order] = adj
        assoc.loc[tested, "p_adj_BH"] = out

    assoc = assoc.sort_values("p_value", na_position="last").reset_index(drop=True)
    crosstab = pd.DataFrame(crosstab_rows)

    outdir = save_args["outdir"]
    job = save_args["job_name"]
    assoc_path = outdir + job + "_cluster_clinical_association.csv"
    cross_path = outdir + job + "_cluster_clinical_crosstabs.csv"
    assoc.to_csv(assoc_path, index=False)
    crosstab.to_csv(cross_path, index=False)
    print("Saved clinical association table ->", assoc_path)
    print("Saved per-cluster crosstabs      ->", cross_path)
    print("\nTop cluster-vs-clinical associations:")
    print(assoc.head(10).to_string(index=False))
    return assoc


def idh1_separation_text(cluster_assign, clinical_fp, resp_col="IDH1_response",
                         delimiter=","):
    """How the IDH1 patients spread across clusters, e.g.
    'out of 8 IDH1 pts: cl1=3 (PD=2, DC=1), cl3=2 (DC=2)'.
    Returns (text, n_idh1, n_clusters_with_idh1)."""
    try:
        clin = pd.read_csv(clinical_fp, sep=delimiter, index_col=0,
                           low_memory=False)
    except Exception as e:
        return (f"(clinical read failed: {e})", 0, 0)
    if resp_col not in clin.columns:
        return (f"(no '{resp_col}' column in clinical file)", 0, 0)

    resp = clin[resp_col].dropna()
    resp = resp[resp.astype(str).str.strip() != ""]
    common = resp.index.intersection(cluster_assign.index)
    if len(common) == 0:
        return ("no IDH1 patients among clustered samples", 0, 0)

    sub = pd.DataFrame({"cluster": cluster_assign.loc[common],
                        "resp": resp.loc[common]})
    n_idh1 = len(sub)

    def short(lbl):
        parts = str(lbl).split()
        return "".join(p[0].upper() for p in parts) if parts else str(lbl)

    pieces = []
    for cl in sorted(sub["cluster"].unique()):
        g = sub[sub["cluster"] == cl]["resp"]
        by = g.map(short).value_counts()
        detail = ", ".join(f"{lbl}={int(n)}" for lbl, n in by.items())
        pieces.append(f"cl{int(cl)}={len(g)} ({detail})")
    n_clusters = sub["cluster"].nunique()
    text = f"out of {n_idh1} IDH1 pts: " + ", ".join(pieces)
    return (text, n_idh1, n_clusters)


def read_idh1_fisher_p(outdir, job_name, resp_col="IDH1_response"):
    """Pull the IDH1_response p-value from the association table this run wrote."""
    fp = outdir + job_name + "_cluster_clinical_association.csv"
    if not os.path.exists(fp):
        return (None, None)
    try:
        a = pd.read_csv(fp)
    except Exception:
        return (None, None)
    row = a[a["variable"] == resp_col]
    if row.empty:
        return (None, None)
    r = row.iloc[0]
    return (r.get("test"), r.get("p_value"))


def append_model_summary(summary_fp, row):
    """Append one model's row to the cumulative summary table (create with header
    on first write). De-duplicates on 'model' so a re-run overwrites its row."""
    cols = ["model", "network", "k", "beta", "logrank_p", "pac",
            "idh1_separation", "idh1_n", "idh1_n_clusters",
            "idh1_test", "idh1_fisher_p"]
    new = pd.DataFrame([row])[cols]
    if os.path.exists(summary_fp):
        try:
            old = pd.read_csv(summary_fp)
            old = old[old["model"] != row["model"]]
            out = pd.concat([old, new], ignore_index=True)
        except Exception:
            out = new
    else:
        out = new
    out = out.sort_values(["pac", "logrank_p"], na_position="last")
    out.to_csv(summary_fp, index=False)
    return summary_fp


# ===========================================================================
def main():
    args = parse_args()

    # --- Resolve project layout -----------------------------------------
    code_dir = os.path.dirname(os.path.abspath(__file__))
    base_dir = args.base_dir or os.path.dirname(code_dir)
    data_dir = args.data_dir or os.path.join(base_dir, "Data")
    net_dir = args.net_dir or os.path.join(base_dir, "networks")
    results_dir = args.results_dir or os.path.join(base_dir, "results")
    os.makedirs(results_dir, exist_ok=True)

    if not args.nbs_repo:
        sys.exit("ERROR: --nbs-repo is required (root of the iCCA-NBS-internship "
                 "repo: it holds pyNBS_core/, python_utils/ and "
                 "data/reference/GRN_genes.xlsx).")
    nbs_repo = os.path.abspath(args.nbs_repo)
    ref_dir = args.ref_dir or os.path.join(nbs_repo, "data", "reference")

    # Make the sbiNBS code importable (exactly like the notebook).
    sys.path.insert(0, nbs_repo)
    sys.path.insert(0, os.path.join(nbs_repo, "pyNBS_core"))
    from SBI_modified import data_import_tools as dit
    from SBI_modified import network_propagation as prop
    from SBI_modified import sbiNBS_utils
    from SBI_modified import pyNBS_plotting as plot
    import python_utils.network_alignment as na
    import python_utils.gene_set_loading as gsl
    from sklearn.metrics.pairwise import cosine_similarity
    from pathlib import Path

    # --- Reproducibility -------------------------------------------------
    np.random.seed(args.seed)
    random.seed(args.seed)
    os.environ["PYTHONHASHSEED"] = str(args.seed)

    # --- Resolve inputs --------------------------------------------------
    networks = {
        "ideker": args.network_ideker_file,
        "interactome": args.network_interactome_file,
        "cancersub": args.network_cancersub_file,
    }
    network_filepath = os.path.join(net_dir, networks[args.network])
    sm_data_filepath = resolve(args.sm_file, data_dir)
    rna_data_filepath = resolve(args.rna_file, data_dir)
    surv_file = None if str(args.surv_file).lower() == "none" \
        else resolve(args.surv_file, data_dir)
    clinical_file = None if str(args.clinical_file).lower() == "none" \
        else resolve(args.clinical_file, data_dir)

    net_short = {"ideker": "Ideker", "interactome": "HumIntV2",
                 "cancersub": "CancerSub"}[args.network]

    # --- Gene set: external file or built-in loader ----------------------
    BUILTIN_GENE_SETS = ["GRN_500", "GRN_1000", "STIM", "GRN_CLINIC",
                         "HVG_500", "HVG_1000"]
    gene_set_file = None
    if args.gene_mode != "filter":
        # No feature selection -> --gene-set is only a naming tag.
        if args.gene_set_file:
            print(f"[gene-set] --gene-mode={args.gene_mode} -> the gene list "
                  f"is IGNORED ({args.gene_set_file}).")
    elif args.gene_set_file:
        gene_set_file = resolve(args.gene_set_file, data_dir)
        if not os.path.exists(gene_set_file):
            sys.exit(f"ERROR: --gene-set-file not found: {gene_set_file}")
    elif args.gene_set not in BUILTIN_GENE_SETS:
        sys.exit(f"ERROR: --gene-set '{args.gene_set}' is not a built-in set "
                 f"({', '.join(BUILTIN_GENE_SETS)}). Supply the list itself "
                 f"with --gene-set-file, or pick a built-in name.")

    print("=" * 66)
    print(f"sbiNBS SPECTRAL | BETA={args.beta} K={args.clusters} "
          f"ALPHA={args.alpha} NITER={args.n_iter} SEED={args.seed}")
    print(f"network: {args.network} ({args.network_mode}) -> {network_filepath}")
    print(f"gene mode: {args.gene_mode}")
    print(f"gene set (feature selection): {args.gene_set}"
          + (f" <- {gene_set_file}" if gene_set_file else " (built-in list)"))
    print("nbs repo:   ", nbs_repo)
    print("ref dir:    ", ref_dir)
    print("data dir:   ", data_dir)
    print("results dir:", results_dir)
    print("python:     ", sys.executable)
    print("=" * 66)

    # --- Load data -------------------------------------------------------
    sm_mat = dit.load_binary_mutation_data(
        sm_data_filepath, filetype="matrix", delimiter=",")
    network = dit.load_network_file(network_filepath)

    # Uppercase/strip gene symbols so matrix and network agree (notebook step).
    import networkx as nx
    sm_mat.columns = sm_mat.columns.str.upper().str.strip()
    sm_mat.index = sm_mat.index.astype(str).str.strip()
    network = nx.relabel_nodes(network, lambda n: str(n).upper().strip())

    print("mutations shape", sm_mat.shape)
    print(f"network {args.network} | nodes: {network.number_of_nodes()} "
          f"edges: {network.number_of_edges()}")

    # --- Feature selection: load GRN (or STIM/HVG) gene list ------------
    # Loaded BEFORE the RNA matrix: its gene symbols (plus the mutation genes)
    # are the vocabulary used to auto-detect the RNA matrix orientation.
    if args.gene_mode != "filter":
        gene_filter_list = []          # filled after RNA load (all_rna) or unused
        print(f"[gene-set] --gene-mode={args.gene_mode}: no feature-selection "
              f"gene list is applied.")
    elif args.gene_set_file:
        gene_filter_list = load_gene_set_file(
            gene_set_file, gene_col=args.gene_col, label=args.gene_set)
    else:
        gene_filter_list = gsl.load_gene_set(Path(ref_dir), args.gene_set)

    # --- RNA matrix (.csv or .rds), returned as PATIENTS x GENES ---------
    rna_mat = load_rna_matrix(
        rna_data_filepath, cache_dir=data_dir, orient=args.rna_orient,
        gene_vocab=list(sm_mat.columns) + list(gene_filter_list),
        id_map=resolve(args.rna_id_map, data_dir) if args.rna_id_map else None,
        id_map_from=args.id_map_from, id_map_to=args.id_map_to)
    rna_mat.columns = rna_mat.columns.str.upper().str.strip()
    print("rna shape", rna_mat.shape)

    if args.gene_mode == "all_rna":
        # "No feature selection": every RNA gene is kept. pad_zero needs an
        # explicit list, so the list IS the full RNA gene space.
        gene_filter_list = list(rna_mat.columns)
        print(f"[gene-set] all_rna -> gene space = {len(gene_filter_list)} RNA "
              f"genes (union with the mutation panel downstream)")
    elif args.gene_mode == "top_var":
        # Unsupervised feature selection: the most variable genes of THIS
        # matrix (variance of log-expression, all samples in --rna-file).
        vars_ = rna_mat.var(axis=0, numeric_only=True)
        vars_ = vars_[vars_ > 0].sort_values(ascending=False)
        n_keep = min(args.n_top_var, len(vars_))
        gene_filter_list = list(vars_.index[:n_keep])
        print(f"[gene-set] top_var -> {n_keep} most variable genes of "
              f"{rna_mat.shape[1]} ({int((vars_ <= 0).sum())} zero-variance "
              f"genes excluded); variance range kept: "
              f"{vars_.iloc[n_keep-1]:.4g} .. {vars_.iloc[0]:.4g}")
        print(f"[gene-set] top 10: {gene_filter_list[:10]}")

    # Fail fast on patient-ID mismatch instead of 84 broken sweep runs.
    common_pat = sm_mat.index.intersection(rna_mat.index)
    print(f"patients: mutation={len(sm_mat.index)} rna={len(rna_mat.index)} "
          f"shared={len(common_pat)}")
    if len(common_pat) == 0:
        sys.exit(
            "ERROR: no patient IDs shared between the mutation matrix and the "
            "RNA matrix -- the ID formats differ.\n"
            f"  mutation IDs: {list(sm_mat.index[:5])}\n"
            f"  RNA IDs:      {list(rna_mat.index[:5])}\n"
            "Harmonise the IDs (or check --rna-orient) before sweeping.")

    # --- Combine mutation + RNA (uses BETA), restrict to gene list ------
    # 'strict' intersects RNA with the mutation panel and forbids a gene list;
    # 'filter' and 'all_rna' both go through pad_zero (they differ only in how
    # big the gene list is: the GRN set vs every RNA gene).
    comb_mat = dit.calc_combined_matrix(
        sm_mat=sm_mat, rna_mat=rna_mat, beta=args.beta, replace_nan=False,
        verbose=True,
        gene_mode="strict" if args.gene_mode == "strict" else "pad_zero",
        patient_mode="intersect",
        gene_filter_list=None if args.gene_mode == "strict"
        else gene_filter_list)

    # --- Align matrix with network --------------------------------------
    comb_mat, net = na.align_with_network(comb_mat, network, args.network_mode)
    print("combined matrix shape after alignment:", comb_mat.shape)

    # --- Network propagation (uses ALPHA) -------------------------------
    propagated = prop.network_propagation(
        network=net, binary_matrix=comb_mat, alpha=args.alpha, verbose=True)
    propagated = propagated[list(net.nodes)]
    propagated = propagated.fillna(0).replace([np.inf, -np.inf], 0)

    # --- Patient Similarity Network (cosine) ----------------------------
    psn = cosine_similarity(propagated)
    patient_ids = list(propagated.index)
    psn_df = pd.DataFrame(psn, index=patient_ids, columns=patient_ids)
    # Spectral clustering with affinity='precomputed' needs non-negative
    # similarities. Propagated profiles are non-negative so cosine should be
    # >= 0, but clip tiny negatives from float error instead of crashing.
    if psn.min() < 0:
        print(f"PSN min < 0 ({psn.min():.3g}) -> clipping negatives to 0.")
        psn_df = psn_df.clip(lower=0)

    # --- Output directory & job name ------------------------------------
    today_str = datetime.now().strftime("%d%b")
    tag = f"{net_short}_{args.network_mode}_{args.gene_set}"
    # Keep no-feature-selection runs in their own folders / summary rows even
    # if --gene-set was left at its default.
    mode_sfx = {"all_rna": "allRNA", "strict": "strictMut",
                "top_var": f"top{args.n_top_var}var"}.get(args.gene_mode)
    if mode_sfx and mode_sfx.lower() not in args.gene_set.lower():
        tag = f"{net_short}_{args.network_mode}_{mode_sfx}"
    outdir = os.path.join(
        results_dir,
        f"sbiNBS_{tag}_BETA_{args.beta:.2f}_CL_{args.clusters}_{today_str}"
    ) + os.sep
    os.makedirs(outdir, exist_ok=True)
    job_name = f"iCCA-sbiNBS_{tag}_BETA_{args.beta:.2f}_CL_{args.clusters}"
    save_args = {"outdir": outdir, "job_name": job_name}
    print("Outputs ->", outdir)

    propagated.to_csv(outdir + job_name + "_prop_profiles.csv")
    psn_df.to_csv(outdir + job_name + "_PSN.csv")

    # --- Consensus SPECTRAL clustering ----------------------------------
    clusters_arr, coassoc, pac_val, stability = sbiNBS_utils.run_consensus(
        psn_df, patient_ids, args.clusters,
        args.subsample_prop, args.n_iter, args.seed)

    cluster_assign = pd.Series(clusters_arr, index=patient_ids, name="cluster")
    print("Cluster sizes:", dict(cluster_assign.value_counts().sort_index()))

    # Save assignments / coassoc / stability (same names as the notebook).
    pd.DataFrame({"PatientID": patient_ids, "Cluster": clusters_arr}).to_csv(
        outdir + job_name + "_cluster_assignments.csv", index=False)
    pd.DataFrame(coassoc, index=patient_ids, columns=patient_ids).to_csv(
        outdir + job_name + "_coassoc.csv")
    pd.DataFrame({"PatientID": patient_ids, "Cluster": clusters_arr,
                  "Stability": stability}).to_csv(
        outdir + job_name + "_stability.csv", index=False)

    # Stability histogram.
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(stability, bins=20, edgecolor="black")
    ax.set_title(f"Per-patient stability -- {job_name}")
    ax.set_xlabel("stability"); ax.set_ylabel("patients")
    fig.tight_layout()
    fig.savefig(outdir + job_name + "_stability_hist.png", dpi=120)
    plt.close(fig)

    print(f"PAC (instability) = {pac_val:.3f} | mean stability = "
          f"{float(np.mean(stability)):.3f}")

    # --- Kaplan-Meier survival by cluster (+ multivariate log-rank) -----
    # The sbiNBS KM plotter hard-codes 'overall_survival' + 'vital_status' and
    # casts the survival frame to int, so build a numeric survival-only CSV.
    lr_p = None
    if surv_file:
        try:
            raw = pd.read_csv(surv_file, sep=",", index_col=0, low_memory=False)
            if args.os_time_col != "auto":
                time_col = args.os_time_col
            else:
                time_col = next((c for c in ["overall_survival", "OS (days)",
                                             "OS_days", "OS_DAYS", "OS_MONTHS"]
                                 if c in raw.columns), None)
            if args.os_event_col != "auto":
                event_col = args.os_event_col
            else:
                event_col = next((c for c in ["vital_status", "OS_STATUS",
                                              "OS_EVENT", "DECEASED"]
                                  if c in raw.columns), None)

            if time_col is None or event_col is None:
                print(f"KM SKIPPED: could not resolve survival columns "
                      f"(time={time_col}, event={event_col}). "
                      f"Set --os-time-col / --os-event-col. "
                      f"Available: {list(raw.columns)}")
            else:
                if args.os_time_unit == "months":
                    to_days = 30.4375
                elif args.os_time_unit == "days":
                    to_days = 1.0
                else:
                    to_days = 30.4375 if "month" in time_col.lower() else 1.0

                t = pd.to_numeric(raw[time_col], errors="coerce") * to_days
                e = pd.to_numeric(raw[event_col], errors="coerce")
                surv_only = pd.DataFrame(
                    {"overall_survival": t, "vital_status": e}).dropna()
                surv_only["vital_status"] = surv_only["vital_status"].astype(int)
                surv_only.index = surv_only.index.astype(str)

                km_surv_path = outdir + job_name + "_survival_only.csv"
                surv_only.to_csv(km_surv_path)
                print(f"KM survival: time='{time_col}' (x{to_days:g} -> days), "
                      f"event='{event_col}', {len(surv_only)} patients with "
                      f"complete survival data.")

                # Restrict cluster assignments to patients present in survival
                # (cluster_KMplot does surv.loc[cluster_patients] -> KeyError
                # otherwise).
                ca_str = cluster_assign.copy()
                ca_str.index = ca_str.index.astype(str)
                km_assign = ca_str.reindex(
                    ca_str.index.intersection(surv_only.index)).dropna()
                km_assign = km_assign.astype(int)
                km_assign.name = "cluster"
                n_missing = len(cluster_assign) - len(km_assign)
                if n_missing > 0:
                    print(f"  ({n_missing} clustered patients lack survival "
                          f"data -> excluded from KM; {len(km_assign)} kept)")

                km_ret = plot.cluster_KMplot(
                    km_assign, km_surv_path, delimiter=",", lr_test=True,
                    **save_args)
                print("Saved KM plot ->", outdir + job_name + "_KM_plot.png")
                # sbiNBS cluster_KMplot returns the multivariate log-rank p
                # (a single value) when lr_test=True.
                if km_ret is not None:
                    lr_p = float(km_ret)
                    lr_path = outdir + job_name + "_logrank.csv"
                    pd.DataFrame([{
                        "logrank_p": lr_p,
                        "n_groups": int(km_assign.nunique()),
                        "n_patients": len(km_assign),
                    }]).to_csv(lr_path, index=False)
                    print(f"Multivariate log-rank: p={lr_p:.4g} -> {lr_path}")
        except Exception as e:
            print(f"KM SKIPPED due to error: {type(e).__name__}: {e}")
    else:
        print("No survival file supplied -> KM plot skipped.")

    # --- Cluster vs clinical-parameter association table ----------------
    if clinical_file:
        print("\n--- Cluster vs clinical associations ---")
        clinical_association_table(
            cluster_assign, clinical_file, save_args, delimiter=",")
    else:
        print("No clinical file supplied -> association table skipped.")

    # --- IDH1 separation text + Fisher p --------------------------------
    if clinical_file:
        idh1_text, idh1_n, idh1_nclust = idh1_separation_text(
            cluster_assign, clinical_file, resp_col=args.idh1_col, delimiter=",")
        idh1_test, idh1_p = read_idh1_fisher_p(
            outdir, job_name, resp_col=args.idh1_col)
    else:
        idh1_text, idh1_n, idh1_nclust, idh1_test, idh1_p = \
            "(no clinical file)", 0, 0, None, None

    # --- Metrics json (notebook parity) ---------------------------------
    metrics = {
        "model": job_name, "network": args.network,
        "network_mode": args.network_mode, "gene_set": args.gene_set,
        "gene_mode": args.gene_mode, "n_top_var": args.n_top_var,
        "gene_set_file": gene_set_file, "n_genes_filter": len(gene_filter_list),
        "beta": args.beta, "k": args.clusters, "alpha": args.alpha,
        "seed": args.seed, "pac": float(pac_val),
        "stability_mean": float(np.mean(stability)),
        "logrank_p": lr_p, "idh1_separation": idh1_text,
    }
    with open(outdir + job_name + "_metrics.json", "w") as f:
        json.dump(metrics, f, indent=2)

    # --- Append this model's row to the cumulative summary table --------
    summary_fp = os.path.join(results_dir, "sbinbs_summary_table.csv")
    append_model_summary(summary_fp, dict(
        model=job_name,
        network=tag,
        k=args.clusters,
        beta=args.beta,
        logrank_p=lr_p,
        pac=pac_val,
        idh1_separation=idh1_text,
        idh1_n=idh1_n,
        idh1_n_clusters=idh1_nclust,
        idh1_test=idh1_test,
        idh1_fisher_p=idh1_p,
    ))
    lr_str = f"{lr_p:.4g}" if lr_p is not None else "NA"
    print(f"\nSummary row -> {summary_fp}")
    print(f"  model={job_name}")
    print(f"  k={args.clusters}  beta={args.beta}  "
          f"log-rank p={lr_str}  PAC={pac_val:.3f}")
    print(f"  IDH1: {idh1_text}")

    print("DONE:", job_name)


if __name__ == "__main__":
    main()
