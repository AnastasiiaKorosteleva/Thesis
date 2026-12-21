###############################################
# ---------- Data Import Functions ---------- #
###############################################

import pandas as pd
import numpy as np
import networkx as nx
import time
import os
import random

# Load network from file as unweighted network
def load_network_file(network_file_path, delimiter='\t', degree_shuffle=False, label_shuffle=False, verbose=True):
    network = nx.read_edgelist(network_file_path, delimiter=delimiter, data=False)
    if verbose:
        print(f'Network File Loaded: {network_file_path}')
    if degree_shuffle:
        network = degree_shuffNet(network, verbose=verbose)
    if label_shuffle:
        network = label_shuffNet(network, verbose=verbose)
    return network

# Load binary mutation data
def load_binary_mutation_data(filename, filetype='list', delimiter='\t', verbose=True):
    if filetype == 'list':
        with open(filename) as f:
            lines = f.read().splitlines()
        binary_mat_data = [line.split(delimiter) for line in lines]
        binary_mat_index = pd.MultiIndex.from_tuples(binary_mat_data, names=['Tumor_Sample_Barcode', 'Gene_Name'])
        binary_mat = pd.DataFrame(1, index=binary_mat_index, columns=['Value'])['Value'].unstack().fillna(0)
    elif filetype == 'matrix':
        binary_mat = pd.read_csv(filename, delimiter=delimiter, index_col=0).astype(int)
    else:
        raise ValueError("'filetype' must be either 'matrix' or 'list'.")
    if verbose:
        print(f'Binary Mutation Matrix Loaded: {filename}')
    return binary_mat

# Load parameters for the pipeline
def load_params(params_file=None):
    default_params = {
        'verbose': True,
        'job_name': 'pyNBS',
        'outdir': './Results/',
        'mut_filetype': 'list',
        'mut_filedelim': '\t',
        'net_filedelim': '\t',
        'degree_preserved_shuffle': False,
        'node_label_shuffle': False,
        'pats_subsample_p': 0.8,
        'gene_subsample_p': 0.8,
        'min_muts': 10,
        'prop_data': True,
        'prop_alpha': 0.7,
        'prop_symmetric_norm': False,
        'save_kernel': False,
        'save_prop': False,
        'qnorm_data': True,
        'reg_net_gamma': 0.01,
        'k_nearest_neighbors': 11,
        'save_knn_glap': True,
        'netNMF_k': 4,
        'netNMF_lambda': 200,
        'netNMF_maxiter': 250,
        'netNMF_eps': 1e-15,
        'netNMF_err_tol': 1e-4,
        'netNMF_err_delta_tol': 1e-8,
        'save_H': False,
        'niter': 100,
        'hclust_linkage_method': 'average',
        'hclust_linkage_metric': 'euclidean',
        'save_cc_results': True,
        'save_cc_map': True,
        'plot_survival': False,
        'surv_file_delim': '\t',
        'surv_lr_test': True,
        'surv_tmax': -1,
        'save_KM_plot': False,
    }
    if params_file:
        params = pd.read_csv(params_file, header=None, comment='#', index_col=0, names=['value'])
        for key in params.index:
            if key in default_params:
                param_type = type(default_params[key])
                default_params[key] = param_type(params.loc[key, 'value']) if param_type != bool else (params.loc[key, 'value'] == 'True')
            else:
                default_params[key] = params.loc[key, 'value']
    if not os.path.exists(default_params['outdir']):
        os.makedirs(default_params['outdir'])
    return default_params

# Shuffle network while preserving node degrees
def degree_shuffNet(network, verbose=False):
    start_time = time.time()
    edge_count = len(network.edges)
    shuffled_network = network.copy()
    try:
        nx.double_edge_swap(shuffled_network, nswap=edge_count, max_tries=edge_count * 10)
    except nx.NetworkXError as e:
        if verbose:
            print(f"Edge swap error: {e}")
    if verbose:
        shared_edges = len(set(network.edges).intersection(shuffled_network.edges))
        print(f'Network shuffled in {time.time() - start_time:.2f}s. Edge similarity: {shared_edges / edge_count:.2%}')
    return shuffled_network

# Shuffle network by permuting node labels
def label_shuffNet(network, verbose=False):
    start_time = time.time()
    nodes = list(network.nodes)
    shuffled_nodes = nodes.copy()
    random.shuffle(shuffled_nodes)
    relabel_map = dict(zip(nodes, shuffled_nodes))
    shuffled_network = nx.relabel_nodes(network, relabel_map, copy=True)
    if verbose:
        shared_edges = len(set(network.edges).intersection(shuffled_network.edges))
        print(f'Node labels shuffled in {time.time() - start_time:.2f}s. Edge similarity: {shared_edges / len(network.edges):.2%}')
    return shuffled_network

# Filter weighted network by quantile
def filter_weighted_network(network_file_path, save_path, nodeA_col=0, nodeB_col=1, score_col=2, q=0.9, delimiter='\t', verbose=False):
    data = pd.read_csv(network_file_path, sep=delimiter, header=None, low_memory=False)
    quantile_score = data.iloc[:, score_col].quantile(q)
    if verbose:
        print(f'{q:.1%} quantile score: {quantile_score}')
    filtered_data = data[data.iloc[:, score_col] > quantile_score].iloc[:, [nodeA_col, nodeB_col, score_col]]
    filtered_data.columns = ['nodeA', 'nodeB', 'edgeScore']
    filtered_data.to_csv(save_path, sep='\t', index=False, header=False)
    if verbose:
        print(f'{len(filtered_data)}/{len(data)} edges retained')

# Process TCGA MAF file
def process_TCGA_MAF(maf_file, save_path, filetype='matrix', gene_naming='Symbol', verbose=False):
    start_time = time.time()
    maf_data = pd.read_csv(maf_file, sep='\t', low_memory=False)
    group_column = 'Entrez_Gene_Id' if gene_naming == 'Entrez' else 'Hugo_Symbol'
    mutation_data = maf_data.groupby(['Tumor_Sample_Barcode', group_column]).size().unstack(fill_value=0).astype(int)
    mutation_data.index = mutation_data.index.str[:12]
    unique_ids = mutation_data.index[mutation_data.index.duplicated(keep=False) == False]
    mutation_data = mutation_data.loc[unique_ids]
    if filetype == 'list':
        mutation_list = mutation_data.stack().reset_index()
        mutation_list.columns = ['Patient_ID', 'Gene', 'Value']
        mutation_list = mutation_list[mutation_list['Value'] > 0]
        mutation_list.to_csv(save_path, sep='\t', index=False, header=False)
    else:
        mutation_data.to_csv(save_path)
    if verbose:
        print(f'MAF processed in {time.time() - start_time:.2f}s.')

# the purpose of this function is supposed to combine somatic mutation data with RNA seq data (gene expression quantification).
# it models the function S(t) = (beta)(P(t)) + (1-beta)(Q(t)) where it mixes somatic and RNA data
#   			where S(t) is the new vector, P(t) is somatic mutation vector, Q(t) is the RNA-seq vector, lambda is 
# 				the tuning parameter set by the user
# sm_mat = a binary matrix loaded from the other data import function (load_binary_mutation_data()) 
# 		   rows are observations (patients) and columns are genes (features)
# rna_mat = a matrix that uses TPM_unstranded data from the gene expression quantification - see R notebook (data.process)
# 			notice that this matrix has not normalized the TPM data - this function does that 
# 			for further details on cleaning and assembling this data. Rows are observations (patients) and columns are genes (features). 
# beta = a tuning parameter - usually it is better to set lambda closer to 1 so Q(t) is not too large 
# gene_mode : str
#        "strict"   : use intersection of mutation and RNA genes (original multiNBS)
#        "pad_zero" : use gene_list + mutation genes, pad missing values with 0
# gene_filter_list : list or None
#        Required for "pad_zero" mode. Defines curated RNA gene space.
def calc_combined_matrix(
    sm_mat,
    rna_mat,
    beta=0.8,
    replace_nan=False,
    gene_mode="pad_zero",          # "strict" or "pad_zero"
    patient_mode="intersect",      # only supported option
    gene_filter_list=None,
    verbose=True,
    **save_args
):
    starttime = time.time()

    beta = float(beta)

    # --- validate params -------------------
    if not (0.0 <= beta <= 1.0):
        raise ValueError("Beta must be between 0 and 1")

    if gene_mode not in ["strict", "pad_zero"]:
        raise ValueError("gene_mode must be 'strict' or 'pad_zero'")

    if patient_mode != "intersect":
        raise ValueError("Only patient_mode='intersect' is supported")
 
    # --- handle NA -------------------------
    if replace_nan:
        sm_mat = sm_mat.fillna(0)
        rna_mat = rna_mat.fillna(0)
        if verbose:
            print("NA values replaced with 0")
    else:
        if sm_mat.isnull().values.any():
            raise ValueError('sm_mat contains NA')
        if rna_mat.isnull().values.any():
            raise ValueError('rna_mat contains NA')

    # check for duplicates    
    if sm_mat.columns.duplicated().any():
        raise ValueError("Duplicate gene names in mutation matrix")

    if rna_mat.columns.duplicated().any():
        raise ValueError("Duplicate gene names in RNA matrix")


    # print that matrix combining is starting
    if verbose:
        print('Performing matrix combining with beta:', beta)

    # --- fix RNA indexing (safe version of original logic)
    if isinstance(rna_mat.index, pd.RangeIndex):
        if verbose:
            print("RNA index is RangeIndex, using first column as patient ID")
        pat_id = rna_mat.iloc[:, 0]

        if pat_id.isnull().any():
            raise ValueError("Patient ID column contains NA values")

        if pat_id.duplicated().any():
            raise ValueError("Patient ID column contains duplicates")
    
        rna_mat.index = pat_id
        rna_mat = rna_mat.iloc[:, 1:] # remove patient-ID column
    else:
        # some index already exists. We want it to be Patient ID, but there is no guarantee
        if verbose:
            print("RNA index is already present")

        # print index to see if the format is the same
        # print("First 5 RNA patient IDs:", list(rna_mat.index[:5]))
        # print("First 5 mutation patient IDs:", list(sm_mat.index[:5]))

        if rna_mat.index.duplicated().any():
            raise ValueError("RNA index contains duplicates")

        if rna_mat.index.isnull().any():
            raise ValueError("RNA index contains NA values")

    # --- align patients ------------
    common_patients = sm_mat.index.intersection(rna_mat.index)

    if verbose:
        print(f"Patients in mutation: {len(sm_mat.index)}")
        print(f"Patients in RNA: {len(rna_mat.index)}")

    sm_mat = sm_mat.loc[common_patients]
    rna_mat = rna_mat.loc[common_patients]

    if verbose:
        print(f"Patients retained: {len(common_patients)}")

    # sets of genes in mutation matrix and RNA matrix
    rna_cols = set(rna_mat.columns)
    sm_cols = set(sm_mat.columns)

    # --- define gene list --------
    if gene_mode == "strict": # intersect gene lists
        if gene_filter_list is not None:
            raise ValueError(f"Not supported mode: strict intersection and non-empty gene filter.")
        else:
            # genes that are present in both muttaions and RNA
            # corresponds to the original multiNBS logic and how we got our baseline clusters assignments
            genes = sm_cols.intersection(rna_cols)

    elif gene_mode == "pad_zero": # add mutations or RNA with 0 values
        if gene_filter_list is None:
            raise ValueError(f"Not supported mode: gene space may be too large. Provide gene_list or use strict intersection mode.")
        else:
            # standardize gene filter before matching
            gene_filter_set = {
                str(gene).upper().strip()
                for gene in gene_filter_list
                if pd.notna(gene)
            }

            if verbose:
                print("Gene list to filter RNA by:", len(gene_filter_list))
            
            # restrict RNA to gene_list - intersection
            rna_genes_restricted = rna_cols.intersection(set(gene_filter_list))

            rna_genes_missing_from_filter = sorted(gene_filter_set - rna_cols)
            
            if verbose:
                print("RNA genes that matched the gene filter list:", len(rna_genes_restricted))

                print("RNA genes from filter NOT found in RNA:", len(rna_genes_missing_from_filter))
                print(rna_genes_missing_from_filter)

                mut_gene_filter_intersection = sm_cols.intersection(set(gene_filter_list))
                mut_gene_filter_intersection_len = len(mut_gene_filter_intersection)
                print("Mutation genes that matched the gene filter list:", mut_gene_filter_intersection_len)
                if (mut_gene_filter_intersection_len <=20):
                    print(mut_gene_filter_intersection)  

            # union with mutation genes
            genes = rna_genes_restricted.union(sm_cols)

    # final list of genes to be in the combined matrix
    genes = sorted(genes)
    genes_set = set(genes)

    if len(genes_set) == 0:
        raise ValueError("No genes available after applying gene_mode.")

    if verbose:
        print("Mutation genes (original):", len(sm_cols))
        print("RNA genes (original):", len(rna_cols))
        print("Final gene count:", len(genes_set))

        print("RNA genes used:", len(genes_set.intersection(rna_cols)))
        print("Mutation-only genes added (absent in RNA):", len(genes_set - rna_cols))
        print("RNA-only genes added (absent in mutations):", len(genes_set - sm_cols))

    # --- align mutation matrix by adding zero columns -----------
    sm_aligned = sm_mat.copy()

    missing_mut = genes_set - set(sm_aligned.columns)
    if missing_mut:
        if verbose:
            print(f"Adding {len(missing_mut)} genes to mutations.")
        zero_block = pd.DataFrame(0.0, index=sm_aligned.index, columns=list(missing_mut))
        sm_aligned = pd.concat([sm_aligned, zero_block], axis=1)

    # --- important to order -------
    sm_aligned = sm_aligned[genes]

    # --- align RNA matrix ----------
    rna_aligned = rna_mat.copy()

    missing_in_rna = genes_set - set(rna_aligned.columns)
    if missing_in_rna:
        if verbose:
            print(f"Adding {len(missing_in_rna)} genes to RNA.")
        zero_block = pd.DataFrame(0.0, index=rna_aligned.index, columns=list(missing_in_rna))
        rna_aligned = pd.concat([rna_aligned, zero_block], axis=1)

    # --- important to order -------
    rna_aligned = rna_aligned[genes]

    # confirm that genes in mutations and RNA were the same in the same order
    assert sm_aligned.columns.equals(rna_aligned.columns)

    # normalize by the columns(genes) of rna_mat to match sm_mat range of 0 and 1
    # using min max scaling which achieves our objective
    def min_max_normalize(col):
        col_range = col.max() - col.min()
        if col_range == 0:
            # If the range is zero (constant column), return 0 for all values
            return pd.Series(0.0, index=col.index)
        else:
            return (col - col.min()) / col_range

    rna_norm = rna_aligned.apply(min_max_normalize)

    # apply formula across matrices to combine the 2 matrices using beta parameter 
    combined_mat = beta * sm_aligned + (1-beta) * rna_norm

    # save results
    if 'outdir' in save_args:
        if 'job_name' in save_args:
            save_path = save_args['outdir']+str(save_args['job_name'])+'combined_mat.csv'
        else:
            save_path = save_args['outdir']+'combined_mat.csv'
        combined_mat.to_csv(save_path)
    else:
        pass

    if verbose:
        print('Combined Matrix Complete:', time.time()-starttime, 'seconds')
        print("Combined shape:", combined_mat.shape)

    # return final matrix
    return combined_mat