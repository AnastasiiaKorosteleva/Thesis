import numpy as np
import pandas as pd
import networkx as nx
from datetime import datetime

from sklearn.cluster import SpectralClustering
from sklearn.metrics.pairwise import cosine_similarity
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import mode
import matplotlib.pyplot as plt


# ---------------------------------------------------
# Helper functions
# ---------------------------------------------------
# co_matrix is NxN co-association matrix
# - each value is how often two patients cluster together
def compute_pac(co_matrix, low=0.1, high=0.9):
    # extract upper triangle (excluding diagonal):
    # - to avoid double counting
    # - returns 1D vector of all unique patient–patient pairs
    vals = co_matrix[np.triu_indices_from(co_matrix, k=1)]

    # pairs that are sometimes together, sometimes not
    return np.mean((vals > low) & (vals < high))


def run_consensus(psn_df, patient_ids, K, subsample_prop, n_iter, random_state):

    n_patients = len(patient_ids)

    # matrix of size: [iterations × patients]
    # each cell is cluster label assigned in that iteration, or NA if patient was not sampled
    cluster_assignments = pd.DataFrame(np.nan, index=range(n_iter), columns=patient_ids)

    # === step 1: "Let’s ask many weak clusterings what they think" ===

    # subsampling and clustering loop
    for i in range(n_iter):
        subsample_size = int(subsample_prop * n_patients)
        # random subset of patients (no replacement)
        subsample_ids = np.random.choice(patient_ids, size=subsample_size, replace=False)

        # extract submatrix - keep only similarity between sampled patients
        sub_psn = psn_df.loc[subsample_ids, subsample_ids]

        # skip if too small - cannot cluster if fewer samples than clusters
        if len(subsample_ids) < K:
            continue
        
        
        # Spectral clustering: graph Laplacian, eigen decomposition, k-means in embedding space
        sc = SpectralClustering(
            n_clusters=K,
            affinity='precomputed', # psn_df is already similarity matrix
            random_state=random_state,
            assign_labels='kmeans'
        )
        labels = sc.fit_predict(sub_psn)
        # store cluster labels, for patients that were subsampled
        cluster_assignments.loc[i, subsample_ids] = labels + 1

        
    # === step 2: "Let’s summarize their agreement" ===

    # build co-association matrix - how often two patients cluster together

    # NOTE: Consensus matrix doesn't define clusters yet.
    # It defines a weighted graph of similarity
    # Consensus clustering stabilizes similarity, not labels.
    coassoc = np.zeros((n_patients, n_patients))
    # pairwise loop
    for i in range(n_patients - 1):
        for j in range(i + 1, n_patients):

            # cluster label of patient i across all runs
            ci = cluster_assignments.iloc[:, i]
            
            # cluster label of patient j across all runs
            cj = cluster_assignments.iloc[:, j]
            
            # keep only iterations where both present
            valid = ~ci.isna() & ~cj.isna()
            if valid.sum() > 0:
                # compute co-clustering frequency: times in same cluster​ / times both observed
                coassoc[i, j] = (ci[valid] == cj[valid]).mean()
                coassoc[j, i] = coassoc[i, j]

    # each patient perfectly matches itself
    np.fill_diagonal(coassoc, 1)

    
    # === step 3: Final clustering ===
    # "Now extract the most consistent grouping from that agreement (coassoc)"
    
    # Partition patients into K groups based on coassoc similarity
    # Consensus matrix often has block structure - Hierarchical clustering detects these blocks

    # convert similarity to distance
    dist = 1 - coassoc

    # hierarchical clustering
    Z = linkage(squareform(dist, checks=False), method="average")

    # cut into K clusters
    final_clusters = fcluster(Z, K, criterion="maxclust")

    # stability per patient
    # 1 - always assigned same cluster - very stable
    # 0.5 - incosistent clustering
    # low - noisy/ambiguous clustering 
    A = cluster_assignments.to_numpy()
    stability = [
        # for each patient (column)
        # find most frequent cluster label across iterations
        # divide by number of times patient was sampled
        (mode(A[:, col][~np.isnan(A[:, col])], keepdims=False).count /
         np.sum(~np.isnan(A[:, col]))) 

        if np.sum(~np.isnan(A[:, col])) > 0 else 0
        for col in range(A.shape[1])
    ]

    # PAC - proportion of ambiguous clustering: PAC=P(0.1<coassocij​<0.9)
    # PAC low - stable, high - unstable clustering
    return final_clusters, coassoc, compute_pac(coassoc), np.array(stability)
