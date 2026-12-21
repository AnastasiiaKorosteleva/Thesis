import networkx as nx

def align_with_network(comb_mat, network, network_mode = ""):

    if network_mode == "intersect":

        network_genes = set(network.nodes)
        matrix_genes = set(comb_mat.columns)

        # only keeping genes with data AND network
        common_genes = network_genes.intersection(matrix_genes)

        print("Genes in matrix:", len(matrix_genes))
        print("Genes in network:", len(network_genes))
        print("Overlap:", len(common_genes))

        if len(common_genes) == 0:
            raise ValueError("No overlap between combined matrix and network.")

        # subset
        comb_mat = comb_mat[list(common_genes)]
        net_sub = network.subgraph(common_genes).copy() # safe, won't modify original network object

        # remove isolated nodes
        isolated_nodes = list(nx.isolates(net_sub))
        if isolated_nodes:
            print(f"Removing {len(isolated_nodes)} isolated nodes")
            net_sub.remove_nodes_from(isolated_nodes)
            comb_mat = comb_mat.drop(columns=isolated_nodes)

        print("Dropped from matrix (not in network):", len(matrix_genes - network_genes))
        print("Dropped from network (not in matrix):", len(network_genes - matrix_genes))
        print("Final matrix shape:", comb_mat.shape)
        print("Final network nodes:", net_sub.number_of_nodes())

        assert set(comb_mat.columns) == set(net_sub.nodes)

        # enforce reproducible ordering
        ordered_genes = list(net_sub.nodes)
        comb_mat = comb_mat[ordered_genes]

        return comb_mat, net_sub
    
    elif network_mode == "full":
        print("Current matrix shape:", comb_mat.shape)
        print("Current network nodes:", network.number_of_nodes())
        print("Dynamic padding is implemented in downstream steps")
        return comb_mat, network
    
    # same as "full" as we already have a subnetwork and want to pad genes in the comb_matrix with 0
    elif network_mode.startswith("expand"): 
        print("Current matrix shape:", comb_mat.shape)
        print("Current network nodes:", network.number_of_nodes())
        print("Dynamic padding is implemented in downstream steps")
        return comb_mat, network
    
    else:
        raise ValueError(f"Network mode {network_mode} is not supported yet")