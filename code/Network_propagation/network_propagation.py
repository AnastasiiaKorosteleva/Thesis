#!/usr/bin/env python3
# =============================================================================
# Network propagation + Patient Similarity Network (PSN)
# -----------------------------------------------------------------------------
# CLI port of network_PSN_Hannover.ipynb. Loads a binary mutation matrix and
# one or more molecular networks, runs pyNBS network propagation at the
# requested alpha value(s), and writes the propagated mutation matrix and the
# cosine-similarity patient similarity network (PSN) to a user-supplied output
# folder.
#
# The propagation logic, the Excel-mangled gene-name recode, and the CHECK 1/2/3
# diagnostics are preserved verbatim from the notebook.
#
# Usage
# -----
#   python network_propagation.py \
#       --binary-matrix /path/to/binary_matrix_lenient.csv \
#       --network Ideker_lab_Network=/path/to/Ideker_lab_Network.txt \
#       --alpha 0.5 \
#       --input-type Combined_HI \
#       --outfolder /path/to/output
#
# Multiple networks and alphas are supported by repeating the flags:
#   --network Ideker_lab_Network=/p/Ideker.txt --network HINT=/p/HINT.txt
#   --alpha 0.4 --alpha 0.5 --alpha 0.6
#
# A network given without an explicit NAME= label is named from its filename
# stem (e.g. /p/Ideker_lab_Network.txt -> "Ideker_lab_Network").
#
# Outputs (mirroring the notebook's substructure), under <outfolder>:
#   <outfolder>/<alpha_label>/<network_name>/
#       propagated_mutations_<date>_alpha_<alpha_label>_<input_type>_<network_name>.csv
#       mutation_PSN_<date>_alpha_<alpha_label>_<input_type>_<network_name>.csv
#
# Dependencies: pyNBS, networkx, scikit-learn, pandas
# =============================================================================

import os
import sys
import argparse
from datetime import datetime

import pandas as pd
import networkx as nx
from sklearn.metrics.pairwise import cosine_similarity

from pyNBS import data_import_tools as dit
from pyNBS import network_propagation as prop


# =========================
# Excel date-mangled gene name recode map
# =========================
GENE_RECODE = {
    "2-Mar": "MARCH2",
    "3-Mar": "MARCH3",
    "6-Mar": "MARCH6",
    "6-Sep": "SEPT6",
    "9-Mar": "MARCH9",
}


def parse_network_arg(value):
    """Parse a --network value of the form NAME=path or just path.

    Returns (name, path). When NAME= is omitted, the name is the filename stem.
    """
    if "=" in value:
        name, path = value.split("=", 1)
        name, path = name.strip(), path.strip()
        if not name:
            name = os.path.splitext(os.path.basename(path))[0]
        return name, path
    path = value.strip()
    name = os.path.splitext(os.path.basename(path))[0]
    return name, path


def build_parser():
    p = argparse.ArgumentParser(
        description="pyNBS network propagation + patient similarity network (PSN).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "--binary-matrix", required=True,
        help="Path to the binary mutation matrix CSV (patients x genes).",
    )
    p.add_argument(
        "--network", required=True, action="append", metavar="[NAME=]PATH",
        help="Network edge-list file. Repeat for multiple networks. "
             "Optional NAME= prefix labels the network (default: filename stem).",
    )
    p.add_argument(
        "--alpha", type=float, action="append", metavar="FLOAT",
        help="Propagation alpha. Repeat for several values. Default: 0.5.",
    )
    p.add_argument(
        "--input-type", default="Combined_HI",
        help="Label embedded in output filenames.",
    )
    p.add_argument(
        "--outfolder", required=True,
        help="Output folder (created at launch). Results are written to "
             "<outfolder>/<alpha_label>/<network_name>/.",
    )
    p.add_argument(
        "--delimiter", default=",",
        help="Delimiter for the binary mutation matrix.",
    )
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)

    alphas = args.alpha if args.alpha else [0.5]
    networks = [parse_network_arg(n) for n in args.network]
    input_type = args.input_type
    current_date = datetime.now().strftime("%Y%m%d")

    base_out = args.outfolder
    os.makedirs(base_out, exist_ok=True)

    # =========================
    # Load mutation matrix once
    # =========================
    print(f"Binary Mutation Matrix Loaded: {args.binary_matrix}")
    sm_mat = dit.load_binary_mutation_data(
        args.binary_matrix,
        filetype="matrix",
        delimiter=args.delimiter,
    )

    # Recode mangled gene names in mutation matrix columns
    sm_mat.columns = [GENE_RECODE.get(g, g) for g in sm_mat.columns]

    print(f"Original mutation matrix shape: {sm_mat.shape}")
    print(f"  Patients (rows): {sm_mat.shape[0]}")
    print(f"  Genes (cols):    {sm_mat.shape[1]}")
    original_patients = set(sm_mat.index)
    original_genes = set(sm_mat.columns)

    # =========================
    # Loop over networks and alpha values
    # =========================
    for network_name, network_filepath in networks:

        print("\n" + "=" * 80)
        print(f"Processing network: {network_name}")
        print(f"Network file: {network_filepath}")

        # Load network
        print(f"Network File Loaded: {network_filepath}")
        network = dit.load_network_file(network_filepath)

        # Clean network gene names (strip whitespace + recode Excel-mangled names)
        network = nx.relabel_nodes(
            network,
            {node: GENE_RECODE.get(node.strip(), node.strip()) for node in network.nodes()}
        )

        network_genes = set(network.nodes())

        # ------------------------------------------------------------------
        # CHECK 1 — gene overlap between mutation matrix and network
        # ------------------------------------------------------------------
        common_genes = original_genes & network_genes
        only_in_sm_mat = original_genes - network_genes
        only_in_network = network_genes - original_genes

        print(f"\n[CHECK 1] Gene overlap — {network_name}")
        print(f"  sm_mat genes:          {len(original_genes)}")
        print(f"  network genes:         {len(network_genes)}")
        print(f"  common genes:          {len(common_genes)}")
        print(f"  only in sm_mat:        {len(only_in_sm_mat)}")
        if only_in_sm_mat:
            print(f"    -> {sorted(only_in_sm_mat)}")
        print(f"  only in network:       {len(only_in_network)}")
        if only_in_network:
            sample = sorted(only_in_network)[:20]
            print(f"    -> first 20: {sample}")
            if len(only_in_network) > 20:
                print(f"    -> ... and {len(only_in_network) - 20} more")

        # Filter mutation matrix and network to common genes
        sm_mat_filtered = sm_mat[list(common_genes)]
        network_filtered = network.subgraph(common_genes).copy()

        # Remove isolated nodes
        isolated_nodes = [
            node for node, degree in dict(network_filtered.degree()).items()
            if degree == 0
        ]
        network_filtered.remove_nodes_from(isolated_nodes)

        # Update mutation matrix after removing isolated nodes
        final_genes = list(network_filtered.nodes())
        sm_mat_filtered = sm_mat_filtered[final_genes]

        # ------------------------------------------------------------------
        # CHECK 2 — post-filter counts
        # ------------------------------------------------------------------
        genes_lost_to_isolation = common_genes - set(final_genes)
        print(f"\n[CHECK 2] Post-filter counts — {network_name}")
        print(f"  Isolated nodes removed:  {len(isolated_nodes)}")
        if genes_lost_to_isolation:
            print(f"    -> removed genes: {sorted(genes_lost_to_isolation)}")
        print(f"  Final mutation matrix:   {sm_mat_filtered.shape}  "
              f"({sm_mat_filtered.shape[0]} patients × {sm_mat_filtered.shape[1]} genes)")
        print(f"  Final network:           "
              f"{network_filtered.number_of_nodes()} nodes, "
              f"{network_filtered.number_of_edges()} edges")

        if network_filtered.number_of_nodes() == 0:
            print(f"  Skipping {network_name}: no nodes left after filtering.")
            continue

        for alpha in alphas:

            print("\n" + "-" * 80)
            print(f"Running network propagation: network={network_name}, alpha={alpha}")

            alpha_label = str(alpha).replace(".", "_")

            outdir = os.path.join(base_out, alpha_label, network_name)
            os.makedirs(outdir, exist_ok=True)

            # Run network propagation
            propagated_mutations = prop.network_propagation(
                network=network_filtered,
                binary_matrix=sm_mat_filtered,
                alpha=alpha,
                verbose=True
            )

            # Ensure output is DataFrame
            if not isinstance(propagated_mutations, pd.DataFrame):
                propagated_mutations = pd.DataFrame(
                    propagated_mutations,
                    index=sm_mat_filtered.index,
                    columns=sm_mat_filtered.columns
                )

            print(f"Propagated mutation matrix shape: {propagated_mutations.shape}")

            # Save propagated mutations
            propagated_output_path = os.path.join(
                outdir,
                f"propagated_mutations_{current_date}_alpha_{alpha_label}_{input_type}_{network_name}.csv"
            )
            propagated_mutations.to_csv(propagated_output_path, index=True)
            print(f"Saved propagated mutations to:\n  {propagated_output_path}")

            # Compute PSN
            patient_similarity_matrix = cosine_similarity(propagated_mutations)
            patient_ids = propagated_mutations.index

            psn_df = pd.DataFrame(
                patient_similarity_matrix,
                index=patient_ids,
                columns=patient_ids
            )

            # ------------------------------------------------------------------
            # CHECK 3 — patient counts in vs. out of PSN
            # ------------------------------------------------------------------
            psn_patients = set(psn_df.index)
            missing_patients = original_patients - psn_patients
            extra_patients = psn_patients - original_patients

            print(f"\n[CHECK 3] Patient counts — alpha={alpha}")
            print(f"  Patients in original sm_mat: {len(original_patients)}")
            print(f"  Patients in PSN:             {len(psn_patients)}")
            print(f"  Missing from PSN:            {len(missing_patients)}")
            if missing_patients:
                print(f"    -> missing IDs: {sorted(missing_patients)}")
            if extra_patients:
                print(f"  WARNING — extra patients in PSN not in sm_mat: {sorted(extra_patients)}")

            # Save PSN
            psn_output_path = os.path.join(
                outdir,
                f"mutation_PSN_{current_date}_alpha_{alpha_label}_{input_type}_{network_name}.csv"
            )
            psn_df.to_csv(psn_output_path, index=True)
            print(f"Saved mutation-based PSN to:\n  {psn_output_path}")

    print("\nAll network propagation runs finished.")


if __name__ == "__main__":
    main()
