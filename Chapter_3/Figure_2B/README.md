# Figure 2B — Combined top-15 differentially mutated sub-networks

## Script
- `Sub_networks.R` — copied verbatim from the dev tree
  (`pyNBS_development/Combined/8915/best_models/Combined/sub_networks/Sub_networks.R`,
  the newer Sep-28 version; a slightly older copy also exists one level up).
  Produces the per-cluster top-15 sub-network panels and the combined figure.

## Inputs (CN1 absolute paths)
- `.../best_models/Combined/Ideker_lab_Network.txt`
- `.../best_models/Combined/Human_Interactome_GeneNames_v2.txt`
- SAM-table directory (set via `SAM_TABLE_DIR` near the bottom of the script)

## Output
- `Combined_top15_networks.png` (+ per-cluster `Cluster_<id>_top15_network.png`)
  → paper panel `Figure_2B_Combined_networks`.

## How to run
```bash
cd <this folder>
Rscript Sub_networks.R
```
Reads inputs from the live `pyNBS_development` tree (SAM tables kept at source) and writes the networks to `Stratification_paper_final/Figure_2B/`. This is the network/igraph generator for
Figure 2B — not a Cytoscape export.
