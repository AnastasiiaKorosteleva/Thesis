# Network propagation + Patient Similarity Network (PSN)

`network_propagation.py` — command-line port of `network_PSN_Hannover.ipynb`.

Loads a binary mutation matrix and one or more molecular networks, runs pyNBS
network propagation at the requested alpha value(s), and writes the propagated
mutation matrix and the cosine-similarity patient similarity network (PSN) to a
user-supplied output folder given at launch.

The propagation logic, the Excel-mangled gene-name recode (`GENE_RECODE`), and
the CHECK 1/2/3 diagnostics are preserved verbatim from the notebook.

## Usage

```bash
python network_propagation.py \
    --binary-matrix /path/to/binary_matrix_lenient.csv \
    --network Ideker_lab_Network=/path/to/Ideker_lab_Network.txt \
    --alpha 0.5 \
    --input-type Combined_HI \
    --outfolder /path/to/output
```

### Arguments

| Flag | Required | Default | Description |
|------|----------|---------|-------------|
| `--binary-matrix` | yes | — | Binary mutation matrix CSV (patients × genes). |
| `--network` | yes | — | Network edge-list file, as `NAME=PATH` or just `PATH`. **Repeatable** for multiple networks. Without `NAME=`, the label is the filename stem. |
| `--alpha` | no | `0.5` | Propagation alpha. **Repeatable** for several values. |
| `--input-type` | no | `Combined_HI` | Label embedded in output filenames. |
| `--outfolder` | yes | — | Output folder, created at launch. |
| `--delimiter` | no | `,` | Delimiter for the mutation matrix. |

### Multiple networks / alphas

```bash
python network_propagation.py \
    --binary-matrix binary_matrix_lenient.csv \
    --network Ideker_lab_Network=Ideker_lab_Network.txt \
    --network HINT=HomoSapiens_lcb_hq_HINT.txt \
    --alpha 0.4 --alpha 0.5 --alpha 0.6 \
    --outfolder ./out
```

## Outputs

Written under `<outfolder>`, mirroring the notebook's substructure:

```
<outfolder>/<alpha_label>/<network_name>/
    propagated_mutations_<date>_alpha_<alpha_label>_<input_type>_<network_name>.csv
    mutation_PSN_<date>_alpha_<alpha_label>_<input_type>_<network_name>.csv
```

where `<alpha_label>` is the alpha with the dot replaced by an underscore
(e.g. `0.5` → `0_5`) and `<date>` is the run date (`YYYYMMDD`).

## Dependencies

- `pyNBS` (`data_import_tools`, `network_propagation`)
- `networkx`
- `scikit-learn` (`sklearn.metrics.pairwise.cosine_similarity`)
- `pandas`

## Notes

- This is the generator step that produces the `propagated_mutations_*.csv`
  files consumed downstream by the clustering and classifier scripts. The
  original notebook was hard-coded to a single local input/output path; this
  version takes them on the command line so the output folder is chosen at
  launch.
