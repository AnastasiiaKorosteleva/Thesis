import pandas as pd

# Load gene set that acts as filter of RNA genes to keep in the analysis

def load_gene_set(folder_path, gene_set_name):
    
    if gene_set_name == "GRN_500":
        df = pd.read_excel(folder_path / "GRN_genes.xlsx")
        genes = df["top500_genes_1_5_6_7_8_14_25_29"].dropna().tolist()
    
    elif gene_set_name == "GRN_1000":
        df = pd.read_excel(folder_path / "GRN_genes.xlsx")
        genes = df["top1000_genes_1_5_6_7_8_14_25_29"].dropna().tolist()
    
    elif gene_set_name == "STIM":
        df = pd.read_excel(folder_path / "NIHMS1911147-supplement-Supplemental_tables.xlsx",
                           sheet_name="Suppl. Table S5",
                           header = 1)
        genes = df["Gene ID"].dropna().tolist()
 
    elif gene_set_name == "GRN_CLINIC":
        df = pd.read_excel(folder_path / "GRN_clinical_june17.xlsx")
        genes = df["Gene"].dropna().tolist()

    elif gene_set_name == "HVG_500":
        df = pd.read_csv(folder_path / "HVG" / "HVG_20pc_500.csv")
        genes = df["Gene"].dropna().tolist()

    elif gene_set_name == "HVG_1000":
        df = pd.read_csv(folder_path / "HVG" / "HVG_20pc_1000.csv")
        genes = df["Gene"].dropna().tolist()

    else:
        raise ValueError(f"Unknown gene set: {gene_set_name}")
    
    genes = [str(g).upper().strip() for g in genes] # up and remove whitespaces
    genes = list(dict.fromkeys(genes))  # remove duplicates, preserve order

    print(f"Number of genes in the {gene_set_name} restricted list: {len(genes)}")
    print("First 10:\n", genes[:10])
    
    return genes