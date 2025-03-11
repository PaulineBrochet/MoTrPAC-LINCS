import pandas as pd
import os

# Load the associations file
df_associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",", dtype=str)

# Function to get unique LINCS cell lines
def get_lincs():
    return df_associations["LINCS_cells"].unique().tolist()

# Function to get unique Bulk data mapped to their correct GSE dataset
def get_bulk_gse_mapping():
    return df_associations[["Bulk_data", "Origine_bulk"]].drop_duplicates().values.tolist()

# Function to get the correct GSE dataset for a given bulk data
def get_gse_for_bulk(wildcards):
    mapping = df_associations[df_associations["Bulk_data"] == wildcards.bulk]
    return mapping["Origine_bulk"].iloc[0]  # Get first match

# Function to get unique MoTrPAC tissues
def get_motrpac_tissues():
    # Ensure only valid MoTrPAC tissues are returned
    valid_motrpac_tissues = ["HYPOTH", "BAT", "CORTEX", "HIPPOC", "SMLINT", "LIVER", "HEART", "BLOOD", "SKMVL", "SKMGN", "SPLEEN", "WATSC", "LUNG", "TESTES", "VENACV", "ADRNL", "KIDNEY", "COLON", "OVARY"]  # Add real MoTrPAC tissues
    return [tissue for tissue in df_associations["Bulk_data"].unique().tolist() if tissue in valid_motrpac_tissues]

def get_expression_path(wildcards, config):
    """
    Determines the correct file path or dataset reference for LINCS, Bulk, or MoTrPAC dataset expressions.
    """
    if wildcards.gse == "MoTrPAC":
        return "dummy_placeholder.txt"  # Prevent Snakemake from expecting a real file
    
    if wildcards.gse == "LINCS":
        base_path = config['path']['data']['LINCS']['expression_data'].rstrip("/")
        txt_path = f"{base_path}/{wildcards.bulk}.txt"
        csv_path = f"{base_path}/{wildcards.bulk}.csv"

        # Check if either file exists
        if os.path.exists(csv_path):
            return csv_path  # Prefer CSV for LINCS
        elif os.path.exists(txt_path):
            return txt_path
        else:
            raise FileNotFoundError(f"Neither {csv_path} nor {txt_path} found for LINCS dataset {wildcards.bulk}")

    else:
        gse_path = config['path']['data']['Controls']['expression_data'][wildcards.gse]
        txt_path = f"{gse_path}/{wildcards.bulk}.txt"
        csv_path = f"{gse_path}/{wildcards.bulk}.csv"

        if os.path.exists(txt_path):
            return txt_path
        elif os.path.exists(csv_path):
            return csv_path
        else:
            raise FileNotFoundError(f"Neither {csv_path} nor {txt_path} found in {gse_path} for bulk dataset {wildcards.bulk}")

def get_pairwise_comparisons():
    """
    Returns a list of tuples (LINCS_cells, Bulk_data) for pairwise correlation analysis.
    """
    return df_associations[["LINCS_cells", "Bulk_data"]].drop_duplicates().values.tolist()

def get_zscore_path(wildcards):
    return f"/home/rstudio/02.Results/01.Rank_matrix/01.Z_scores_matrix/{wildcards.gse}_{wildcards.bulk}_zscore.txt"

def get_zscore_path_pvalue(wildcards):
    return f"/home/rstudio/02.Results/01.Rank_matrix/03.Padj_matrix/{wildcards.gse}_{wildcards.bulk}_zscore.txt"

def get_gsea_zscore_path(wildcards):
    """
    Returns the correct z-score file path based on whether the dataset is MoTrPAC, a GEO dataset, or LINCS.
    """
    if wildcards.gse == "LINCS":
        return f"/home/rstudio/02.Results/01.Rank_matrix/04.Pvalue_matrix_no_duplicates/LINCS_{wildcards.bulk}_zscore.txt"
    else:
        return f"/home/rstudio/02.Results/01.Rank_matrix/04.Pvalue_matrix_no_duplicates/{wildcards.gse}_{wildcards.bulk}_zscore.txt"

def get_expression_path_WGCNA(wildcards, config):
    """
    Determines the correct file path or dataset reference for LINCS, Bulk, or MoTrPAC dataset expressions.
    """
    if wildcards.gse == "MoTrPAC":
        return "/home/rstudio/00.Data/MoTrPAC_dummy_expression.txt"  # Create a valid placeholder
    
    if wildcards.gse == "LINCS":
        base_path = config['path']['data']['LINCS']['expression_data'].rstrip("/")
        txt_path = f"{base_path}/{wildcards.bulk}.txt"
        csv_path = f"{base_path}/{wildcards.bulk}.csv"

        if os.path.exists(csv_path):
            return csv_path  
        elif os.path.exists(txt_path):
            return txt_path
        else:
            raise FileNotFoundError(f"Neither {csv_path} nor {txt_path} found for LINCS dataset {wildcards.bulk}")

    else:
        gse_path = config['path']['data']['Controls']['expression_data'][wildcards.gse]
        txt_path = f"{gse_path}/{wildcards.bulk}.txt"
        csv_path = f"{gse_path}/{wildcards.bulk}.csv"

        if os.path.exists(txt_path):
            return txt_path
        elif os.path.exists(csv_path):
            return csv_path
        else:
            raise FileNotFoundError(f"Neither {csv_path} nor {txt_path} found in {gse_path} for bulk dataset {wildcards.bulk}")
