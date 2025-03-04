import pandas as pd
import os

# Load the associations file
df_associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",", dtype=str)

# Function to get unique LINCS cell lines
def get_lincs(wildcards):
    return df_associations["LINCS_cells"].unique().tolist()

# Function to get unique Bulk data mapped to their correct GSE dataset
def get_bulk_gse_mapping():
    return df_associations[["Bulk_data", "Origine_bulk"]].drop_duplicates().values.tolist()

# Function to get the correct GSE dataset for a given bulk data
def get_gse_for_bulk(wildcards):
    mapping = df_associations[df_associations["Bulk_data"] == wildcards.bulk]
    return mapping["Origine_bulk"].iloc[0]  # Get first match


def get_expression_path(wildcards, config):
    """
    Determines the correct file path for LINCS or Bulk dataset expressions.
    """
    if wildcards.gse == "LINCS":
        base_path = config['path']['data']['LINCS']['expression_data'].rstrip("/")
        file_path = f"{base_path}/{wildcards.bulk}.txt"  # Use `bulk` since LINCS is being assigned to `bulk`
    else:
        gse_path = config['path']['data']['Controls']['expression_data'][wildcards.gse]
        file_path = f"{gse_path}/{wildcards.bulk}.txt"

    # Ensure the file exists
    if os.path.exists(file_path):
        return file_path
    else:
        raise FileNotFoundError(f"File {file_path} not found!")
