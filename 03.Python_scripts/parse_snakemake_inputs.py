import os
import pandas as pd

# Load LINCS to GSE associations
df_associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")

# Function to parse the analysis comparison file
def get_comparisons(wildcards):
    return df_associations.apply(lambda row: f"{row.LINCS_cells}_{row.Bulk_data}", axis=1).tolist()

# Function to get unique LINCS cell lines
def get_lincs(wildcards):
    return df_associations["LINCS_cells"].unique().tolist()

# Function to get unique bulk data
def get_bulk(wildcards):
    return df_associations["Bulk_data"].unique().tolist()

# Function to map bulk data (drugs) to their corresponding GSE dataset
def get_bulk_gse_map():
    df_unique = df_associations[["Bulk_data", "Origine_bulk"]].drop_duplicates()
    return dict(zip(df_unique["Bulk_data"], df_unique["Origine_bulk"]))



# Function to determine the correct expression file path (NOW REQUIRES `config`)
def get_expression_path(wildcards, config):
    bulk_gse_map = get_bulk_gse_map()

    # If LINCS dataset, follow default path
    if wildcards.gse_dataset == "LINCS":
        base_path = config['path']['data']['LINCS']['expression_data'].rstrip("/")
        txt_path = f"{base_path}/{wildcards.value}.txt"
        csv_path = f"{base_path}/{wildcards.value}.csv"

    # If controls dataset, find the correct GSE dataset
    else:
        if wildcards.value not in bulk_gse_map:
            raise ValueError(f"Bulk data {wildcards.value} is not mapped to any GSE dataset in LINCS_GSE_associations.csv")

        gse_id = bulk_gse_map[wildcards.value]
        gse_path = config['path']['data']['Controls']['expression_data'][gse_id]
        txt_path = f"{gse_path}/{wildcards.value}.txt"
        csv_path = f"{gse_path}/{wildcards.value}.csv"

    # Debugging output
    print(f"Looking for expression file: {txt_path} or {csv_path}")

    # Return valid path
    if os.path.exists(txt_path):
        return txt_path
    elif os.path.exists(csv_path):
        return csv_path
    else:
        raise FileNotFoundError(f"Neither {txt_path} nor {csv_path} found in {gse_path} (bulk data: {wildcards.value}, GSE: {gse_id})")
