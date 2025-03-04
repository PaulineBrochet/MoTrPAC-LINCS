# gcloud compute ssh pb-lincs --project=motrpac-portal-dev --zone=us-central1-f --command "rsync -avz /home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

import os
import pandas as pd

# Configuration file
configfile: "01.Environment/config.yaml"

# Include other rules
include: "04.Rules/Datasets_integrations.Smk"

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

# Function to get the correct GSE dataset for a given bulk data
def get_bulk_gse_map():
    return dict(zip(df_associations["Bulk_data"], df_associations["Origine_bulk"]))

# Function to determine the correct expression file path
def get_expression_path(wildcards):
    bulk_gse_map = get_bulk_gse_map()  # Get the mapping between bulk data and GSE datasets

    # If LINCS, use normal structure
    if wildcards.dataset == "LINCS":
        base_path = config['path']['data'][wildcards.dataset]['expression_data'].rstrip("/")
        txt_path = f"{base_path}/{wildcards.value}.txt"
        csv_path = f"{base_path}/{wildcards.value}.csv"

    # If bulk data, find its corresponding GSE dataset
    else:
        if wildcards.value not in bulk_gse_map:
            raise ValueError(f"Bulk data {wildcards.value} is not mapped to any GSE dataset in LINCS_GSE_associations.csv")

        gse_id = bulk_gse_map[wildcards.value]  # Get the GSE ID for this bulk data
        gse_path = config['path']['data']['Controls']['expression_data'][gse_id]
        txt_path = f"{gse_path}/{wildcards.value}.txt"
        csv_path = f"{gse_path}/{wildcards.value}.csv"

    # Return the valid path
    if os.path.exists(txt_path):
        return txt_path
    elif os.path.exists(csv_path):
        return csv_path
    else:
        raise FileNotFoundError(f"Neither {txt_path} nor {csv_path} found in {gse_path} (bulk data: {wildcards.value}, GSE: {gse_id})")

# Rule all: Defines final outputs
rule all:
    input:
        # LINCS datasets
        expand("02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt", value=get_lincs(None), dataset="LINCS"),
        
        # Bulk datasets mapped to their correct GSE dataset
        expand("02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt", value=get_bulk(None), dataset=[get_bulk_gse_map()[b] for b in get_bulk(None)])

        # # Comparisons between LINCS and Bulk Data
        # expand("02.Results/02.Comparisons/{comparison}_comparison.txt",
        #        comparison=get_comparisons(None))
