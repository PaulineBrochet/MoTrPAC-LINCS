# gcloud compute ssh pb-lincs --project=motrpac-portal-dev --zone=us-central1-f --command "rsync -avz /home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

# Configuration file
configfile: "01.Environment/config.yaml"

# Include other rules
include: "04.Rules/Datasets_integrations.Smk"

# Function to parse the analysis comparison file
import pandas as pd

def get_comparisons(wildcards):
    df = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")
    return df.apply(lambda row: f"{row.LINCS_cells}_{row.Bulk_data}", axis=1).tolist()

# Read unique LINCS cell lines
def get_lincs(wildcards):
    df = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")
    return df["LINCS_cells"].unique().tolist()

# Read unique bulk data
def get_bulk(wildcards):
    df = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")
    return df["Bulk_data"].unique().tolist()

# Get origins
def get_origins(wildcards):
    df = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")
    return df["Origine_bulk"].unique().tolist()

# Function to get available GSE datasets (for Controls)
def get_gse_datasets():
    return list(config['path']['data']['Controls']['expression_data'].keys())

# Rule all: Defines final outputs
rule all:
    input:
        # LINCS datasets (no subdataset needed)
        expand("02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt", value=get_lincs(None), dataset="LINCS"),
        expand("02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt", value=get_bulk(None), subdataset="Controls", dataset=get_gse_datasets())

