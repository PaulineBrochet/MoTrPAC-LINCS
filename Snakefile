# gcloud compute ssh pb-lincs --project=motrpac-portal-dev --zone=us-central1-f --command "rsync -avz /home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

import os
import pandas as pd

# Configuration file
configfile: "01.Environment/config.yaml"

# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_lincs, get_bulk, get_bulk_gse_map, get_comparisons, get_expression_path

# Load LINCS to GSE associations
df_associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",")

# Include other rules
include: "04.Rules/Datasets_integrations.Smk"

# Rule all: Defines final outputs
rule all:
    input:
        # LINCS datasets
        expand("/home/rstudio/02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt", 
               value=get_lincs(None), dataset="LINCS"),
        
        # Bulk datasets: ensure each file is mapped to its correct GSE dataset
        expand("/home/rstudio/02.Results/01.Z_scores_matrix/{gse_dataset}_{value}_zscore.txt", 
               value=df_associations["Bulk_data"].tolist(),
               gse_dataset=[df_associations[df_associations["Bulk_data"] == b]["Origine_bulk"].values[0] for b in df_associations["Bulk_data"].tolist()])



        # # Comparisons between LINCS and Bulk Data
        # expand("02.Results/02.Comparisons/{comparison}_comparison.txt",
        #        comparison=get_comparisons(None))