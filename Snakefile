# gcloud compute ssh pb-lincs --project=motrpac-portal-dev --zone=us-central1-f --command "rsync -avz /home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

import os
import pandas as pd

# Configuration file
configfile: "01.Environment/config.yaml"

# Import functions from external Python file
import sys
# sys.path.append("03.Python_scripts")
# from parse_snakemake_inputs import get_lincs, get_bulk_gse_mapping, get_gse_for_bulk, get_expression_path, get_motrpac_tissues, get_pairwise_comparisons

import pandas as pd

# Load the associations from CSV
associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",", dtype=str)

# Extract **unique** LINCS cells
lincs_wildcard = sorted(set(associations["LINCS_cells"]))

# Extract **unique** Bulk_data per Origine_bulk
bulk_wildcard_gse = sorted(set(associations.loc[associations["Origine_bulk"] == "GSE144219", "Bulk_data"]))
bulk_wildcard_motrpac = sorted(set(associations.loc[associations["Origine_bulk"] == "MoTrPAC", "Bulk_data"]))

# Extract **pairwise** lincs-bulk matches separately for GSE and MoTrPAC
pairwise_wildcard_gse = list(zip(
    associations.loc[associations["Origine_bulk"] == "GSE144219", "LINCS_cells"],
    associations.loc[associations["Origine_bulk"] == "GSE144219", "Bulk_data"]
))

pairwise_wildcard_motrpac = list(zip(
    associations.loc[associations["Origine_bulk"] == "MoTrPAC", "LINCS_cells"],
    associations.loc[associations["Origine_bulk"] == "MoTrPAC", "Bulk_data"]
))

# Include other rules
include: "04.Rules/Datasets_integrations.Smk"

# Rule all: Defines final outputs
rule all:
    input:
        # Step 1. Generate Z-score matrix
        ## LINCS
        expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/{lincs_raw}.csv", lincs_raw=lincs_wildcard),
        expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs_raw}.txt", lincs_raw=lincs_wildcard),
        ## Control bulks
        expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/GSE144219_{ctrl_raw}.csv", ctrl_raw = bulk_wildcard_gse),
        expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{ctrl_raw}.txt", ctrl_raw=bulk_wildcard_gse),
        ## MoTrPAC
        expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/MoTrPAC_{motrpac_raw}.csv", motrpac_raw = bulk_wildcard_motrpac),
        expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac_raw}.txt", motrpac_raw=bulk_wildcard_motrpac),

        # Step 2. Compute rank-based tests
        # GSE144219 pairwise associations (Ensure exact row-wise matching)
        [
            f"/home/rstudio/02.Results/02.Rank_tests/01.Hypergeometric_test_DE/LINCS_{l}_GSE144219_{b}.txt"
            for l, b in pairwise_wildcard_gse
        ],

        # MoTrPAC pairwise associations (Ensure exact row-wise matching)
        [
            f"/home/rstudio/02.Results/02.Rank_tests/01.Hypergeometric_test_DE/LINCS_{l}_MoTrPAC_{b}.txt"
            for l, b in pairwise_wildcard_motrpac
        ],

        # Step 3: Run GSEA!
        # Run for each datasets
        expand("/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt", lincs_raw=lincs_wildcard),
        expand("/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/GSE144219_{ctrl_raw}_gsea_results.txt", ctrl_raw=bulk_wildcard_gse),
        expand("/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/MoTrPAC_{motrpac_raw}_gsea_results.txt", motrpac_raw = bulk_wildcard_motrpac),

        # Compare controls results
        [
            f"/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{l}_GSE144219_{b}.txt"
            for l, b in pairwise_wildcard_gse
        ],

        # Compare motrpac results
        [
            f"/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{l}_MoTrPAC_{b}.txt"
            for l, b in pairwise_wildcard_motrpac
        ],

        ####### Filter GSEA
        # Compare controls results
        [
            f"/home/rstudio/02.Results/03.Biological_processes/03.Biological_process_filter/LINCS_{l}_GSE144219_{b}.txt"
            for l, b in pairwise_wildcard_gse
        ],

        # Compare motrpac results
        [
            f"/home/rstudio/02.Results/03.Biological_processes/03.Biological_process_filter/LINCS_{l}_MoTrPAC_{b}.txt"
            for l, b in pairwise_wildcard_motrpac
        ],

        ### Final filter : genes similar covariations
        [
            f"/home/rstudio/02.Results/03.Biological_processes/04.Gene_covariations/LINCS_{l}_MoTrPAC_{b}.txt" 
            for l, b in pairwise_wildcard_motrpac
        ]


        

        # # Step 4: Run WGCNA!
        # expand("/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_module_wilcoxon_results.tsv", lincs_raw=lincs_wildcard),
        # # expand("/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/GSE144219_{ctrl_raw}_module_wilcoxon_results.tsv", ctrl_raw=bulk_wildcard_gse),

        # expand("/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_module_wilcoxon_results.tsv", motrpac_raw = bulk_wildcard_motrpac)

        # # Compare WGCNA
        # [
        #     f"/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{l}_MoTrPAC_{b}.txt"
        #     for l, b in pairwise_wildcard_motrpac
        # ]
# "/home/rstudio/02.Results/04.Co_expression_analysis/02.Network_comparison/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt"
# Failed WGCNA
# NPC.TAK - not enough signal
# SUDHL4 - failed

# To run - (file too large)
# NPC
# HEPG2
# HA1E
