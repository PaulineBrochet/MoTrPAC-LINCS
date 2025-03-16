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

# Keep `lincs` values exactly as they appear in the input files (no "LINCS_" prefix)
associations["lincs"] = associations["LINCS_cells"]

# Create two separate lists based on `Origine_bulk`
gse_pairs = associations[associations["Origine_bulk"] != "MoTrPAC"].copy()
motrpac_pairs = associations[associations["Origine_bulk"] == "MoTrPAC"].copy()

# Keep the exact row-wise matches
LINCS_BULK_PAIRS_GSE = list(zip(gse_pairs["lincs"], gse_pairs["bulk"]))
LINCS_BULK_PAIRS_MOTRPAC = list(zip(motrpac_pairs["lincs"], motrpac_pairs["bulk"]))

# Extract **unique** LINCS and bulk values while preserving only matched pairs
ALL_LINCS = sorted(set(associations["lincs"]))  # Unique LINCS from both GSE & MoTrPAC
ALL_BULKS = sorted(set(associations["bulk"]))  # Unique bulk names from both sets

# Debugging: Print outputs to verify correct row-wise pairs
print("✅ GSE LINCS_BULK_PAIRS (Row-wise matching only):")
print(LINCS_BULK_PAIRS_GSE[:5])  # Print first 5 entries

print("✅ MoTrPAC LINCS_BULK_PAIRS (Row-wise matching only):")
print(LINCS_BULK_PAIRS_MOTRPAC[:5])  # Print first 5 entries

print("✅ Unique LINCS List (from both sets, no duplicates):")
print(ALL_LINCS)

print("✅ Unique Bulk List (from both sets, no duplicates):")
print(ALL_BULKS)

# LINCS_RAW = [
#     'PHH.MGH', 'ASC.C', 'ASC', 'NPC-3', 'MNEU.E', 'PHH', 'NPC-4', 'SKB', 'MICROGLIA-PSEN1', 'SKL', 'SKL.C', 'NPC-6', 'SNUC4', 'AGS', 'NPC-5', 'HUH7', 'SAD2_1_NPC_2', 'NPC-8', 'HL60', 'HUH751', 'SW948', 'CD34', 'NCIH508', 'NPC-2', 'CL34', 'HT115', 'APP1_1_NPC_1', 'SB1_NPC_3', 'MKN45', 'LOVO', 'CW2', 'JHH5', 'SUDHL4', 'THP1', '15_2_NPC_2', 'PL21', 'NOMO1', 'IMR90', 'U937', 'OCILY10', 'HBL1', 'MINO', 'NALM6', 'OCILY19', 'WSUDLCL2', 'WI38', 'HFL1', 'H1563', 'NPC', '22_1_NPC_1', 'NPC.CAS9', 'NPC.TAK', 'RCC10RGB', 'NKDBA', 'HEK293T', 'KMS34', 'TMD8', 'SKM1', 'OCILY3', 'OV7', 'EFO27', 'RMGI', 'TYKNU', 'NPC', 'NEU'
# ]

# CTRL_RAW = [
#     'propranolol', 'ritonavir', 'atorvastatin'
# ]

# MOTRPAC_RAW = [
#     'SKMGN'
# ]

# # LINCS_RAW = [
# #     ''HEPG2','HA1E',  'OVTOKO', 'G401',
# # ]


# # Include other rules
# include: "04.Rules/Datasets_integrations.Smk"

# # Rule all: Defines final outputs
# rule all:
#     input:
#         # Step 1. Generate Z-score matrix
#         ## LINCS
#         expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/{lincs_raw}.csv", lincs_raw=LINCS_RAW),
#         expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs_raw}.txt", lincs_raw=LINCS_RAW),
#         ## Control bulks
#         expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/GSE144219_{ctrl_raw}.csv", ctrl_raw = CTRL_RAW),
#         expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{ctrl_raw}.txt", ctrl_raw=CTRL_RAW),
#         ## MoTrPAC
#         expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/MoTrPAC_{motrpac_raw}.csv", motrpac_raw = MOTRPAC_RAW),
#         expand("/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac_raw}.txt", motrpac_raw=MOTRPAC_RAW),

#         # Step 2. Compute rank-based tests
#         expand("/home/rstudio/02.Results/02.Rank_tests/01.Hypergeometric_test_DE/{lincs}_{bulk}.txt",
#                lincs=[pair[0] for pair in LINCS_BULK_PAIRS],
#                bulk=[pair[1] for pair in LINCS_BULK_PAIRS])


#         # # Process MoTrPAC tissues independently
#         # expand("/home/rstudio/02.Results/01.Rank_matrix/01.Z_scores_matrix/MoTrPAC_{motrpac}_zscore.txt", 
#         #        motrpac=get_motrpac_tissues()),

#         # # Pairwise correlation results for all genes
#         # # expand("/home/rstudio/02.Results/02.Rank_tests/01.All_genes/{lincs}_{bulk}_rrho.txt",
#         # #        zip,
#         # #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
#         # #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

#         # # Pairwise correlation results for landmark genes
#         # # expand("/home/rstudio/02.Results/02.Rank_tests/02.Landmark_genes/{lincs}_{bulk}_rrho.txt",
#         # #        zip,
#         # #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
#         # #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

#         # Pairwise correlation results for all genes pvalue ranking
#         # expand("/home/rstudio/02.Results/02.Rank_tests/01.All_genes_pvalue/{lincs}_{bulk}.txt",
#         #        zip,
#         #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
#         #        bulk=[pair[1] for pair in get_pairwise_comparisons()])

#         # # Pairwise correlation results for landmark genes pvalue ranking

#         # # Continue here
#         # expand("/home/rstudio/02.Results/02.Rank_tests/04.Landmark_genes_pvalue/{lincs}_{bulk}_rrho.txt",
#         #        zip,
#         #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
#         #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

#         # # GSEA enrichment
#         # #Expand for MoTrPAC & Bulk datasets
#         # expand(
#         #     "/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/{gse}_{bulk}_gsea_results.txt",
#         #     zip,
#         #     bulk=[pair[0] for pair in get_bulk_gse_mapping()],
#         #     gse=[pair[1] for pair in get_bulk_gse_mapping()]
#         # ),

#         # # Expand for LINCS separately
#         # expand(
#         #     "/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs}_gsea_results.txt",
#         #     lincs=get_lincs()
#         # ),

#         # # Compare GSEA results
#         # expand("/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/{lincs}_{bulk}_gsea.txt",
#         #        zip,
#         #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
#         #        bulk=[pair[1] for pair in get_pairwise_comparisons()])


#         # # # WGCNA enrichment
#         # # # Expand for MoTrPAC & Bulk datasets
#         # # expand(
#         # #     "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/{gse}_{bulk}_module_wilcoxon_results.tsv",
#         # #     zip,
#         # #     bulk=[pair[0] for pair in get_bulk_gse_mapping()],
#         # #     gse=[pair[1] for pair in get_bulk_gse_mapping()]
#         # # ),

#         # # # Expand for LINCS separately
#         # # expand(
#         # #    "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs}_module_wilcoxon_results.tsv",
#         # #     lincs=get_lincs()
#         # # )