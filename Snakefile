# gcloud compute ssh pb-lincs --project=motrpac-portal-dev --zone=us-central1-f --command "rsync -avz /home/paulinebrochet/rstudio_home/00.Data/01.Cell_lines_level_3/ paulinebrochet@your_local_ip:/home/paulinebrochet/Desktop/MoTrPAC_LINCS/00.Data/02.LINCS/02.Cell_lines_total_normalized_expression/"

import os
import pandas as pd

# Configuration file
configfile: "01.Environment/config.yaml"

# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_lincs, get_bulk_gse_mapping, get_gse_for_bulk, get_expression_path, get_motrpac_tissues, get_pairwise_comparisons

# Load LINCS to GSE associations
df_associations = pd.read_csv("01.Environment/LINCS_GSE_associations.csv", sep=",", dtype=str)

LINCS_RAW = [
    'PHH.MGH', 'ASC.C', 'ASC', 'NPC-3', 'MNEU.E', 'PHH', 'NPC-4', 'SKB', 'MICROGLIA-PSEN1', 'SKL', 'SKL.C', 'NPC-6', 'SNUC4', 'AGS', 'NPC-5', 'NEU', 'HUH7', 'SAD2_1_NPC_2', 'NPC-8', 'HL60', 'HUH751', 'SW948', 'CD34', 'NCIH508', 'NPC-2', 'CL34', 'HT115', 'APP1_1_NPC_1', 'SB1_NPC_3', 'MKN45', 'LOVO', 'CW2', 'JHH5', 'SUDHL4', 'THP1', '15_2_NPC_2', 'PL21', 'NOMO1', 'IMR90', 'U937', 'OCILY10', 'HBL1', 'MINO', 'NALM6', 'OCILY19', 'WSUDLCL2', 'WI38', 'HFL1', 'H1563', 'NPC', '22_1_NPC_1', 'NPC.CAS9', 'NPC.TAK', 'RCC10RGB', 'NKDBA', 'HEK293T', 'G401', 'KMS34', 'TMD8', 'SKM1', 'OCILY3', 'OV7', 'OVTOKO', 'EFO27', 'RMGI', 'TYKNU'
]

# LINCS_RAW = [
#     'PHH.MGH', 'ASC.C', 'ASC', 'NPC-3', 'MNEU.E', 'PHH', 'NPC-4', 'SKB', 'MICROGLIA-PSEN1', 'SKL', 'SKL.C', 'NPC-6', 'SNUC4', 'AGS', 'NPC-5', 'NEU', 'HUH7', 'SAD2_1_NPC_2', 'NPC-8', 'HL60', 'HUH751', 'SW948', 'HEPG2', 'CD34', 'NCIH508', 'NPC-2', 'CL34', 'HT115', 'APP1_1_NPC_1', 'SB1_NPC_3', 'MKN45', 'LOVO', 'CW2', 'JHH5', 'SUDHL4', 'THP1', '15_2_NPC_2', 'PL21', 'NOMO1', 'IMR90', 'U937', 'OCILY10', 'HBL1', 'MINO', 'NALM6', 'OCILY19', 'WSUDLCL2', 'WI38', 'HFL1', 'H1563', 'NPC', '22_1_NPC_1', 'NPC.CAS9', 'NPC.TAK', 'RCC10RGB', 'NKDBA', 'HA1E', 'HEK293T', 'G401', 'KMS34', 'TMD8', 'SKM1', 'OCILY3', 'OV7', 'OVTOKO', 'EFO27', 'RMGI', 'TYKNU'
# ]


# Include other rules
include: "04.Rules/Datasets_integrations.Smk"

# Rule all: Defines final outputs
rule all:
    input:
        expand("/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/{lincs_raw}.csv", lincs_raw=LINCS_RAW),
        # # Run only for LINCS drugs
        # expand("/home/rstudio/00.Data/02.LINCS/03.Cell_lines_compounds/{lincs}.csv", lincs=get_lincs()),

        # # Process LINCS cell lines independently
        # expand("/home/rstudio/02.Results/01.Rank_matrix/01.Z_scores_matrix/LINCS_{lincs}_zscore.txt", 
        #        lincs=get_lincs()),

        # # Process bulk datasets only within their assigned GSE dataset
        # expand("/home/rstudio/02.Results/01.Rank_matrix/01.Z_scores_matrix/{gse}_{bulk}_zscore.txt", 
        #        zip,  # Ensures 1-to-1 mapping
        #        bulk=[pair[0] for pair in get_bulk_gse_mapping()], 
        #        gse=[pair[1] for pair in get_bulk_gse_mapping()]),

        # # Process MoTrPAC tissues independently
        # expand("/home/rstudio/02.Results/01.Rank_matrix/01.Z_scores_matrix/MoTrPAC_{motrpac}_zscore.txt", 
        #        motrpac=get_motrpac_tissues()),

        # # Pairwise correlation results for all genes
        # # expand("/home/rstudio/02.Results/02.Rank_tests/01.All_genes/{lincs}_{bulk}_rrho.txt",
        # #        zip,
        # #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
        # #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

        # # Pairwise correlation results for landmark genes
        # # expand("/home/rstudio/02.Results/02.Rank_tests/02.Landmark_genes/{lincs}_{bulk}_rrho.txt",
        # #        zip,
        # #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
        # #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

        # # Pairwise correlation results for all genes pvalue ranking
        # # expand("/home/rstudio/02.Results/02.Rank_tests/03.All_genes_pvalue/{lincs}_{bulk}_rrho.txt",
        # #        zip,
        # #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
        # #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

        # # Pairwise correlation results for landmark genes pvalue ranking

        # # Continue here
        # expand("/home/rstudio/02.Results/02.Rank_tests/04.Landmark_genes_pvalue/{lincs}_{bulk}_rrho.txt",
        #        zip,
        #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
        #        bulk=[pair[1] for pair in get_pairwise_comparisons()]),

        # # GSEA enrichment
        # #Expand for MoTrPAC & Bulk datasets
        # expand(
        #     "/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/{gse}_{bulk}_gsea_results.txt",
        #     zip,
        #     bulk=[pair[0] for pair in get_bulk_gse_mapping()],
        #     gse=[pair[1] for pair in get_bulk_gse_mapping()]
        # ),

        # # Expand for LINCS separately
        # expand(
        #     "/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs}_gsea_results.txt",
        #     lincs=get_lincs()
        # ),

        # # Compare GSEA results
        # expand("/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/{lincs}_{bulk}_gsea.txt",
        #        zip,
        #        lincs=[pair[0] for pair in get_pairwise_comparisons()],
        #        bulk=[pair[1] for pair in get_pairwise_comparisons()])


        # # # WGCNA enrichment
        # # # Expand for MoTrPAC & Bulk datasets
        # # expand(
        # #     "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/{gse}_{bulk}_module_wilcoxon_results.tsv",
        # #     zip,
        # #     bulk=[pair[0] for pair in get_bulk_gse_mapping()],
        # #     gse=[pair[1] for pair in get_bulk_gse_mapping()]
        # # ),

        # # # Expand for LINCS separately
        # # expand(
        # #    "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs}_module_wilcoxon_results.tsv",
        # #     lincs=get_lincs()
        # # )