# Import functions from external Python file
import sys
# sys.path.append("03.Python_scripts")
# from parse_snakemake_inputs import get_expression_path, get_pairwise_comparisons, get_gse_for_bulk, get_zscore_path, get_gsea_zscore_path, get_zscore_path_pvalue

# Rule to process the R script
rule process_lincs_data:
    input:
        data_file = "/home/rstudio/00.Data/02.LINCS/01.Cell_lines_level_3/{lincs_raw}_merged.csv",  # Path to each LINCS raw data file
        metadata_file = "/home/rstudio/00.Data/02.LINCS/02.Metadata/instinfo_beta.txt"  # Path to metadata
    output:
        score_matrix = "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/{lincs_raw}.csv",
        adjusted_pvalue_matrix = "/home/rstudio/02.Results/01.Rank_matrix/02.Padj_matrix/{lincs_raw}.csv"
    threads: 48
    params:
        lincs_raw = "{lincs_raw}"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepare_LINCS_data.R"

# Rule for Bulk control data
rule process_control_data:
    input:
        data_file="/home/rstudio/00.Data/03.Controls_data/GSE144219/{ctrl_raw}.txt",
        # Only set metadata file for bulk data (not LINCS)
        metadata_file=config['path']['data']['Controls']['metadata']
    output:
        output_file = "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/GSE144219_{ctrl_raw}.csv",
        output_file_2 = "/home/rstudio/02.Results/01.Rank_matrix/02.Padj_matrix/GSE144219_{ctrl_raw}.csv"
    threads: 8
    params:
        dataset_type='GSE144219'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData.R"

# Rule for Bulk control data
rule process_motrpac_data:
    output:
        output_file = "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/MoTrPAC_{motrpac_raw}.csv",
        output_file_2 = "/home/rstudio/02.Results/01.Rank_matrix/02.Padj_matrix/MoTrPAC_{motrpac_raw}.csv"
    threads: 8
    params:
        tissue='{motrpac_raw}'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData_MoTrPAC.R"


# Rule for removing duplicates in datasets
rule remove_duplicates_lincs:
    input:
        "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/{lincs_raw}.csv"
    output:
        "/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs_raw}.txt"
    threads: 1
    params:
        function_name="remove_duplicate_genes",
        data_type = 'LINCS'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/remove_duplicates.R"

rule remove_duplicates_control:
    input:
        "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/GSE144219_{ctrl_raw}.csv"
    output:
        "/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{ctrl_raw}.txt"
    threads: 1
    params:
        function_name="remove_duplicate_genes",
        data_type = 'GSE144219'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/remove_duplicates.R"

rule remove_duplicates_motrpac:
    input:
        "/home/rstudio/02.Results/01.Rank_matrix/01.Pvalue_matrix/MoTrPAC_{motrpac_raw}.csv"
    output:
        "/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac_raw}.txt"
    threads: 1
    params:
        function_name="remove_duplicate_genes",
        data_type = 'MoTrPAC'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/remove_duplicates.R"

# Step 2: Compute enrichment test
rule compute_overlap_DE_genes_control:
    input:
        lincs="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs}.txt",
        bulk="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{bulk}.txt"
    output:
        "/home/rstudio/02.Results/02.Rank_tests/01.Hypergeometric_test_DE/LINCS_{lincs}_GSE144219_{bulk}.txt"
    threads: 2
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"

rule compute_overlap_DE_genes_MoTrPAC:
    input:
        lincs="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs}.txt",
        bulk="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac}.txt"
    output:
        "/home/rstudio/02.Results/02.Rank_tests/01.Hypergeometric_test_DE/LINCS_{lincs}_MoTrPAC_{motrpac}.txt"
    threads: 2
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"


# Step 3 : Run GSEA analysis
# Create a background for use the same genes ! 
rule extract_motrpac_genes:
     input:
         lambda wildcards: [f"/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{tissue}.txt" for tissue in config["path"]["data"]["MoTrPAC"]["tissues"]]
     output:
         "/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
     threads: 1
     run:
         import pandas as pd
 
         # Set to store unique genes
         unique_genes = set()
 #         "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"
 
         # Read only the Gene_ID column from each file
         for file in input:
             df = pd.read_csv(file, sep="\t", usecols=["Gene_ID"])
             unique_genes.update(df["Gene_ID"].dropna().unique())
 
         # Write unique genes to the output file
         with open(output[0], "w") as f:
             f.write("\n".join(unique_genes))

# Compute GSEA per sample
rule gsea_analysis_lincs:
    input:
        zscore_data="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs_raw}.txt",
        gene_list="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        results="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt"
    threads: 4
    params:
        function_name="perform_gsea"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"
rule gsea_analysis_control:
    input:
        zscore_data= "/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{ctrl_raw}.txt",
        gene_list="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        results="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/GSE144219_{ctrl_raw}_gsea_results.txt"
    threads: 4
    params:
        function_name="perform_gsea"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"
rule gsea_analysis_motrpac:
    input:
        zscore_data="/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac_raw}.txt",
        gene_list="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        results="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/MoTrPAC_{motrpac_raw}_gsea_results.txt"
    threads: 4
    params:
        function_name="perform_gsea"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"


# Compare results
rule compare_gsea_controls:
    input:
        lincs_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt",
        bulk_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/GSE144219_{ctrl_raw}_gsea_results.txt"
    output:
        "/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{lincs_raw}_GSE144219_{ctrl_raw}.txt"
    threads: 8
    params:
        function_name="compare_gsea_results"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/compare_GSEA.R"

rule compare_gsea_motrpac:
    input:
        lincs_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt",
        bulk_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/MoTrPAC_{motrpac_raw}_gsea_results.txt"
    output:
        "/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt"
    threads: 112
    params:
        function_name="compare_gsea_results"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/compare_GSEA.R"


rule filter_gsea_controls:
    input:
        lincs_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt",
        bulk_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/GSE144219_{ctrl_raw}_gsea_results.txt",
        comparison="/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{lincs_raw}_GSE144219_{ctrl_raw}.txt",
        background="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        "/home/rstudio/02.Results/03.Biological_processes/03.Biological_process_filter/LINCS_{lincs_raw}_GSE144219_{ctrl_raw}.txt"
    threads: 8
    params:
        function_name="gene_overlap_analysis"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/filter_GSEA.R"

rule filter_gsea_motrpac:
    input:
        lincs_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt",
        bulk_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/MoTrPAC_{motrpac_raw}_gsea_results.txt",
        comparison="/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt",
        background="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        "/home/rstudio/02.Results/03.Biological_processes/03.Biological_process_filter/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt"
    threads: 8
    params:
        function_name="gene_overlap_analysis"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/filter_GSEA.R"



rule correlation_genes_gsea_motrpac:
    input:
        gsea_gene_enrichment = "/home/rstudio/02.Results/03.Biological_processes/03.Biological_process_filter/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt",

        lincs_expression = "/home/rstudio/00.Data/02.LINCS/01.Cell_lines_level_3/{lincs_raw}_merged.csv",  # Path to each LINCS raw data file
        lincs_metadata = "/home/rstudio/00.Data/02.LINCS/02.Metadata/instinfo_beta.txt",  # Path to metadata
        lincs_gene_metadata = '../../00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt',


        lincs_expr="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/LINCS_{lincs_raw}_gsea_results.txt",
        bulk_data="/home/rstudio/02.Results/03.Biological_processes/01.GSEA_enrichment/MoTrPAC_{motrpac_raw}_gsea_results.txt",
        comparison="/home/rstudio/02.Results/03.Biological_processes/02.Biological_process_comparison/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt",
        background="/home/rstudio/02.Results/03.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        "/home/rstudio/02.Results/03.Biological_processes/04.Gene_covariations/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt"
    threads: 8
    params:
        cell_line = "{lincs_raw}",
        tissue = "{motrpac_raw}",
        function_name="gene_expression_correlation"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/connectivity_GSEA.R"



# Step 4 : Perform WGCNA analysis
# Run WGCNA per dataset
rule run_WGCNA_lincs:
    input:
        expression_data_file = "/home/rstudio/00.Data/02.LINCS/01.Cell_lines_level_3/{lincs_raw}_merged.csv",
        score_data='/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/LINCS_{lincs_raw}.txt',
        metadata = config['path']['data']['LINCS']['metadata'],
        gene_metadata_file = '../../00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt'
    output:
        module_wilcoxon_results="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_module_wilcoxon_results.tsv",
        module_connectivity="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_module_connectivity.tsv",
        eigengene_values="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_eigengene_values.tsv"
    threads: 112
    params:
        function_name="perform_wgcna_analysis",
        dataset_type="LINCS"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runWGCNA.R"

rule run_WGCNA_control:
    input:
        expression_data_file = "/home/rstudio/00.Data/03.Controls_data/GSE144219/{ctrl_raw}.txt",
        score_data='/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/GSE144219_{ctrl_raw}.txt',
        metadata = config['path']['data']['Controls']['metadata'],
        gene_metadata_file = '../../00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt'

    output:
        module_wilcoxon_results="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/GSE144219_{ctrl_raw}_module_wilcoxon_results.tsv",
        module_connectivity="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/GSE144219_{ctrl_raw}_module_connectivity.tsv",
        eigengene_values="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/GSE144219_{ctrl_raw}_eigengene_values.tsv"
    threads: 4
    params:
        function_name="perform_wgcna_analysis",
        dataset_type="GSE144219",
        drug_control='{ctrl_raw}'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runWGCNA_control.R"

rule run_WGCNA_motrpac:
    input:
        score_data='/home/rstudio/02.Results/01.Rank_matrix/03.Pvalue_matrix_no_duplicates/MoTrPAC_{motrpac_raw}.txt',
        gene_metadata_file = '../../00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt'
    output:
        module_wilcoxon_results="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_module_wilcoxon_results.tsv",
        module_connectivity="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_module_connectivity.tsv",
        eigengene_values="/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_eigengene_values.tsv"
    threads: 8
    params:
        function_name="perform_wgcna_analysis",
        dataset_type="MoTrPAC",
        tissue='{motrpac_raw}'
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runWGCNA_MoTrPAC.R"

# Compare WGCNA results !!
rule compare_WGCNA:
    input:
        lincs_data_eigengen= "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_eigengene_values.tsv",
        lincs_data_connectivity = "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_module_connectivity.tsv",
        lincs_data_wilcoxon = "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/LINCS_{lincs_raw}_module_wilcoxon_results.tsv",
        bulk_data_eigengen= "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_eigengene_values.tsv",
        bulk_data_connectivity = "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_module_connectivity.tsv",
        bulk_data_wilcoxon = "/home/rstudio/02.Results/04.Co_expression_analysis/01.WGCNA_files/MoTrPAC_{motrpac_raw}_module_wilcoxon_results.tsv"
    output:
        "/home/rstudio/02.Results/04.Co_expression_analysis/02.Network_comparison/LINCS_{lincs_raw}_MoTrPAC_{motrpac_raw}.txt"
    threads: 8
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/compare_WGCNA.R"

# rule cluster_drugs_gmm:
#     input:
#         lincs_zscores="path/to/LINCS_zscore_matrix.txt"
#     output:
#         clusters="path/to/LINCS_drug_clusters.txt"
#     params:
#         variance_threshold=0.90  # Retain 90% variance
#     script:
#         "scripts/cluster_drugs_gmm.R"
