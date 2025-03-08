# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_expression_path, get_pairwise_comparisons, get_gse_for_bulk

rule create_placeholder:
    output:
        "dummy_placeholder.txt"
    shell:
        "touch {output}"

# Rule for LINCS and Bulk datasets
rule compute_z_scores:
    input:
        expression_data_file=lambda wildcards: get_expression_path(wildcards, config),
        metadata_file=lambda wildcards: (
            f"{config['path']['data']['LINCS']['metadata']}" if wildcards.gse == "LINCS"
            else f"{config['path']['data']['Controls']['metadata']}" if wildcards.gse != "MoTrPAC"
            else "MoTrPAC"
        ),
        gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/01.Z_scores_matrix/{gse}_{bulk}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type=lambda wildcards: wildcards.gse
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData.R"

# Separate rule for MoTrPAC datasets (no input file needed)
rule compute_motrpac_z_scores:
    input:
       gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/01.Z_scores_matrix/MoTrPAC_{bulk}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type="MoTrPAC"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData.R"

rule remove_duplicates:
    input:
        lambda wildcards: (
            f"/home/rstudio/02.Results/01.Z_scores_matrix/LINCS_{wildcards.lincs}_zscore.txt"
            if "LINCS" in wildcards.lincs 
            else f"/home/rstudio/02.Results/01.Z_scores_matrix/MoTrPAC_{wildcards.bulk}_zscore.txt"
            if "MoTrPAC" in wildcards.bulk
            else f"/home/rstudio/02.Results/01.Z_scores_matrix/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt"
        )
    output:
        lambda wildcards: (
            f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt"
            if "LINCS" in wildcards.lincs 
            else f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/MoTrPAC_{wildcards.bulk}_zscore.txt"
            if "MoTrPAC" in wildcards.bulk
            else f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt"
        )
    params:
        function_name="remove_duplicate_genes"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/remove_duplicates.R"

rule compute_spearman_correlation_all_genes:
    input:
        lincs_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        bulk_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt",
        gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/02.Pairwise_Correlations/01.All_genes/{lincs}_{bulk}_correlation.txt"
    params:
        function_name="compute_spearman_rank_correlation",
        test="All_genes"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"

rule compute_spearman_correlation_landmark_genes:
    input:
        lincs_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        bulk_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt",
        gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/02.Pairwise_Correlations/02.Landmark_genes/{lincs}_{bulk}_correlation.txt"
    params:
        function_name="compute_spearman_rank_correlation",
        test="landmark"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"
