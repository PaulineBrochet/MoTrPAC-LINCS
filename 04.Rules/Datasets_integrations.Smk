# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_expression_path, get_pairwise_comparisons, get_gse_for_bulk, get_zscore_path, get_zscore_no_duplicates_path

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

# Rule for removing duplicates in  datasets
rule remove_duplicates:
    input:
        get_zscore_path  # Use function here
    output:
        "/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{gse}_{bulk}_zscore.txt"
    params:
        function_name="remove_duplicate_genes"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/remove_duplicates.R"


rule compute_rrho_test_correlation_all_genes:
    input:
        lincs_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        bulk_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt",
        gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/03.Rank_tests/01.All_genes/{lincs}_{bulk}_rrho.txt"
    params:
        function_name="compute_rrho_enrichment",
        test="All_genes"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"

rule compute_rrho_test_landmark_genes:
    input:
        lincs_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        bulk_data=lambda wildcards: f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{get_gse_for_bulk(wildcards)}_{wildcards.bulk}_zscore.txt",
        gene_metadata_file=config['path']['data']['LINCS']['gene_metadata']
    output:
        "/home/rstudio/02.Results/03.Rank_tests/02.Landmark_genes/{lincs}_{bulk}_rrho.txt"
    params:
        function_name="compute_rrho_enrichment",
        test="landmark"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/Rank_tests.R"

rule extract_motrpac_genes:
    input:
        lambda wildcards: [f"/home/rstudio/02.Results/01.Z_scores_matrix/MoTrPAC_{tissue}_zscore.txt" for tissue in config["path"]["data"]["MoTrPAC"]["tissues"]]
    output:
        "/home/rstudio/02.Results/04.Biological_processes/Common_Genes_MoTrPAC.txt"
    run:
        import pandas as pd

        # Set to store unique genes
        unique_genes = set()

        # Read only the Gene_ID column from each file
        for file in input:
            df = pd.read_csv(file, sep="\t", usecols=["Gene_ID"])
            unique_genes.update(df["Gene_ID"].dropna().unique())

        # Write unique genes to the output file
        with open(output[0], "w") as f:
            f.write("\n".join(unique_genes))

rule gsea_analysis:
    input:
        zscore_data=lambda wildcards: 
            f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{wildcards.gse}_{wildcards.bulk}_zscore.txt"
            if wildcards.gse != "LINCS" else
            f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        gene_list="/home/rstudio/02.Results/04.Biological_processes/Common_Genes_MoTrPAC.txt"
    output:
        results="/home/rstudio/02.Results/04.Biological_processes/{gse}_{bulk}_gsea_results.txt"
    params:
        zscore_data=lambda wildcards: 
            f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/{wildcards.gse}_{wildcards.bulk}_zscore.txt"
            if wildcards.gse != "LINCS" else
            f"/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{wildcards.lincs}_zscore.txt",
        results=lambda wildcards: 
            f"/home/rstudio/02.Results/04.Biological_processes/{wildcards.gse}_{wildcards.bulk}_gsea_results.txt"
            if wildcards.gse != "LINCS" else
            f"/home/rstudio/02.Results/04.Biological_processes/LINCS_{wildcards.lincs}_gsea_results.txt",
        function_name="perform_gsea"
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"



# rule gsea_analysis_lincs:
#     input:
#         zscore_data="/home/rstudio/02.Results/02.Z_scores_matrix_no_duplicates/LINCS_{lincs}_zscore.txt",
#         gene_list="/home/rstudio/02.Results/04.Biological_processes/Common_Genes_MoTrPAC.txt"
#     output:
#         results="/home/rstudio/02.Results/04.Biological_processes/LINCS_{lincs}_gsea_results.txt"
#     params:
#         function_name="perform_gsea"
#     script:
#         "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/runGSEA.R"


