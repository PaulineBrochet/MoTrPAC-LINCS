# Rule to compute Z-scores
rule compute_z_scores:
    input:
        expression_data_file=get_expression_path,  # Uses function to select correct file
        metadata_file=lambda wildcards: (
            f"{config['path']['data']['LINCS']['metadata']}" 
            if wildcards.dataset == "LINCS" 
            else f"{config['path']['data']['Controls']['metadata']}"
        )
    output:
        "02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type="{dataset}"  # Pass dataset type (LINCS or correct GSE ID) to R script
    script:
        "02.R_scripts/processing_functions.R"

# Rule to compute comparisons between LINCS and Bulk Data
rule compare_lincs_controls:
    input:
        lincs_zscore="02.Results/01.Z_scores_matrix/{lincs}_zscore.txt",
        bulk_zscore="02.Results/01.Z_scores_matrix/{bulk}_zscore.txt"
    output:
        "02.Results/02.Comparisons/{lincs}_{bulk}_comparison.txt"
    params:
        function_name="compare_lincs_controls"
    script:
        "02.R_scripts/comparison_functions.R"