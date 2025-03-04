# Rule to compute Z-scores
rule compute_z_scores:
    input:
        expression_data_file=lambda wildcards: f"{config['path']['data'][wildcards.dataset]['expression_data']}/{wildcards.value}.txt",
        metadata_file=lambda wildcards: f"{config['path']['data'][wildcards.dataset]['metadata']}"
    output:
        "02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type="{dataset}"  # Pass dataset type to R script
    script:
        "02.R_scripts/processing_functions.R"