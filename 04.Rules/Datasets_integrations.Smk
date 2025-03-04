import os

# Function to determine the correct file extension
def get_expression_path(wildcards):
    base_path = config['path']['data'][wildcards.dataset]['expression_data'].rstrip("/")  # Remove trailing slash
    txt_path = f"{base_path}/{wildcards.value}.txt"
    csv_path = f"{base_path}/{wildcards.value}.csv"

    # Check if .txt exists; otherwise, use .csv
    if os.path.exists(txt_path):
        return txt_path
    elif os.path.exists(csv_path):
        return csv_path
    else:
        raise FileNotFoundError(f"Neither {txt_path} nor {csv_path} found in {base_path}.")


# Rule to compute Z-scores
rule compute_z_scores:
    input:
        expression_data_file=get_expression_path,  # Use function to find the correct file
        metadata_file=lambda wildcards: f"{config['path']['data'][wildcards.dataset]['metadata']}"
    output:
        "02.Results/01.Z_scores_matrix/{dataset}_{value}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type="{dataset}"  # Pass dataset type to R script
    script:
        "02.R_scripts/processing_functions.R"
