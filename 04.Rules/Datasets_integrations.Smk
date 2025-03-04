import os

# Function to determine the correct file extension and folder structure
def get_expression_path(wildcards):
    # If LINCS, standard structure
    if wildcards.dataset == "LINCS":
        base_path = config['path']['data'][wildcards.dataset]['expression_data'].rstrip("/")
        txt_path = f"{base_path}/{wildcards.value}.txt"
        csv_path = f"{base_path}/{wildcards.value}.csv"

    # If Controls, dataset actually refers to GSE ID
    else:
        gse_path = config['path']['data']['Controls']['expression_data'][wildcards.dataset]
        txt_path = f"{gse_path}/{wildcards.value}.txt"
        csv_path = f"{gse_path}/{wildcards.value}.csv"

    # Return the valid path
    if os.path.exists(txt_path):
        return txt_path
    elif os.path.exists(csv_path):
        return csv_path
    else:
        raise FileNotFoundError(f"Neither {txt_path} nor {csv_path} found in {gse_path}")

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
        dataset_type="{dataset}"  # Pass dataset type (LINCS or GSE ID) to R script
    script:
        "02.R_scripts/processing_functions.R"