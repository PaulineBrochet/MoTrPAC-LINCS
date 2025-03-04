# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_expression_path

rule compute_z_scores:
    input:
        expression_data_file=lambda wildcards: get_expression_path(wildcards, config),
        metadata_file=lambda wildcards: (
            f"{config['path']['data']['LINCS']['metadata']}" 
            if wildcards.dataset == "LINCS" 
            else f"{config['path']['data']['Controls']['metadata']}"
        )
    output:
        "/home/rstudio/02.Results/01.Z_scores_matrix/{gse_dataset}_{value}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset=lambda wildcards: "LINCS" if wildcards.gse_dataset == "LINCS" else wildcards.gse_dataset,  # Ensure dataset is passed
        gse_dataset=lambda wildcards: get_bulk_gse_map().get(wildcards.value, "UNKNOWN")
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData.R"
