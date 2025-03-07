# Import functions from external Python file
import sys
sys.path.append("03.Python_scripts")
from parse_snakemake_inputs import get_expression_path

rule create_placeholder:
    output:
        "dummy_placeholder.txt"
    shell:
        "touch {output}"

rule compute_z_scores:
    input:
        expression_data_file=lambda wildcards: "dummy_placeholder.txt" if wildcards.gse == "MoTrPAC" else get_expression_path(wildcards, config),
        dummy_file="dummy_placeholder.txt",  # Explicit dependency
        metadata_file=lambda wildcards: (
            "MoTrPAC" if wildcards.gse == "MoTrPAC"
            else f"{config['path']['data']['LINCS']['metadata']}" if wildcards.gse == "LINCS"
            else f"{config['path']['data']['Controls']['metadata']}"
        )
    output:
        "/home/rstudio/02.Results/01.Z_scores_matrix/{gse}_{bulk}_zscore.txt"
    params:
        function_name="compute_zscore",
        dataset_type=lambda wildcards: wildcards.gse
    script:
        "/home/rstudio/01.Scripts/MoTrPAC-LINCS/02.R_scripts/prepareData.R"





