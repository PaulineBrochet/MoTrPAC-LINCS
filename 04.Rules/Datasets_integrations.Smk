# 1. Generate Z-scores for each file

rule compute_z_scores:
    input:
        expression_data_file = os.path.join(
            config["path"]["data"],
            {dataset},
            {value}.txt
        ),
        metadata_file = os.path.join(
            config["path"]["data"],
            {dataset},
            {metadata}
        ),        
        data_type = os.path.join(
            config["path"]["data"],
            {dataset},
            {value}.txt
        )
    output:
    
    params:
        config["container"]["RNAseq"]
    shell:
        """
        scripts/processing_functions.R
        """
