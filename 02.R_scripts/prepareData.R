# Load libraries
library(qs)
library(data.table)
library(edgeR)
library(tools)

### This function select the LINCS raw gene expression for a specific cell lines, perform a quantile normalization and save the result
# normalize_raw_cell_lines <- function(raw_table_path, metadata_path, cell_line, output_path){
#     # Select the cell line of interest
#     data <- qread(raw_table_path)
#     metadata <- data.frame(fread(metadata_path, sep = '\t'))
#     data <- data[,colnames(data) %in% metadata$inst_id[metadata$cell_id == cell_line]]
#     # Normalize the data
#     quantile_normalized_data <- normalize.quantiles(as.matrix(data))
#     quantile_normalized_data <- data.frame(quantile_normalized_data)
#     rownames(quantile_normalized_data) <- rownames(data)
#     colnames(quantile_normalized_data) <- colnames(data)
#     # Write the dataframe
#     write.table(quantile_normalized_data, paste(output_path, cell_line, '.txt', sep = ''), sep = '\t')
# }

### This function compute Z-scores between control and cases
compute_zscore <- function(expression_data_file, metadata_file, data_type, output_file) {
    # Read the normalized expression data
    if(data_type == 'MoTrPAC'){

    }
    else{
        # Read table with the right sep
        ext <- file_ext(expression_data_file)
        if(ext == 'csv'){
            data <- data.frame(fread(expression_data_file, sep = ',', header = TRUE), check.names = FALSE)
        }
        else{
            data <- data.frame(fread(expression_data_file, sep = '\t', header = TRUE), check.names = FALSE)
        }
    }

    # Read the metadata
   if(data_type == 'MoTrPAC'){

    }
    else{
        # Read table with the right sep
        ext <- file_ext(metadata_file)
        if(ext == 'csv'){
            metadata <- data.frame(fread(metadata_file, sep = ',', header = TRUE), check.names = FALSE)
        }
        else{
            metadata <- data.frame(fread(metadata_file, sep = '\t', header = TRUE), check.names = FALSE)
        }
    }

    # Compute control mean and SD (per gene)
    control_samples <- metadata$Sample[metadata$Group == "control"]
    control_data <- data[, control_samples, drop = FALSE]
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # For each compound and covariable, compute z-scores
    z_scores_matrix <- data.frame(Gene_ID = rownames(data))
    for(i in unique(metadata$Group[metadata$Group != 'control'])){
        for(y in unique(metadata$Covariables[metadata$Group == i])){
            for(z in unique(metadata$Sex[metadata$Group == i & metadata$Covariables == y])){
                case_metadata <- metdata[metadata$Group == i & metadata$Covariables == y & metadata$Sex == z,]
                if(nrow(case_metadata) > 0){
                    my_expr <- data[, colnames(data) %in% case_metadata$Sample]
                    my_expr$RowMean <- rowMeans(my_expr, na.rm = TRUE)
                    z_scores <- (my_expr$RowMean - control_mean) / control_sd
                    z_scores_matrix <- rbind(z_scores_matrix, z_scores)
                    colnames(z_scores_matrix)[ncol(z_scores_matrix)] <- paste(i, '_', y, sep = '')
                }
            }
        }
    }

    # Write the result
    write.table(z_scores_matrix, output_file, sep = '\t', row.names=FALSE)
}


# Determine which function to run based on Snakemake parameter
function_to_run <- snakemake@params[["function_name"]]

if (function_to_run == "compute_zscore") {
    normalize_raw_cell_lines(
        expression_data_file = snakemake@input[["expression_data_file"]],
        metadata_file = snakemake@input[["metadata"]],
        data_type = snakemake@params[["cell_line"]],
        output_file = dirname(snakemake@output[[1]])
    )
} else if (function_to_run == "other_function") {
    compute_wgcna(
        expression_data_path = snakemake@input[["raw_table"]],
        output_path = snakemake@output[[1]]
    )
} else {
    stop(paste("Error: Function", function_to_run, "not recognized"))
}