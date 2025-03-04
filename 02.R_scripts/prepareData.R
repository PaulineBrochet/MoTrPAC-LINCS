library(data.table)
library(tools)

compute_zscore <- function(expression_data_file, metadata_file, data_type, output_file) {
    # Read expression data with appropriate separator
    ext <- file_ext(expression_data_file)
    sep_char <- ifelse(ext == 'csv', ',', '\t')
    data <- data.frame(fread(expression_data_file, sep = sep_char, header = TRUE), check.names = FALSE)

    # Read metadata
    ext_meta <- file_ext(metadata_file)
    sep_meta <- ifelse(ext_meta == 'csv', ',', '\t')
    metadata <- data.frame(fread(metadata_file, sep = sep_meta, header = TRUE), check.names = FALSE)

    # Ensure Sample column exists
    if (!"Sample" %in% colnames(metadata) || !"Group" %in% colnames(metadata)) {
        stop("Error: Metadata file must contain 'Sample' and 'Group' columns")
    }

    # Extract control samples
    control_samples <- metadata$Sample[metadata$Group == "control"]
    print(expression_data_file)
    print(control_samples)
    control_data <- data[, colnames(data) %in% control_samples]
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # Initialize Z-score matrix
    z_scores_matrix <- data.table(Gene_ID = data$Gene_ID)

    # Iterate over unique conditions
    for (i in unique(metadata$Group[metadata$Group != "control"])) {
        for (y in unique(metadata$Covariables[metadata$Group == i])) {
            for (z in unique(metadata$Sex[metadata$Group == i & metadata$Covariables == y])) {
                case_metadata <- metadata[metadata$Group == i & metadata$Covariables == y & metadata$Sex == z,]
                
                if (nrow(case_metadata) > 0) {
                    case_samples <- case_metadata$Sample
                    if (length(intersect(colnames(data), case_samples)) > 0) {
                        my_expr <- data[, colnames(data) %in% case_samples]
                        case_mean <- rowMeans(my_expr, na.rm = TRUE)
                        z_scores <- (case_mean - control_mean) / control_sd
                        z_scores_matrix[, paste(i, y, sep = "_") := z_scores]
                    }
                }
            }
        }
    }

    # Write output
    fwrite(z_scores_matrix, output_file, sep = '\t', row.names = FALSE)
}

# Determine function to run
function_to_run <- snakemake@params[["function_name"]]
data_type <- snakemake@params[["dataset_type"]]  # "LINCS" or "Controls"

if (function_to_run == "compute_zscore") {
    compute_zscore(
        expression_data_file = snakemake@input[["expression_data_file"]],
        metadata_file = snakemake@input[["metadata_file"]],
        data_type = snakemake@params[["cell_line"]],
        output_file = snakemake@output[[1]]
    )
} else {
    stop(paste("Error: Function", function_to_run, "not recognized"))
}
