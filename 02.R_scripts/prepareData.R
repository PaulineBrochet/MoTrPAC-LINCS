library(data.table)
library(tools)

compute_zscore <- function(expression_data_file, metadata_file, data_type, output_file) {
    # Debugging: Print data_type to check if it's correctly passed
    print(paste("Running compute_zscore with data_type:", data_type))

    if (is.null(data_type) || data_type == "") {
        stop("Error: data_type is missing or empty!")
    }

    # Read expression data with appropriate separator
    ext <- file_ext(expression_data_file)
    sep_char <- ifelse(ext == 'csv', ',', '\t')
    if(data_type != 'LINCS'){
        data <- data.frame(fread(expression_data_file, sep = sep_char, header = TRUE, fill = TRUE, quote = "\"", check.names = FALSE), check.names=FALSE)
        colnames(data) <- gsub("-", ".", colnames(data))
        col <- colnames(data)[1:(ncol(data)-1)]
        rownames(data) <- data[,1]
        data[,1] <- NULL
        colnames(data) <- col
        print(head(data))
    }
    else{
        data <- data.frame(fread(expression_data_file, sep = sep_char, header = TRUE), check.names=FALSE)
    }


    # Read metadata
    ext_meta <- file_ext(metadata_file)
    sep_meta <- ifelse(ext_meta == 'csv', ',', '\t')
    metadata <- data.frame(fread(metadata_file, sep = sep_meta, header = TRUE), check.names = FALSE)
    if(data_type != 'LINCS'){
        metadata$Sample <- gsub("-", ".", metadata$Sample)
        gse_id <- snakemake@params[["gse_dataset"]]
        metadata <- metadata[metadata$Study == gse_id,]
        print(head(metadata))
    }

    # Ensure Sample column exists
    if (!"Sample" %in% colnames(metadata) || !"Group" %in% colnames(metadata)) {
        stop("Error: Metadata file must contain 'Sample' and 'Group' columns")
    }

    # Extract control samples
    control_samples <- metadata$Sample[metadata$Group == "control"]
    control_data <- data[, colnames(data) %in% control_samples]

    if (ncol(control_data) == 0) {
        stop("Error: No matching control samples found in expression data!")
    }

    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # Initialize Z-score matrix
    if (data_type == 'LINCS') {
        z_scores_matrix <- data.frame(Gene_ID = data$rid)
    } else {
        z_scores_matrix <- data.frame(Gene_ID = rownames(data))
    }

    # Iterate over unique conditions
    for (i in unique(metadata$Group[metadata$Group != "control"])) {
        for (y in unique(metadata$Covariables[metadata$Group == i])) {
            for (z in unique(metadata$Sex[metadata$Group == i & metadata$Covariables == y])) {
                case_metadata <- metadata[metadata$Group == i & metadata$Covariables == y & metadata$Sex == z,]

                if (nrow(case_metadata) > 0) {
                    print(paste("Processing:", i, y, z))
                    case_samples <- case_metadata$Sample
                    if (length(intersect(colnames(data), case_samples)) > 0) {
                        my_expr <- data[, colnames(data) %in% case_samples]
                        case_mean <- rowMeans(my_expr, na.rm = TRUE)
                        z_scores <- (case_mean - control_mean) / control_sd
                        z_scores_matrix$newcol = z_scores
                        colnames(z_scores_matrix)[ncol(z_scores_matrix)] <- paste(z, i, y, sep = "_")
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

# Debugging: Check if data_type is received correctly
print(paste("Snakemake data_type received:", data_type))

if (function_to_run == "compute_zscore") {
    compute_zscore(
        expression_data_file = snakemake@input[["expression_data_file"]],
        metadata_file = snakemake@input[["metadata_file"]],
        data_type = data_type,
        output_file = snakemake@output[[1]]
    )
} else {
    stop(paste("Error: Function", function_to_run, "not recognized"))
}
