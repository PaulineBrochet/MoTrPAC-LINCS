library(data.table)
library(dplyr)
library(tidyr)
library(tools)
library(purrr)

compute_zscore <- function(expression_data_file, metadata_file, data_type, output_file) {
    print(paste("Running compute_zscore with data_type:", data_type))

    if (is.null(data_type) || data_type == "") {
        stop("Error: data_type is missing or empty!")
    }

    # Read expression data
    ext <- tools::file_ext(expression_data_file)
    sep_char <- ifelse(ext == 'csv', ',', '\t')
    data <- fread(expression_data_file, sep = sep_char, header = TRUE, fill = TRUE, quote = "\"", check.names = FALSE)

    if (data_type != 'LINCS') {
        colnames(data) <- gsub("-", ".", colnames(data))
        rownames(data) <- data[[1]]
        data[[1]] <- NULL
    }
    else{
        rownames(data) <- data[[1]]
        data[[1]] <- NULL
    }

    # Read metadata
    ext_meta <- tools::file_ext(metadata_file)
    sep_meta <- ifelse(ext_meta == 'csv', ',', '\t')
    metadata <- fread(metadata_file, sep = sep_meta, header = TRUE, check.names = FALSE)

    if (data_type != 'LINCS') {
        metadata$Sample <- gsub("-", ".", metadata$Sample)
        metadata <- metadata[metadata$Study == data_type, ]
    }
    else{
        metadata <- metadata[metadata$Sample %in% colnames(data),]
    }

    if (!"Sample" %in% colnames(metadata) || !"Group" %in% colnames(metadata)) {
        stop("Error: Metadata file must contain 'Sample' and 'Group' columns")
    }

    # Extract control samples
    control_samples <- metadata$Sample[metadata$Group == "control"]
    control_data <- data[, colnames(data) %in% control_samples, with = FALSE]

    if (ncol(control_data) == 0) {
        stop("Error: No matching control samples found in expression data!")
    }

    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # Initialize Z-score matrix
    z_scores_matrix <- data.table(Gene_ID = rownames(data))

    # Compute case means & z-scores for each group
    case_metadata <- metadata %>%
        filter(Group != "control") %>%
        group_by(Group, Covariables, Sex) %>%
        summarise(case_samples = list(Sample), .groups = "drop")
    
    # **Compute z-scores in a memory-efficient way**
    z_scores_list <- list()  # Store z-scores efficiently

    for (i in 1:nrow(case_metadata)) {
        case <- case_metadata[i, ]
        case_samples <- unlist(case$case_samples)
        sample_cols <- intersect(colnames(data), case_samples)

        if (length(sample_cols) > 0) {
            case_mean <- rowMeans(data[, sample_cols, with = FALSE], na.rm = TRUE)
            z_scores <- (case_mean - control_mean) / control_sd
            colname <- paste(case$Group, case$Sex, case$Covariables, sep = "_")
            z_scores_list[[colname]] <- z_scores
        }
    }
# List of target cell lines
# target_cell_lines = {
#     "MNEU", "MICROGLIA-PSEN1", "ASC", "SNUC4", "PHH", "HUH751", "HUH7",
#     "SKB", "HL60", "HEPG2", "NCIH508", "CD34", "SW948", "SKL", "CL34",
#     "HT115", "MKN45", "JHH5", "NEU", "THP1", "SUDHL4", "PL21", "U937",
#     "NPC", "IMR90", "SHSY5Y", "NOMO1", "OCILY10", "HBL1", "TF1", "OCILY3",
#     "NALM6", "WI38", "SKNSH", "HFL1", "NCIH1563", "RCC10RGB", "NKDBA",
#     "MINO", "KMS34", "P2X2B2", "WSUDLCL2", "SKM1", "TMD8", "JHH7", "GI1", "JURKAT"}
    # Convert list to data.table (No unnesting required!)
    z_scores_dt <- as.data.table(do.call(cbind, z_scores_list))
    z_scores_matrix <- cbind(z_scores_matrix, z_scores_dt)

    # **Write the table correctly**
    fwrite(z_scores_matrix, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
}

# Determine function to run
function_to_run <- snakemake@params[["function_name"]]
data_type <- snakemake@params[["dataset_type"]]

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
