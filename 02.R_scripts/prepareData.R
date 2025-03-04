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

    # Read metadata
    ext_meta <- tools::file_ext(metadata_file)
    sep_meta <- ifelse(ext_meta == 'csv', ',', '\t')
    metadata <- fread(metadata_file, sep = sep_meta, header = TRUE, check.names = FALSE)

    if (data_type != 'LINCS') {
        metadata$Sample <- gsub("-", ".", metadata$Sample)
        metadata <- metadata[metadata$Study == data_type, ]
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

    # Compute case mean and z-score for each group
    case_metadata <- metadata %>%
        filter(Group != "control") %>%
        group_by(Group, Covariables, Sex) %>%
        summarise(case_samples = list(Sample), .groups = "drop")

    case_metadata <- case_metadata %>%
        mutate(
            case_mean = map(case_samples, function(samples) {
                sample_cols <- intersect(colnames(data), unlist(samples))
                if (length(sample_cols) > 0) {
                    rowMeans(data[, sample_cols, with = FALSE], na.rm = TRUE)
                } else {
                    rep(NA, length(control_mean))
                }
            }),
            z_scores = map(case_mean, function(mean_values) {
                (mean_values - control_mean) / control_sd
            })
        ) %>%
        select(-case_samples)  # Remove list-column before unnesting

    # **FIX: Expand list-column correctly using `unnest_longer()`**
    z_scores_df <- case_metadata %>%
        unnest_longer(z_scores) %>%  # Expands list into multiple rows
        pivot_wider(
            names_from = c(Sex, Group, Covariables), 
            values_from = z_scores
        )

    # Ensure all columns are numeric (prevents list-columns)
    z_scores_df <- z_scores_df %>% mutate(across(where(is.list), ~ as.numeric(unlist(.))))

    # Merge with Gene_ID and save output
    z_scores_matrix <- cbind(z_scores_matrix, z_scores_df)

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
