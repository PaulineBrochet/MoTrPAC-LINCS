library(data.table)

# Function to remove duplicate genes by taking the mean
remove_duplicate_genes <- function(input_file, output_file, file_type) {
    # Read input file
    data <- fread(input_file, sep = ",", header = TRUE)

    # Ensure Gene_ID is properly set
    if(file_type == 'LINCS'){
        data$Gene_ID <- as.character(data$Gene_ID)  # Ensure it's a character column
    }

    setcolorder(data, c("Gene_ID", setdiff(names(data), "Gene_ID")))

    # Ensure Gene_ID is correctly set
    if (!"Gene_ID" %in% names(data)) {
        stop("Error: 'Gene_ID' column not found in the input file!")
    }

    # Ensure Gene_ID is a character column
    data[, Gene_ID := as.character(Gene_ID)]

    # Convert all other columns to numeric
    numeric_cols <- setdiff(names(data), "Gene_ID")
    data[, (numeric_cols) := lapply(.SD, as.numeric), .SDcols = numeric_cols]

    # Identify duplicated genes
    duplicated_genes <- data[duplicated(Gene_ID) | duplicated(Gene_ID, fromLast=TRUE), Gene_ID]

    # Split dataset into unique and duplicate genes
    unique_data <- data[!(Gene_ID %in% duplicated_genes), ]
    duplicated_data <- data[Gene_ID %in% duplicated_genes]

    # Aggregate duplicated genes by mean
    if (nrow(duplicated_data) > 0) {
        aggregated_data <- duplicated_data[, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID, .SDcols = numeric_cols]
        # Merge unique and aggregated data
        final_data <- rbindlist(list(unique_data, aggregated_data), use.names = TRUE, fill = TRUE)
    } else {
        final_data <- unique_data  # No duplicates, just return original unique data
    }

    # Ensure Gene_ID is the first column
    setcolorder(final_data, c("Gene_ID", setdiff(names(final_data), "Gene_ID")))

    # Write cleaned data to the output file
    fwrite(final_data, output_file, sep = "\t", quote = FALSE, row.names = FALSE)

    print(paste("Processed file:", input_file, "-> Output:", output_file))
}

# Read Snakemake input/output
input_file <- snakemake@input[[1]]
output_file <- snakemake@output[[1]]
file_type <- snakemake@params[['data_type']]

# Run function for one file at a time
remove_duplicate_genes(input_file, output_file, file_type)
