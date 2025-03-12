library(data.table)

# Function to remove duplicate genes by taking the mean
remove_duplicate_genes <- function(input_file, output_file) {
    # Read input file
    data <- fread(input_file, sep = "\t", header = TRUE)

    data[, (2:ncol(data)) := lapply(.SD, function(score) {
        pvalues <- 1 - abs(score)  # Recover p-values
        #padj <- p.adjust(pvalues, method = 'BH')  # Adjust p-values using BH correction
        sign(score) * -log10(pvalues)  # Compute transformed values
    }), .SDcols = 2:ncol(data)]  # Apply only to columns 2 and onward
    # Check if Gene_ID exists
    if (!"Gene_ID" %in% colnames(data)) {
        stop(paste("Error: 'Gene_ID' column not found in", input_file))
    }

    # Identify duplicated genes
    duplicated_genes <- data$Gene_ID[duplicated(data$Gene_ID) | duplicated(data$Gene_ID, fromLast=TRUE)]

    # Split dataset: unique genes and duplicated genes
    unique_data <- data[!(data$Gene_ID %in% duplicated_genes), ]
    duplicated_data <- data[data$Gene_ID %in% duplicated_genes, ]

    # Aggregate duplicated genes by mean
    aggregated_data <- duplicated_data[, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID]

    # Merge unique and aggregated data
    final_data <- rbindlist(list(unique_data, aggregated_data))

    # Write cleaned data to the output file
    fwrite(final_data, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Read Snakemake input/output
input_file <- snakemake@input[[1]]
output_file <- snakemake@output[[1]]

# Run function for one file at a time
remove_duplicate_genes(input_file, output_file)
