library(data.table)
library(dplyr)

compute_spearman_rank_correlation <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file, chunk_size = 10) {
    # Select common genes
    common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
    bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]

    # Handle landmark genes if required
    if (test == 'landmark') {
        gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
        common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    }

    # Aggregate duplicate gene names by mean
    lincs_data <- lincs_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")

    bulk_data <- bulk_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")

    # Convert to matrix format (efficient for correlation computation)
    lincs_matrix <- as.matrix(lincs_data[, -1])
    bulk_matrix <- as.matrix(bulk_data[, -1])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Open output file and write header
    fwrite(data.table(Data1="LINCS_Condition", Data2="Bulk_Condition", Correlation="Spearman_Correlation", Pvalue="P_value", Adjusted_Pvalue="FDR_Adjusted_P"), 
           output_file, sep = "\t", append = FALSE)

    # Compute correlations **in chunks**
    num_chunks <- ceiling(ncol(lincs_matrix) / chunk_size)

    for (chunk in seq_len(num_chunks)) {
        start_col <- (chunk - 1) * chunk_size + 1
        end_col <- min(chunk * chunk_size, ncol(lincs_matrix))

        # Select chunk of LINCS data
        lincs_chunk <- lincs_matrix[, start_col:end_col, drop = FALSE]

        # Compute Spearman correlations for the chunk
        cor_results <- cor(lincs_chunk, bulk_matrix, method = "spearman", use = "pairwise.complete.obs")

        # Compute p-values **only for non-NA correlations**
        p_values <- matrix(NA, nrow = ncol(lincs_chunk), ncol = ncol(bulk_matrix))
        for (i in seq_len(ncol(lincs_chunk))) {
            for (j in seq_len(ncol(bulk_matrix))) {
                test_result <- cor.test(lincs_chunk[, i], bulk_matrix[, j], method = "spearman")
                p_values[i, j] <- test_result$p.value
            }
        }

        # Convert to long format and merge correlation and p-values
        cor_long <- as.data.table(as.table(cor_results))
        p_long <- as.data.table(as.table(p_values))

        # Rename columns
        setnames(cor_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "Spearman_Correlation"))
        setnames(p_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "P_value"))

        # Merge and apply FDR correction
        final_results <- merge(cor_long, p_long, by=c("LINCS_Condition", "Bulk_Condition"))
        final_results$FDR_Adjusted_P <- p.adjust(final_results$P_value, method = "BH")

        # Write chunk to file incrementally
        fwrite(final_results, output_file, sep = "\t", append = TRUE)
        
        # Remove chunk data from memory
        rm(lincs_chunk, cor_results, p_values, cor_long, p_long, final_results)
        gc()  # Force garbage collection to free memory
    }
}

# Snakemake input parameters
lincs_data_file <- snakemake@input[["lincs_data"]]
bulk_data_file <- snakemake@input[["bulk_data"]]
gene_metadata_file <- snakemake@input[["gene_metadata_file"]]
test_type <- snakemake@params[["test"]]
output_file <- snakemake@output[[1]]

# Read input files efficiently
lincs_data <- fread(lincs_data_file, header = TRUE)
bulk_data <- fread(bulk_data_file, header = TRUE)

# Run the correlation function
compute_spearman_rank_correlation(lincs_data, bulk_data, gene_metadata_file, test_type, output_file)
