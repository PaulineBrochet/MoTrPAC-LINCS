# Load required libraries
library(data.table)
library(dplyr)

compute_spearman_rank_correlation <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file, chunk_size = 50) {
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

    # Convert to matrix format while keeping columns (conditions)
    lincs_matrix <- as.matrix(lincs_data[, -1, with = FALSE])
    bulk_matrix <- as.matrix(bulk_data[, -1, with = FALSE])

    # Preserve column names (condition names)
    lincs_conditions <- colnames(lincs_matrix)
    bulk_conditions <- colnames(bulk_matrix)

    # **Write the header to file**
    fwrite(data.table(LINCS_Condition="LINCS_Column", Bulk_Condition="Bulk_Column", 
                      Correlation="Spearman_Correlation", Pvalue="P_value", Adjusted_Pvalue="FDR_Adjusted_P"), 
           output_file, sep = "\t", append = FALSE)

    # **Split LINCS matrix into column chunks**
    lincs_chunks <- split(seq_along(lincs_conditions), ceiling(seq_along(seq_along(lincs_conditions)) / chunk_size))

    for (chunk in lincs_chunks) {
        # Get the subset of columns for this chunk
        lincs_subset <- lincs_matrix[, chunk, drop = FALSE]
        lincs_subset_names <- lincs_conditions[chunk]

        # Compute correlation efficiently for the chunk
        cor_results <- cor(lincs_subset, bulk_matrix, method = "spearman", use = "pairwise.complete.obs")

        # Compute p-values efficiently using cor.test()
        p_values <- matrix(NA, nrow = length(chunk), ncol = ncol(bulk_matrix))
        for (i in seq_along(chunk)) {
            for (j in seq_len(ncol(bulk_matrix))) {
                test_result <- cor.test(lincs_subset[, i], bulk_matrix[, j], method = "spearman")
                p_values[i, j] <- test_result$p.value
            }
        }

        # Convert results into a long-format data table
        cor_long <- melt(cor_results, varnames = c("LINCS_Condition", "Bulk_Condition"), value.name = "Spearman_Correlation")
        p_long <- melt(p_values, varnames = c("LINCS_Condition", "Bulk_Condition"), value.name = "P_value")

        # Correct column names (replace indices with real names)
        cor_long$LINCS_Condition <- rep(lincs_subset_names, each = length(bulk_conditions))
        cor_long$Bulk_Condition <- rep(bulk_conditions, length(lincs_subset_names))

        p_long$LINCS_Condition <- rep(lincs_subset_names, each = length(bulk_conditions))
        p_long$Bulk_Condition <- rep(bulk_conditions, length(lincs_subset_names))

        # Merge correlation & p-values
        chunk_results <- merge(cor_long, p_long, by = c("LINCS_Condition", "Bulk_Condition"))

        # Write results incrementally
        fwrite(chunk_results, output_file, sep = "\t", append = TRUE)

        # Cleanup memory
        rm(cor_results, p_values, cor_long, p_long, chunk_results)
        gc()
    }

    # Apply FDR correction at the end
    results <- fread(output_file, sep = "\t", header = TRUE)
    results$FDR_Adjusted_P <- p.adjust(results$P_value, method = "BH")

    # Overwrite file with FDR-adjusted values
    fwrite(results, output_file, sep = "\t", append = FALSE)
}


# **Snakemake input parameters**
lincs_data_file <- snakemake@input[["lincs_data"]]
bulk_data_file <- snakemake@input[["bulk_data"]]
gene_metadata_file <- snakemake@input[["gene_metadata_file"]]
test_type <- snakemake@params[["test"]]
output_file <- snakemake@output[[1]]

# **Read input files efficiently**
lincs_data <- fread(lincs_data_file, header = TRUE)
bulk_data <- fread(bulk_data_file, header = TRUE)

# **Run the correlation function**
compute_spearman_rank_correlation(lincs_data, bulk_data, gene_metadata_file, test_type, output_file)
