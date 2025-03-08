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

    # Ensure the column names match properly
    lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
    bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Create an empty list to store results
    results_list <- list()

    # Compute pairwise Spearman correlations
    for (i in colnames(lincs_matrix)) {
        for (j in colnames(bulk_matrix)) {
            cor_test <- cor.test(lincs_matrix[, i], bulk_matrix[, j], method = "spearman")
            results_list <- append(results_list, list(data.table(
                LINCS_Condition = i,
                Bulk_Condition = j,
                Correlation = cor_test$estimate,
                Pvalue = cor_test$p.value
            )))
        }
    }

    # Combine results into a single dataframe
    results_df <- rbindlist(results_list)

    # Save results to file
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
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
