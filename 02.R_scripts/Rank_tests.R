# Function to compute Spearman correlations efficiently
compute_spearman_rank_correlation <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file) {
    # Compute for all genes
    if (test == 'All_genes') {
        # Select common genes
        common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    } else if (test == 'landmark') {
        gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
        common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
        landmark_genes <- gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']
        common_genes <- intersect(common_genes, landmark_genes)
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    }

    # Handle duplicates by taking the mean for duplicated genes
    lincs_data <- lincs_data %>%
        group_by(Gene_ID) %>%
        summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")
    
    bulk_data <- bulk_data %>%
        group_by(Gene_ID) %>%
        summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

    # Convert to matrix format for efficient correlation computation
    rownames(lincs_data) <- lincs_data$Gene_ID
    rownames(bulk_data) <- bulk_data$Gene_ID
    lincs_data$Gene_ID <- NULL
    bulk_data$Gene_ID <- NULL

    # Convert to numeric matrix
    lincs_matrix <- as.matrix(lincs_data)
    bulk_matrix <- as.matrix(bulk_data)

    # Efficient correlation computation using `mapply()`
    cor_p_results <- mapply(function(x, y) {
        test_result <- cor.test(x, y, method = "spearman")
        c(cor = test_result$estimate, pvalue = test_result$p.value)
    }, 
    as.data.frame(lincs_matrix), as.data.frame(bulk_matrix), SIMPLIFY = FALSE)

    # Convert results into a data frame
    cor_p_df <- do.call(rbind, cor_p_results)
    cor_p_df <- as.data.table(cor_p_df)

    # Assign row and column names
    cor_p_df$Data1 <- rep(colnames(lincs_matrix), times = ncol(bulk_matrix))
    cor_p_df$Data2 <- rep(colnames(bulk_matrix), each = ncol(lincs_matrix))

    # Rename columns for clarity
    setnames(cor_p_df, old = c("cor", "pvalue"), new = c("Correlation", "Pvalue"))

    # Adjust p-values using Benjamini-Hochberg (FDR)
    cor_p_df[, Adjusted_Pvalue := p.adjust(Pvalue, method = "BH")]

    # Write the results
    fwrite(cor_p_df, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
}

# Load necessary libraries
library(data.table)
library(dplyr)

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
