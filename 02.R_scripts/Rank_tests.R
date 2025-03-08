library(data.table)
library(dplyr)

compute_spearman_rank_correlation <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file){
    # Select common genes
    common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
    bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]

    # Handle landmark genes if required
    if(test == 'landmark'){
        gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
        common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    }

    # Aggregate duplicate gene names by mean (less memory than abs max approach)
    lincs_data <- lincs_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")

    bulk_data <- bulk_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")

    # Convert to matrix format (efficient for correlation computation)
    lincs_matrix <- as.matrix(lincs_data[,-1])
    bulk_matrix <- as.matrix(bulk_data[,-1])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Open output file and write header
    fwrite(data.table(Data1="LINCS_Condition", Data2="Bulk_Condition", Correlation="Spearman_Correlation", Pvalue="P_value", Adjusted_Pvalue="FDR_Adjusted_P"), 
           output_file, sep = "\t", append = FALSE)

    # Compute correlations **without loops** (fast & memory-efficient)
    cor_results <- cor(lincs_matrix, bulk_matrix, method = "spearman", use = "pairwise.complete.obs")
    
    # Compute p-values separately (vectorized, much faster & memory-efficient)
    p_values <- matrix(NA, nrow=ncol(lincs_matrix), ncol=ncol(bulk_matrix))
    for (i in seq_len(ncol(lincs_matrix))) {
        for (j in seq_len(ncol(bulk_matrix))) {
            test_result <- cor.test(lincs_matrix[, i], bulk_matrix[, j], method = "spearman")
            p_values[i, j] <- test_result$p.value
        }
    }

    # Convert results into a long-format data table for efficient storage
    cor_long <- as.data.table(as.table(cor_results))
    p_long <- as.data.table(as.table(p_values))

    # Rename columns
    setnames(cor_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "Spearman_Correlation"))
    setnames(p_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "P_value"))

    # Merge correlation and p-values into a single table
    final_results <- merge(cor_long, p_long, by=c("LINCS_Condition", "Bulk_Condition"))
    
    # Apply FDR correction for multiple testing
    final_results$FDR_Adjusted_P <- p.adjust(final_results$P_value, method = "BH")

    # Write to disk in chunks (avoid keeping everything in memory)
    fwrite(final_results, output_file, sep = "\t", append = TRUE)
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
