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

    # Convert to matrix format
    lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
    bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

    lincs_conditions <- colnames(lincs_matrix)  # Save column names
    bulk_conditions <- colnames(bulk_matrix)

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # **Write the header to file**
    fwrite(data.table(LINCS_Condition="LINCS_Column", Bulk_Condition="Bulk_Column", 
                      Correlation="Spearman_Correlation", Pvalue="P_value", Adjusted_Pvalue="FDR_Adjusted_P"), 
           output_file, sep = "\t", append = FALSE)

    flush.console()

    # **Divide LINCS matrix into chunks**
    lincs_chunks <- split(seq_len(ncol(lincs_matrix)), ceiling(seq_along(seq_len(ncol(lincs_matrix))) / chunk_size))

    for (chunk_idx in seq_along(lincs_chunks)) {
        chunk <- lincs_chunks[[chunk_idx]]
        print(paste("Processing chunk:", chunk_idx, "of", length(lincs_chunks)))
        
        # **Compute correlation efficiently**
        cor_results <- cor(lincs_matrix[, chunk, drop = FALSE], bulk_matrix, method = "spearman", use = "pairwise.complete.obs")

        # **Compute p-values efficiently using cor.test()**
        p_values <- matrix(NA, nrow = length(chunk), ncol = ncol(bulk_matrix))
        for (i in seq_along(chunk)) {
            for (j in seq_len(ncol(bulk_matrix))) {
                test_result <- cor.test(lincs_matrix[, chunk[i]], bulk_matrix[, j], method = "spearman")
                p_values[i, j] <- test_result$p.value
            }
        }

        # **Convert matrices to data tables for reshaping**
        cor_long <- as.data.table(as.table(cor_results))
        p_long <- as.data.table(as.table(p_values))

        # **Rename columns correctly**
        setnames(cor_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "Spearman_Correlation"))
        setnames(p_long, c("V1", "V2", "N"), c("LINCS_Condition", "Bulk_Condition", "P_value"))

        # **Convert index numbers to real column names**
        cor_long[, LINCS_Condition := lincs_conditions[as.numeric(LINCS_Condition)]]
        cor_long[, Bulk_Condition := bulk_conditions[as.numeric(Bulk_Condition)]]
        p_long[, LINCS_Condition := lincs_conditions[as.numeric(LINCS_Condition)]]
        p_long[, Bulk_Condition := bulk_conditions[as.numeric(Bulk_Condition)]]

        # **Merge correlation & p-values**
        chunk_results <- merge(cor_long, p_long, by = c("LINCS_Condition", "Bulk_Condition"), all=TRUE)

        # **Write results incrementally**
        fwrite(chunk_results, output_file, sep = "\t", append = TRUE)
        flush.console()

        # **Check file existence after first chunk**
        if (chunk_idx == 1) {
            print("First chunk written. Checking file size:")
            print(file.info(output_file)$size)
        }

        # **Cleanup memory**
        rm(cor_results, p_values, cor_long, p_long, chunk_results)
        gc()
    }

    # **Apply FDR correction at the end**
    print("Applying FDR correction...")
    results <- fread(output_file, sep = "\t", header = TRUE)
    results$FDR_Adjusted_P <- p.adjust(results$P_value, method = "BH")

    # **Overwrite file with FDR-adjusted values**
    fwrite(results, output_file, sep = "\t", append = FALSE)
    print("Finished writing output!")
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
