# Function to compute Spearman correlations, heatmap, and pairwise dataframe
compute_spearman_rank_correlation <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file){
    # Compute for all genes
    if(test == 'All_genes'){
        # Select the genes in common
        common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
        # Subset LINCS and bulk data
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes]
    }

    else if(test == 'landmark'){
        gene_metadata <- read.table(gene_metadata_file, sep = '\t', header = TRUE)
        # Select the genes in common
        common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
        common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
        # Subset LINCS and bulk data
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes]
    }

    # For duplicated genes, take the mean
    lincs_data <- data.frame(lincs_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop"))
    
    bulk_data <- data.frame(bulk_data %>%
        group_by(Gene_ID) %>%
        summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop"))

    # Format the dataframes
    rownames(lincs_data) <- lincs_data$Gene_ID
    lincs_data$Gene_ID <- NULL
    rownames(bulk_data) <- bulk_data$Gene_ID
    bulk_data$Gene_ID <- NULL

    # Initialize matrices to store correlations and p-values
    correlation_matrix <- matrix(NA, ncol = ncol(bulk_data), nrow = ncol(lincs_data))
    pvalue_matrix <- matrix(NA, ncol = ncol(bulk_data), nrow = ncol(lincs_data))
  
    colnames(correlation_matrix) <- colnames(bulk_data)
    rownames(correlation_matrix) <- colnames(lincs_data)
    colnames(pvalue_matrix) <- colnames(bulk_data)
    rownames(pvalue_matrix) <- colnames(lincs_data)
    
    # Compute pairwise Spearman correlations
    pairwise_results <- data.frame(Data1 = character(), Data2 = character(),
                                    Correlation = numeric(), Pvalue = numeric(),
                                    Adjusted_Pvalue = numeric(), stringsAsFactors = FALSE)
    
    for (i in colnames(lincs_data)) {
        for (j in colnames(bulk_data)) {
        cor_test <- cor.test(lincs_data[, i], bulk_data[, j], method = "spearman")
        
        # Store correlation and p-value
        correlation_matrix[i, j] <- cor_test$estimate
        pvalue_matrix[i, j] <- cor_test$p.value
        
        # Append to pairwise dataframe
        pairwise_results <- rbind(pairwise_results, data.frame(
            Data1 = i,
            Data2 = j,
            Correlation = cor_test$estimate,
            Pvalue = cor_test$p.value
        ))
        }
    }
    
    # Adjust p-values using Benjamini-Hochberg (FDR)
    pairwise_results$Adjusted_Pvalue <- p.adjust(pairwise_results$Pvalue, method = "BH")

    # Write the results
    fwrite(pairwise_results, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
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

# Read input files
lincs_data <- fread(lincs_data_file, header = TRUE)
bulk_data <- fread(bulk_data_file, header = TRUE)

# Run the correlation function
compute_spearman_rank_correlation(lincs_data, bulk_data, gene_metadata_file, test_type, output_file)
