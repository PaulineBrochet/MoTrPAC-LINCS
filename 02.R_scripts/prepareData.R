# Load required libraries
library(data.table)
library(dplyr)
library(tidyr)
library(tools)
library(purrr)
library(MotrpacRatTraining6moData)
library(MotrpacRatTraining6mo)
library(pbmcapply)

# Function to convert gene IDs to human gene names
convert_to_human_gene_name <- function(final_score_data) {
    gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
    setnames(gene_metadata, 'RAT_ENSEMBL_ID', 'Gene_ID')
    final_score_data <- merge(final_score_data, gene_metadata, by = "Gene_ID", all.x = TRUE)
    final_score_data[, Gene_ID := HUMAN_ORTHOLOG_SYMBOL]
    final_score_data$HUMAN_ORTHOLOG_SYMBOL <- NULL
    human_score <- final_score_data[!is.na(Gene_ID)]
    # Return the final score data with human gene names as rownames
    return(human_score)
}


# Function to read expression data
read_expression_data <- function(data_file, metadata) {
  data <- data.frame(fread(data_file, sep = '\t', header = TRUE, check.names=FALSE), check.names=FALSE)
  rownames(data) <- as.character(data$Gene_ID)
  data$Gene_ID <- NULL
  data <- data[, colnames(data) %in% metadata$Sample]
  return(data)
}

# Function to remove low variance genes
remove_low_variance_genes <- function(data) {
  gene_expression_variance <- apply(data, 1, var, na.rm = TRUE)
  variance_threshold <- quantile(gene_expression_variance, 0.25)  # Remove 25% of least variable genes
  high_variance_genes <- rownames(data)[gene_expression_variance >= variance_threshold]
  data <- data[high_variance_genes,]
  return(data)
}

# Function to compute the Wilcoxon test (parallelized)
compute_wilcoxon_test <- function(data, metadata, conditions, num_threads) {
  # Parallel Wilcoxon test for each condition (Test)
  pvalue_list <- pbmclapply(conditions, function(i) {
    # Get the sample IDs for the current condition (Test)
    samples_cols <- metadata$Sample[metadata$Group == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    if (length(samples_cols) > 1) {
      # Get control sample IDs 
      control_samples <- metadata$Sample[metadata$Group == 'control']
      control_samples <- control_samples[control_samples %in% colnames(data)]
    
      if (length(control_samples) > 1) {  # Avoid empty selection
        # Combine control and test samples
        test_data <- data[, c(control_samples, samples_cols)]
        
        # Run Wilcoxon test for each gene (row) in the data
        test_pvalues <- apply(test_data, 1, function(x) {
          wilcox.test(x[control_samples], x[samples_cols], exact = FALSE)$p.value
        })
        
        # Return a list containing p-values and condition
        return(list(pvalue = test_pvalues, condition = i))
      }
    }
    
    # Return NULL if no valid samples are found
    return(NULL)
  }, mc.cores = num_threads)

  # Remove NULL values from pvalue_list
  pvalue_list <- pvalue_list[!sapply(pvalue_list, is.null)]

  # Extract the p-values and conditions
  pvalue_data <- do.call(cbind, lapply(pvalue_list, function(x) x$pvalue))
  conditions_to_keep <- sapply(pvalue_list, function(x) x$condition)

  # Convert the result into a data frame and handle naming
  pvalue_data <- as.data.frame(pvalue_data, check.names = FALSE)
  colnames(pvalue_data) <- conditions_to_keep

  return(pvalue_data)
}

# Function to adjust p-values
adjust_p_values <- function(pvalue_data) {
  adjusted_pvalues <- apply(pvalue_data, 2, function(x) p.adjust(x, method = "BH"))
  adjusted_pvalue_data <- as.data.frame(adjusted_pvalues, check.names=FALSE)
  colnames(adjusted_pvalue_data) <- colnames(pvalue_data)
  return(adjusted_pvalue_data)
}

# Function to compute the Z-score matrix (without time considerations)
compute_z_score_matrix <- function(data, metadata, drug, num_threads) {
  control_list <- list()
  
  # Step 1: Compute the control statistics (no time-based separation)
  control_samples <- metadata$Sample[metadata$Group == 'control']
  control_samples <- control_samples[control_samples %in% colnames(data)]
  if (length(control_samples) > 1) {
    control_data <- data[, control_samples]
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)
    
    control_mean[control_mean < 1e-6] <- 1e-6
    control_sd[control_sd < 1e-6] <- 1e-6  # Avoid division by zero

    control_list[['control']] <- list(Mean = setNames(control_mean, rownames(data)), 
                                      Sd = setNames(control_sd, rownames(data)))
  }

  # Step 2: Parallel computation of Z-scores (without time)
  conditions_to_keep <- unique(metadata$Group)  # Get unique conditions from metadata
  
  z_score_list <- pbmclapply(conditions_to_keep, function(i) {
    # Get the sample IDs for the current condition (Test)
    samples_cols <- metadata$Sample[metadata$Group == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    
    if(length(samples_cols) > 1) {
      # Get the control statistics (without time, just using the control mean and sd)
      if (!is.null(control_list[['control']])) {
        control_mean <- control_list[['control']]$Mean
        control_sd <- control_list[['control']]$Sd
        
        # Compute the mean expression for the test samples
        case_mean <- rowMeans(data[, samples_cols], na.rm = TRUE)
        
        # Compute Z-scores
        z_scores <- (case_mean - control_mean) / control_sd
        
        # Return both the Z-scores and the condition name
        return(list(z_scores = z_scores, condition = i))
      }
    }
    return(NULL)
  }, mc.cores = num_threads)

  # Remove NULL results (in case there were no valid conditions)
  z_score_list <- z_score_list[!sapply(z_score_list, is.null)]
  
  # Extract Z-scores and conditions from the list
  z_score_data <- do.call(cbind, lapply(z_score_list, function(x) x$z_scores))
  conditions_to_keep <- sapply(z_score_list, function(x) x$condition)

  # Convert the result into a data frame and handle naming
  z_score_data <- as.data.frame(z_score_data, check.names = FALSE)
  colnames(z_score_data) <- conditions_to_keep
  
  return(z_score_data)
}




# Main function to process the data and save the result
process_lincs_data <- function(data_file, metadata_file, output_file1, output_file2, num_threads) {
  # Step 1: Read and filter metadata
  metadata <- read.table(metadata_file, sep = '\t', header = TRUE)
  
  # Step 2: Read the data and filter low variance genes
  data <- read_expression_data(data_file, metadata)
  data <- remove_low_variance_genes(data)
  
  # Step 3: Compute the Wilcoxon test p-values (parallelized)
  conditions <- unique(metadata$Group)
  pvalue_data <- compute_wilcoxon_test(data, metadata, conditions, num_threads)

  # Step 4: Adjust p-values using BH correction
  adjusted_pvalue_data <- adjust_p_values(pvalue_data)
  
  # Step 5: Compute the z-score matrix
  drug <- unique(metadata$Group)
  z_score_data <- compute_z_score_matrix(data, metadata, drug, num_threads)
  

    # Step 6: Compute the final score matrices
    final_pval_score <- sign(z_score_data) * -log10(pvalue_data)
    final_padj_score <- sign(z_score_data) * -log10(adjusted_pvalue_data)

    # Define the threshold for significance
    score_threshold <- 1.3  # This corresponds to abs(-log10(p-value)) >= 1.3, which is p-value <= 0.05

    # Filter columns based on absolute score >= 1.3 (significant)
    significant_pval_columns <- colnames(final_pval_score)[apply(abs(final_pval_score) >= score_threshold, 2, any)]
    significant_padj_columns <- colnames(final_padj_score)[apply(abs(final_padj_score) >= score_threshold, 2, any)]

    # Ensure that we only keep columns that exist in the final score matrices
    significant_pval_columns <- significant_pval_columns[significant_pval_columns %in% colnames(final_pval_score)]
    significant_padj_columns <- significant_padj_columns[significant_padj_columns %in% colnames(final_padj_score)]

    # Keep only significant columns for p-values and adjusted p-values
    final_pval_score_significant <- final_pval_score[, significant_pval_columns, drop = FALSE]
    final_padj_score_significant <- final_padj_score[, significant_padj_columns, drop = FALSE]

    # Remove those genes from the p-value score data
    final_pval_score_significant <- final_pval_score_significant[!(rownames(final_pval_score_significant) %in% genes_to_remove), ]

    # Remove the same genes from the adjusted p-value score data
    final_padj_score_significant <- final_padj_score_significant[!(rownames(final_padj_score_significant) %in% genes_to_remove), ]

    # Step 8: Convert gene IDs to human gene symbols
    final_pval_score <- convert_to_human_gene_name(final_pval_score_significant)
    final_padj_score <- convert_to_human_gene_name(final_padj_score_significant)

    # Step 9: Write output files
    write.csv(final_pval_score, output_file1)
    write.csv(final_padj_score, output_file2)

}

# Snakemake main function
compute_lincs_data <- function() {
  data_file <- snakemake@input[["data_file"]]  # Path to data file for this cell line
  metadata_file <- snakemake@input[["metadata_file"]]  # Path to metadata file
  output_file1 <- snakemake@output[["output_file"]]  # Output file for the unadjusted score matrix
  output_file2 <- snakemake@output[["output_file_2"]]  # Output file for the adjusted p-value matrix
  num_threads <- snakemake@threads  # Number of threads to use for parallelization
  
  # Process the data and compute results
  process_lincs_data(data_file, metadata_file, output_file1, output_file2, num_threads)
}

# Run the function when the script is executed
compute_lincs_data()
