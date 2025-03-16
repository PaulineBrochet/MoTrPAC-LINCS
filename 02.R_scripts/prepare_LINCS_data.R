# Load necessary libraries
library(data.table)
library(dplyr)
library(purrr)
library(tools)
library(pbmcapply)  # For parallelization

# Function to convert gene IDs to human gene names
convert_to_human_gene_name <- function(final_score_data) {
    # Read the gene metadata file containing gene IDs and corresponding gene symbols
    gene_metadata <- fread('../../00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt', sep = '\t', header = TRUE)
    gene_metadata$gene_id <- as.character(gene_metadata$gene_id)  # Ensure gene_id is in character format

    # Add gene_id to final_score_data
    final_score_data$gene_id <- rownames(final_score_data)

    # Merge the score data with the gene metadata using left join on 'gene_id'
    lincs_score <- left_join(final_score_data, gene_metadata[, c('gene_id', 'gene_symbol')], by = "gene_id")

    # Remove rows where gene_symbol is empty or missing
    lincs_score <- lincs_score[lincs_score$gene_symbol != '', ]

    # Set gene_symbol as rownames and remove the unnecessary columns
    rownames(lincs_score) <- lincs_score$gene_symbol
    lincs_score$gene_symbol <- NULL
    lincs_score$gene_id <- NULL

    # Return the final score data with human gene names as rownames
    return(lincs_score)
}

# Function to read and filter metadata
process_metadata <- function(metadata_file, cell_line) {
  metadata <- fread(metadata_file, sep = '\t', header = TRUE)
  metadata <- metadata[metadata$pert_type %in% c('ctl_vehicle', 'trt_cp'),]
  metadata <- metadata[metadata$cell_mfc_name == cell_line,]
  metadata <- metadata[metadata$qc_pass == 1,]
  
  filter_drug <- table(metadata$pert_id)
  filter_drug <- names(filter_drug[filter_drug > 1])  # Keep drugs with > 1 sample
  metadata <- metadata[metadata$pert_id %in% filter_drug,]
  metadata$Test <- paste(metadata$pert_id, metadata$pert_dose, metadata$pert_itime, sep = '_')
  
  return(metadata)
}

# Function to read expression data
read_expression_data <- function(data_file, metadata) {
  data <- data.frame(fread(data_file, sep = ',', header = TRUE, check.names=FALSE), check.names=FALSE)
  rownames(data) <- as.character(data$rid)
  data$rid <- NULL
  data <- data[, colnames(data) %in% metadata$sample_id]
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
    samples_cols <- metadata$sample_id[metadata$Test == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    if (length(samples_cols) > 1) {
      # Find the time for the current condition
      time <- unique(metadata$pert_itime[metadata$Test == i])
      
      # Get control sample IDs based on pert_id and pert_itime
      control_samples <- metadata$sample_id[metadata$pert_id == 'DMSO' & metadata$pert_itime == time]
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

# Function to compute the Z-score matrix
compute_z_score_matrix <- function(data, metadata, control_time, num_threads) {
  control_list <- list()
  print(control_time)
  # Step 1: Compute the control statistics per time point
  for(i in unique(control_time)) {
    control_samples <- metadata$sample_id[metadata$pert_id == 'DMSO' & metadata$pert_itime == i]
    control_samples <- control_samples[control_samples %in% colnames(data)]
    print(head(control_samples))
    if (length(control_samples) > 0) {
      control_data <- data[, control_samples]
      print(head(control_data[,1:5]))
      print(sum(is.na(control_data)))
      control_mean <- rowMeans(control_data, na.rm = TRUE)
      control_sd <- apply(control_data, 1, sd, na.rm = TRUE)
      
      control_mean[control_mean < 1e-6] <- 1e-6
      control_sd[control_sd < 1e-6] <- 1e-6  # Avoid division by zero

      control_list[[paste('Time', i, sep = '_')]] <- list(Mean = setNames(control_mean, rownames(data)), 
                                                          Sd = setNames(control_sd, rownames(data)))
    }
  }
  print(length(control_list))
  print(head(control_list[[1]]))
  # Step 2: Parallel computation of Z-scores
  conditions_to_keep <- unique(metadata$Test)  # Get unique conditions from metadata
  
  z_score_list <- pbmclapply(conditions_to_keep, function(i) {
    # Get the sample IDs for the current condition (Test)
    samples_cols <- metadata$sample_id[metadata$Test == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    
    if(length(samples_cols) > 1) {
      # Find the time for the current condition
      time <- unique(metadata$pert_itime[metadata$Test == i])
      print(time)
      
      # Get the control statistics for the current time
      if (!is.null(control_list[[paste('Time', time, sep = '_')]])) {
        control_mean <- control_list[[paste('Time', time, sep = '_')]]$Mean
        control_sd <- control_list[[paste('Time', time, sep = '_')]]$Sd
        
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
process_lincs_data <- function(cell_line, data_file, metadata_file, output_file1, output_file2, num_threads) {
  # Step 1: Read and filter metadata
  metadata <- process_metadata(metadata_file, cell_line)
  
  # Step 2: Read the data and filter low variance genes
  data <- read_expression_data(data_file, metadata)
  data <- remove_low_variance_genes(data)
  
  # Step 3: Compute the Wilcoxon test p-values (parallelized)
  conditions <- unique(metadata$Test)
  pvalue_data <- compute_wilcoxon_test(data, metadata, conditions, num_threads)

  # Step 4: Adjust p-values using BH correction
  adjusted_pvalue_data <- adjust_p_values(pvalue_data)
  
  # Step 5: Compute the z-score matrix
  control_time <- unique(metadata$pert_itime)
  z_score_data <- compute_z_score_matrix(data, metadata, control_time, num_threads)
  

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

    # Step 7: Remove genes significant in more than 50% of the columns in the p-value score matrix
    # Count how many columns each gene is significant (abs(score) >= 1.3)
    significant_genes_count <- apply(abs(final_pval_score_significant) >= score_threshold, 1, sum)

    # Identify genes that are significant in more than 50% of the columns
    genes_to_remove <- names(significant_genes_count)[significant_genes_count / ncol(final_pval_score_significant) > 0.5]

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
  cell_line <- snakemake@params[["lincs_raw"]]  # Get the cell line identifier from Snakemake parameters
  data_file <- snakemake@input[["data_file"]]  # Path to data file for this cell line
  metadata_file <- snakemake@input[["metadata_file"]]  # Path to metadata file
  output_file1 <- snakemake@output[["score_matrix"]]  # Output file for the unadjusted score matrix
  output_file2 <- snakemake@output[["adjusted_pvalue_matrix"]]  # Output file for the adjusted p-value matrix
  num_threads <- snakemake@threads  # Number of threads to use for parallelization
  
  # Process the data and compute results
  process_lincs_data(cell_line, data_file, metadata_file, output_file1, output_file2, num_threads)
}

# Run the function when the script is executed
compute_lincs_data()
