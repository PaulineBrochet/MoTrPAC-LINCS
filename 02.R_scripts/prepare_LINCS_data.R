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
    print(head(data[,1:5]))
  gene_expression_variance <- apply(data, 1, var, na.rm = TRUE)
  print('gene_expr_var')
  print(head(gene_expression_variance))
  variance_threshold <- quantile(gene_expression_variance, 0.25)  # Remove 25% of least variable genes
  high_variance_genes <- rownames(data)[gene_expression_variance >= variance_threshold]
  data <- data[high_variance_genes,]
  print('variance')
  print(head(data[,1:5]))
  return(data)
}

# Function to compute the Wilcoxon test (parallelized)
compute_wilcoxon_test <- function(data, metadata, conditions) {
  pvalue_list <- pbmclapply(conditions, function(i) {
    samples_cols <- metadata$sample_id[metadata$Test == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    
    if(length(samples_cols) > 1) {
      time <- unique(metadata$pert_itime[metadata$Test == i])
      control_samples <- metadata$sample_id[metadata$pert_id == 'DMSO' & metadata$pert_itime == time]
      control_samples <- control_samples[control_samples %in% colnames(data)]
    
      if (length(control_samples) > 0) {  # Avoid empty selection
        test_data <- data[, c(control_samples, samples_cols)]
        test <- apply(test_data, 1, function(x) wilcox.test(x[control_samples], x[samples_cols], exact = FALSE)$p.value)
        return(test)
      }
    }
    return(NULL)
  }, mc.cores = snakemake@threads)
  
  pvalue_data <- as.data.frame(pvalue_list, check.names = FALSE)
  print('pvalue_data')
  print(head(pvalue_data[,1:5]))
  return(pvalue_data)
}

# Function to adjust p-values
adjust_p_values <- function(pvalue_data) {
  adjusted_pvalues <- apply(pvalue_data, 2, function(x) p.adjust(x, method = "BH"))
  adjusted_pvalue_data <- as.data.frame(adjusted_pvalues, check.names=FALSE)
  print('adjusted_pvalue_data')
  print(head(adjusted_pvalue_data[,1:5]))
  return(adjusted_pvalue_data)
}

# Function to compute the z-score matrix
compute_z_score_matrix <- function(data, metadata, control_time) {
  control_list <- list()
  
  for(i in unique(control_time)){
    control_samples <- metadata$sample_id[metadata$pert_id == 'DMSO' & metadata$pert_itime == i]
    control_samples <- control_samples[control_samples %in% colnames(data)]
    
    if (length(control_samples) > 0) {  # Avoid empty selection
      control_data <- data[, control_samples]
      control_mean <- rowMeans(control_data, na.rm = TRUE)
      control_sd <- apply(control_data, 1, sd, na.rm = TRUE)
      
      control_mean[control_mean < 1e-6] <- 1e-6
      control_sd[control_sd < 1e-6] <- 1e-6  # Avoid division by zero

      control_list[[paste('Time', i, sep = '_')]] <- list(Mean = setNames(control_mean, rownames(data)), 
                                                          Sd = setNames(control_sd, rownames(data)))
    }
  }
  
  z_score_list <- pbmclapply(conditions_to_keep, function(i) {
    samples_cols <- metadata$sample_id[metadata$Test == i]
    samples_cols <- samples_cols[samples_cols %in% colnames(data)]
    
    if(length(samples_cols) > 1){
      time <- unique(metadata$pert_itime[metadata$Test == i])
      if (!is.null(control_list[[paste('Time', time, sep = '_')]])) {
        control_mean <- control_list[[paste('Time', time, sep = '_')]]$Mean
        control_sd <- control_list[[paste('Time', time, sep = '_')]]$Sd
        case_mean <- rowMeans(data[, samples_cols], na.rm = TRUE)
        common_genes <- intersect(names(control_mean), names(case_mean))
        z_scores <- (case_mean[common_genes] - control_mean[common_genes]) / control_sd[common_genes]
        return(z_scores)
      }
    }
    return(NULL)
  }, mc.cores = snakemake@threads)
  
  z_score_data <- as.data.frame(z_score_list, check.names = FALSE)
  print('z_score_data')
  print(head(z_score_data[,1:5]))
  return(z_score_data)
}

# Main function to process the data and save the result
process_lincs_data <- function(cell_line, data_file, metadata_file, output_file1, output_file2, num_threads) {
  # Step 1: Read and filter metadata
  metadata <- process_metadata(metadata_file, cell_line)
  
  # Step 2: Read the data and filter low variance genes
  data <- read_expression_data(data_file, metadata)
  print('read data')
  print(head(data[,1:5]))
  data <- remove_low_variance_genes(data)
  
  # Step 3: Compute the Wilcoxon test p-values (parallelized)
  conditions <- unique(metadata$Test)
  pvalue_data <- compute_wilcoxon_test(data, metadata, conditions)
  
  # Step 4: Adjust p-values using BH correction
  adjusted_pvalue_data <- adjust_p_values(pvalue_data)
  
  # Step 5: Compute the z-score matrix
  control_time <- unique(metadata$pert_itime)
  z_score_data <- compute_z_score_matrix(data, metadata, control_time)
  
  # Step 6: Compute the final score matrices
  final_pval_score <- sign(z_score_data) * -log10(pvalue_data)
  final_padj_score <- sign(z_score_data) * -log10(adjusted_pvalue_data)
  
  # Step 7: Convert gene IDs to human gene symbols
  final_pval_score <- convert_to_human_gene_name(final_pval_score)
  final_padj_score <- convert_to_human_gene_name(final_padj_score)
  
  # Step 8: Write output files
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
