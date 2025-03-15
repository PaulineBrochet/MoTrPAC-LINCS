# Load necessary libraries
library(data.table)
library(dplyr)
library(purrr)
library(tools)
library(pbmcapply)  # For parallelization

# Function to read metadata
read_metadata <- function(metadata_file, cell_line) {
  metadata <- fread(metadata_file, sep = "\t", header = TRUE)
  metadata <- metadata[metadata$pert_type %in% c('ctl_vehicle', 'trt_cp'),]
  metadata <- metadata[metadata$cell_iname == cell_line,]
  metadata$Test <- paste(metadata$pert_id, metadata$pert_dose, metadata$pert_itime, sep = '_')
  return(metadata)
}

# Function to filter metadata for QC pass
filter_metadata <- function(metadata) {
  print(paste('Before filter:', length(unique(metadata$sample_id)), 'cells considered'))
  metadata <- metadata[metadata$qc_pass == 1, ]
  filter_drug <- table(metadata$pert_id)
  filter_drug <- names(filter_drug[filter_drug > 1])  # Keep drugs with > 1 sample
  metadata <- metadata[metadata$pert_id %in% filter_drug, ]
  print(paste('After filter:', length(unique(metadata$sample_id)), 'cells considered'))
  return(metadata)
}

# Function to read expression data
read_expression_data <- function(data_file, metadata) {
  data <- fread(data_file, sep = ',', header = TRUE, check.names=FALSE)
  rownames(data) <- data$rid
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

# Function to compute z-scores
compute_z_scores <- function(data, metadata, test_condition) {
  control_list <- list()
  
  # Find control samples for the given Test condition
  control_samples <- metadata$sample_id[metadata$Test == "ctl_vehicle" & metadata$pert_itime %in% unique(metadata$pert_itime[metadata$Test == test_condition])]
  control_samples <- control_samples[control_samples %in% colnames(data)]
  
  if (length(control_samples) > 0) {
    control_data <- data[, control_samples]
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)
    control_mean[control_mean < 1e-6] <- 1e-6
    control_sd[control_sd < 1e-6] <- 1e-6  # Avoid division by zero
    control_list[["control"]] <- list(Mean = setNames(control_mean, rownames(data)), Sd = setNames(control_sd, rownames(data)))
  }
  
  # Now compute z-scores for the given Test condition
  case_samples <- metadata$sample_id[metadata$Test == test_condition]
  case_samples <- case_samples[case_samples %in% colnames(data)]
  
  if (length(case_samples) > 1) {
    case_mean <- rowMeans(data[, case_samples], na.rm = TRUE)
    common_genes <- intersect(names(control_list[["control"]]$Mean), names(case_mean))
    z_scores <- (case_mean[common_genes] - control_list[["control"]]$Mean[common_genes]) / control_list[["control"]]$Sd[common_genes]
    return(z_scores)
  } else {
    return(NULL)
  }
}

# Function to adjust p-values
adjust_p_values <- function(pvalue_data) {
  adjusted_pvalues <- apply(pvalue_data, 2, function(x) p.adjust(x, method = "BH"))
  adjusted_pvalue_data <- as.data.frame(adjusted_pvalues, check.names = FALSE)
  return(adjusted_pvalue_data)
}

# Function to compute final score matrix
compute_final_score <- function(z_score_data_numeric, pvalue_data, adjusted_pvalue_data, use_adjusted = FALSE) {
  if (use_adjusted) {
    result_matrix <- sign(z_score_data_numeric) * -log10(adjusted_pvalue_data)
  } else {
    result_matrix <- sign(z_score_data_numeric) * -log10(pvalue_data)
  }
  final_score_data <- as.data.frame(result_matrix, check.names = FALSE)
  final_score_data[is.na(final_score_data)] <- 0
  return(final_score_data)
}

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

# Main function to process the data and save the result
process_lincs_data <- function(cell_line, data_file, metadata_file, output_file1, output_file2, num_threads) {
  # Step 1: Read and filter metadata
  metadata <- read_metadata(metadata_file, cell_line)
  metadata <- filter_metadata(metadata)
  
  # Step 2: Read the data and filter low variance genes
  data <- read_expression_data(data_file, metadata)
  data <- remove_low_variance_genes(data)
  
  # Step 3: Parallelize computation for each unique Test condition
  z_score_data_numeric <- pbmclapply(unique(metadata$Test), function(test_condition) {
    compute_z_scores(data, metadata, test_condition)
  }, mc.cores = num_threads)
  
  # Step 4: Compute p-values for all tests (using Wilcoxon test)
  pvalue_data <- lapply(z_score_data_numeric, function(z_scores) {
    if (!is.null(z_scores)) {
      wilcox.test(z_scores ~ metadata$pert_id)$p.value
    } else {
      return(NA)
    }
  })
  
  # Step 5: Adjust p-values
  adjusted_pvalue_data <- adjust_p_values(pvalue_data)
  
  # Step 6: Compute the final score matrices
  final_score_data_unadjusted <- compute_final_score(z_score_data_numeric, pvalue_data, adjusted_pvalue_data, use_adjusted = FALSE)
  final_score_data_adjusted <- compute_final_score(z_score_data_numeric, pvalue_data, adjusted_pvalue_data, use_adjusted = TRUE)
  
  # Step 7: Convert gene IDs to human gene symbols
  final_score_data_unadjusted <- convert_to_human_gene_name(final_score_data_unadjusted)
  final_score_data_adjusted <- convert_to_human_gene_name(final_score_data_adjusted)
  
  # Step 8: Write output files
  write.csv(final_score_data_unadjusted, output_file1)
  write.csv(final_score_data_adjusted, output_file2)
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
