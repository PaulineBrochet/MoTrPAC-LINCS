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
    final_score_data$Gene_ID <- rownames(final_score_data)
    gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
    setnames(gene_metadata, 'RAT_ENSEMBL_ID', 'Gene_ID')
    final_score_data <- left_join(final_score_data, gene_metadata)
    final_score_data$Gene_ID <- NULL
    colnames(final_score_data)[colnames(final_score_data) == 'HUMAN_ORTHOLOG_SYMBOL'] <- 'Gene_ID'
    human_score <- final_score_data[!is.na(final_score_data$Gene_ID),]
    # Return the final score data with human gene names as rownames
    return(human_score)
}


# Function to read expression data
read_expression_data <- function(data_file, metadata) {
    data <- get(paste('TRNSCRPT_', data_file, '_NORM_DATA', sep = ''))
    data$feature <- data$tissue <- data$assay <- NULL
    colnames(data)[colnames(data) == 'feature_ID'] <- 'Gene_ID'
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
compute_wilcoxon_test <- function(data, metadata, num_threads) {
  timepoints <- c("1w", "2w", "4w", "8w")
  sexes <- c("male", "female")

  results <- pbmclapply(sexes, function(sex) {
    sex_results <- list()
    
    for (timepoint in timepoints) {
      print(paste("Processing Wilcoxon test for:", timepoint, "Sex:", sex))
      
      # Select test (timepoint) and control (same sex) samples
      control_samples <- metadata$Sample[metadata$Sex == sex & metadata$Group == "control"]
      case_samples <- metadata$Sample[metadata$Sex == sex & metadata$Group == timepoint]
      
      # Ensure samples exist
      control_samples <- control_samples[control_samples %in% colnames(data)]
      case_samples <- case_samples[case_samples %in% colnames(data)]
      
      print(paste("Found", length(case_samples), "samples in", timepoint, "for sex", sex))
      print(paste("Found", length(control_samples), "control samples for sex", sex))

      if (length(case_samples) > 1 & length(control_samples) > 1) {  
        test_pvalues <- apply(data, 1, function(x) {
          wilcox.test(as.numeric(x[control_samples]), as.numeric(x[case_samples]), exact = FALSE)$p.value
        })
        
        sex_results[[paste(timepoint, sex, sep = "_")]] <- test_pvalues
      }
    }
    
    return(sex_results)
  }, mc.cores = num_threads)

  # Merge results into a single dataframe
  pvalue_data <- do.call(cbind, unlist(results, recursive = FALSE))
  rownames(pvalue_data) <- data$Gene_ID  # Preserve gene names

  return(as.data.frame(pvalue_data, check.names = FALSE))
}


# Function to adjust p-values
adjust_p_values <- function(pvalue_data) {
  adjusted_pvalues <- apply(pvalue_data, 2, function(x) p.adjust(x, method = "BH"))
  adjusted_pvalue_data <- as.data.frame(adjusted_pvalues, check.names=FALSE)
  colnames(adjusted_pvalue_data) <- colnames(pvalue_data)
  return(adjusted_pvalue_data)
}


# Step 2: Parallel computation of Z-scores (sex-specific)
compute_z_score_matrix <- function(data, metadata, num_threads) {
  timepoints <- c("1w", "2w", "4w", "8w")
  sexes <- c("male", "female")

  control_list <- list()

  # Compute control statistics per sex
  for (sex in sexes) {
    control_samples <- metadata$Sample[metadata$Sex == sex & metadata$Group == "control"]
    control_samples <- control_samples[control_samples %in% colnames(data)]
    
    print(paste("Processing control statistics for sex:", sex, "Found", length(control_samples), "control samples."))

    if (length(control_samples) > 1) {
      control_data <- data[, control_samples]
      control_mean <- rowMeans(control_data, na.rm = TRUE)
      control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

      # Avoid division by zero
      control_sd[control_sd < 1e-6] <- 1e-6 

      control_list[[sex]] <- list(Mean = control_mean, Sd = control_sd)
    }
  }

  z_score_results <- pbmclapply(sexes, function(sex) {
    sex_z_scores <- list()
    
    for (timepoint in timepoints) {
      print(paste("Processing Z-score for:", timepoint, "Sex:", sex))

      case_samples <- metadata$Sample[metadata$Sex == sex & metadata$Group == timepoint]
      case_samples <- case_samples[case_samples %in% colnames(data)]

      print(paste("Found", length(case_samples), "samples in", timepoint, "for sex", sex))

      if (length(case_samples) > 1 && !is.null(control_list[[sex]])) {
        control_mean <- control_list[[sex]]$Mean
        control_sd <- control_list[[sex]]$Sd

        case_mean <- rowMeans(data[, case_samples], na.rm = TRUE)
        z_scores <- (case_mean - control_mean) / control_sd

        sex_z_scores[[paste(timepoint, sex, sep = "_")]] <- z_scores
      }
    }
    
    return(sex_z_scores)
  }, mc.cores = num_threads)

  # Merge results into a single dataframe
  z_score_data <- do.call(cbind, unlist(z_score_results, recursive = FALSE))
  rownames(z_score_data) <- data$Gene_ID

  return(as.data.frame(z_score_data, check.names = FALSE))
}





# Main function to process the data and save the result
process_lincs_data <- function(data_file, metadata_file, output_file1, output_file2, num_threads) {

  metadata <- unique(PHENO[, c('viallabel', 'sex', 'group')])
  colnames(metadata) <- c('Sample', 'Sex', 'Group')

  data <- read_expression_data(data_file, metadata)
  metadata <- metadata[metadata$Sample %in% colnames(data),]
  data <- remove_low_variance_genes(data)

  conditions <- unique(metadata$Group)
  sexes <- unique(metadata$Sex)
    print(head(data[,1:5]))
  # Compute Wilcoxon test p-values per sex per condition
  pvalue_data <- compute_wilcoxon_test(data, metadata, num_threads)
    print(head(pvalue_data))
  # Adjust p-values
  adjusted_pvalue_data <- adjust_p_values(pvalue_data)

  # Compute Z-score matrix per sex per condition
  z_score_data <- compute_z_score_matrix(data, metadata, num_threads)
    print(head(z_score_data))


  # Step 6: Compute the final score matrices
  final_pval_score <- sign(z_score_data) * -log10(pvalue_data)
  final_padj_score <- sign(z_score_data) * -log10(adjusted_pvalue_data)
    print(head(final_pval_score[,1:5]))
  # Define the threshold for significance
  score_threshold <- 1.3  # This corresponds to abs(-log10(p-value)) >= 1.3, which is p-value <= 0.05

  # Filter columns based on absolute score >= 1.3 (significant)
  significant_pval_columns <- colnames(final_pval_score)[apply(abs(final_pval_score) >= score_threshold, 2, any)]
  significant_padj_columns <- colnames(final_padj_score)[apply(abs(final_padj_score) >= score_threshold, 2, any)]

print(significant_pval_columns)
  # Ensure that we only keep columns that exist in the final score matrices
  significant_pval_columns <- significant_pval_columns[significant_pval_columns %in% colnames(final_pval_score)]
  significant_padj_columns <- significant_padj_columns[significant_padj_columns %in% colnames(final_padj_score)]

  # Keep only significant columns for p-values and adjusted p-values
  final_pval_score_significant <- final_pval_score[, significant_pval_columns, drop = FALSE]
  final_padj_score_significant <- final_padj_score[, significant_padj_columns, drop = FALSE]

  # Step 8: Convert gene IDs to human gene symbols
  final_pval_score <- convert_to_human_gene_name(final_pval_score_significant)
  final_padj_score <- convert_to_human_gene_name(final_padj_score_significant)

  # Step 9: Write output files
  write.csv(final_pval_score, output_file1, row.names=FALSE)
  write.csv(final_padj_score, output_file2, row.names=FALSE)
}

# Snakemake main function
compute_lincs_data <- function() {
  data_file <- snakemake@params[["tissue"]]  # Path to data file for this cell line
  output_file1 <- snakemake@output[["output_file"]]  # Output file for the unadjusted score matrix
  output_file2 <- snakemake@output[["output_file_2"]]  # Output file for the adjusted p-value matrix
  num_threads <- snakemake@threads  # Number of threads to use for parallelization
  
  # Process the data and compute results
  process_lincs_data(data_file, metadata_file, output_file1, output_file2, num_threads)
}

# Run the function when the script is executed
compute_lincs_data()
