compute_global_zscore_per_group <- function(metadata, expression_data, name_covariable) {
  # Ensure the sample IDs match between metadata and expression data
  common_ids <- intersect(metadata$ID, colnames(expression_data))
  
  # Filter both datasets to include only the common IDs
  metadata_filtered <- metadata[metadata$ID %in% common_ids, ]
  expression_filtered <- expression_data[, common_ids]
  
  # Identify control (covariable 0) and treated samples
  control_samples <- metadata_filtered$ID[metadata_filtered$Covariable == 0]
  list_covariable <- unique(metadata_filtered$Covariable)
  list_covariable <- list_covariable[list_covariable != 0]  # Exclude control
  
  # Compute control mean and SD (per gene)
  control_data <- expression_filtered[, control_samples, drop = FALSE]
  control_mean <- rowMeans(control_data, na.rm = TRUE)
  control_sd <- apply(control_data, 1, sd, na.rm = TRUE)
  
  # Initialize matrix to store Z-scores for treated covs
  zscore_matrix <- matrix(NA, nrow = nrow(expression_filtered), ncol = length(list_covariable))
  rownames(zscore_matrix) <- rownames(expression_filtered)
  colnames(zscore_matrix) <- paste0(name_covariable, "_", list_covariable)
  
  # Compute Z-scores for each treated covariable
  for (cov in list_covariable) {
    cov_samples <- metadata_filtered$ID[metadata_filtered$Covariable == cov]
    cov_data <- expression_filtered[, cov_samples, drop = FALSE]
    cov_mean <- rowMeans(cov_data, na.rm = TRUE)
    
    # Z-score calculation: (cov Mean - Control Mean) / Control SD
    zscore_matrix[, paste0(name_covariable, "_", cov)] <- (cov_mean - control_mean) / control_sd
  }
  
  return(zscore_matrix)
}

# Function to compute Spearman correlations, heatmap, and pairwise dataframe
compute_spearman_correlation <- function(df1, df2) {
  # Ensure common genes
  common_genes <- intersect(rownames(df1), rownames(df2))
  df1 <- df1[common_genes, , drop = FALSE]
  df2 <- df2[common_genes, , drop = FALSE]
  
  # Initialize matrices to store correlations and p-values
  correlation_matrix <- matrix(NA, ncol = ncol(df2), nrow = ncol(df1))
  pvalue_matrix <- matrix(NA, ncol = ncol(df2), nrow = ncol(df1))
  
  colnames(correlation_matrix) <- colnames(df2)
  rownames(correlation_matrix) <- colnames(df1)
  colnames(pvalue_matrix) <- colnames(df2)
  rownames(pvalue_matrix) <- colnames(df1)
  
  # Compute pairwise Spearman correlations
  pairwise_results <- data.frame(Data1 = character(), Data2 = character(),
                                 Correlation = numeric(), Pvalue = numeric(),
                                 Adjusted_Pvalue = numeric(), stringsAsFactors = FALSE)
  
  for (i in colnames(df1)) {
    for (j in colnames(df2)) {
      cor_test <- cor.test(df1[, i], df2[, j], method = "spearman")
      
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
  
  # Heatmap using ggplot2
  correlation_melted <- melt(correlation_matrix)
  colnames(correlation_melted) <- c("MoTrPAC", "LINCS", "Correlation")
  
  heatmap_plot <- ggplot(correlation_melted, aes(x = LINCS, y = MoTrPAC, fill = Correlation)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    theme_minimal() +
    labs(x = "Drug dose", y = "Weeks of physical exercise") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Return both the plot and the pairwise dataframe
  return(list(Heatmap = heatmap_plot, Pairwise_Results = pairwise_results))
}


compute_signed_ks_test <- function(df1, df2) {
  common_genes <- intersect(rownames(df1), rownames(df2))
  df1 <- df1[common_genes, , drop = FALSE]
  df2 <- df2[common_genes, , drop = FALSE]
  
  signed_ks_matrix <- matrix(NA, ncol = ncol(df2), nrow = ncol(df1))
  pvalue_matrix <- matrix(NA, ncol = ncol(df2), nrow = ncol(df1))
  
  colnames(signed_ks_matrix) <- colnames(df2)
  rownames(signed_ks_matrix) <- colnames(df1)
  colnames(pvalue_matrix) <- colnames(df2)
  rownames(pvalue_matrix) <- colnames(df1)
  
  pairwise_results <- data.frame(Data1 = character(), Data2 = character(),
                                 Signed_KS_Statistic = numeric(), Pvalue = numeric(),
                                 Adjusted_Pvalue = numeric(), stringsAsFactors = FALSE)
  
  for (i in colnames(df1)) {
    for (j in colnames(df2)) {
      ks_test <- ks.test(df1[, i], df2[, j])
      sign_direction <- sign(median(df1[, i], na.rm = TRUE) - median(df2[, j], na.rm = TRUE))
      signed_ks_statistic <- sign_direction * ks_test$statistic
      
      signed_ks_matrix[i, j] <- signed_ks_statistic
      pvalue_matrix[i, j] <- ks_test$p.value
      
      pairwise_results <- rbind(pairwise_results, data.frame(
        Data1 = i,
        Data2 = j,
        Signed_KS_Statistic = signed_ks_statistic,
        Pvalue = ks_test$p.value
      ))
    }
  }
  
  pairwise_results$Adjusted_Pvalue <- p.adjust(pairwise_results$Pvalue, method = "BH")
  
  # Heatmap visualization with custom color scale
  library(ggplot2)
  library(reshape2)
  
  signed_ks_melted <- melt(signed_ks_matrix)
  colnames(signed_ks_melted) <- c("MoTrPAC", "LINCS", "Signed_KS_Statistic")
  
  heatmap_plot <- ggplot(signed_ks_melted, aes(x = LINCS, y = MoTrPAC, fill = Signed_KS_Statistic)) +
    geom_tile(color = "white") +
    # Custom color gradient: strong differences = white, similar = blue/red
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                         midpoint = 0, limits = c(-1, 1), 
                         name = "Signed KS Statistic") +
    theme_minimal() +
    labs(title = "Signed KS Test: MoTrPAC vs LINCS",
         x = "LINCS Drug Doses", y = "MoTrPAC Timepoints") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())
  
  return(list(Heatmap = heatmap_plot, Pairwise_Results = pairwise_results))
}


