# Function to select soft-thresholding power
select_power <- function(data, threshold = 0.85, powers = 1:20) {
  sft <- pickSoftThreshold(data, powerVector = powers, verbose = 0)
  fit_indices <- sft$fitIndices
  selected_power <- fit_indices$Power[which(fit_indices[, "SFT.R.sq"] > threshold)[1]]

  if (is.na(selected_power)) {
    selected_power <- max(powers)
    message("No power reached the threshold. Using the maximum power: ", selected_power)
  } else {
    message("Selected power based on scale-free topology fit: ", selected_power)
  }
  return(selected_power)
}

# Function to compute WGCNA network
compute_wgcna <- function(data, cor_type = "pearson", power, n_cores, mergeCutHeight) {
  net <- blockwiseModules(
    data,
    power = power,
    TOMType = "signed",
    corType = cor_type,
    minModuleSize = 20,
    mergeCutHeight = mergeCutHeight,
    numericLabels = FALSE,
    pamRespectsDendro = TRUE,
    verbose = 3,
    nThreads = n_cores
  )
  return(net)
}

# Function to analyze module-trait relationships
analyze_modules <- function(norm_data, metadata, colors, gene_metadata = NULL) {
  MEs <- moduleEigengenes(norm_data, colors)$eigengenes
  MEs <- orderMEs(MEs)
  MEs$ID <- rownames(MEs)
  MEs <- left_join(MEs, metadata, by = "ID")

  mME <- MEs %>%
    pivot_longer(cols = starts_with("ME"), names_to = "module", values_to = "value") %>%
    mutate(module = gsub("ME", "", module)) %>%
    filter(module != "grey")  # Exclude grey module

  # Linear and Quadratic Regression for numeric Covariable
  module_stats <- mME %>%
    group_by(module) %>%
    summarise(
      linear_p_value = tryCatch({
        summary(lm(value ~ as.numeric(Covariable)))$coefficients[2, 4]
      }, error = function(e) NA),

      linear_effect_size = tryCatch({
        as.numeric(coef(lm(value ~ as.numeric(Covariable)))[2])
      }, error = function(e) NA),

      quadratic_p_value = tryCatch({
        summary(lm(value ~ poly(as.numeric(Covariable), 2)))$coefficients[3, 4]
      }, error = function(e) NA),

      quadratic_effect_size = tryCatch({
        as.numeric(coef(lm(value ~ poly(as.numeric(Covariable), 2)))[3])
      }, error = function(e) NA)
    )

  # Adjust p-values for multiple testing
  module_stats$adj_linear_p_value <- p.adjust(module_stats$linear_p_value, method = "BH")
  module_stats$adj_quadratic_p_value <- p.adjust(module_stats$quadratic_p_value, method = "BH")

  # Identify significant modules (linear or quadratic)
  significant_modules <- module_stats %>%
    filter((!is.na(adj_linear_p_value) & adj_linear_p_value <= 0.05) |
             (!is.na(adj_quadratic_p_value) & adj_quadratic_p_value <= 0.05))


  # Generate ggplot visualization
  module_plot_data <- mME %>% filter(module %in% significant_modules$module)
  module_plot_data <- module_plot_data[order(module_plot_data$Covariable),]
  color_plot <- unique(module_plot_data$module)
  names(color_plot) <- unique(module_plot_data$module)
  module_plot_data$Covariable <- factor(as.character(module_plot_data$Covariable), levels = as.character(sort(unique(module_plot_data$Covariable))))
  module_plot <- ggplot(module_plot_data,
                        aes(x = Covariable, y = value, fill = module)) +
    geom_boxplot() +
    facet_wrap(~ module, scales = "free_y") +
    scale_fill_manual(values = color_plot) +
    theme_minimal() +
    labs(title = "Significant modules associated with covariable",
         x = "Covariable", y = "Module Eigengene Value")

  # Count gene types per module if gene_metadata is provided
  if (!is.null(gene_metadata)) {
    gene_to_module <- data.frame(GeneID = names(colors), module = colors)
    gene_counts <- gene_to_module %>%
      left_join(gene_metadata, by = "GeneID") %>%
      group_by(module) %>%
      summarise(
        Motrpac_Genes = sum(Database == "MoTrPAC", na.rm = TRUE),
        LINCS_Genes = sum(Database == "LINCS", na.rm = TRUE),
        Both_Genes = sum(Database == "Both", na.rm = TRUE)
      )
  } else {
    gene_counts <- NULL
  }
  return(list(modules = significant_modules, eigengenes = mME, plot = module_plot, gene_counts = gene_counts))
}

# Function to compare modules between datasets using gene-gene correlation matrices and module preservation
analyze_modules <- function(norm_data, metadata, colors, gene_metadata = NULL, database) {
  MEs <- moduleEigengenes(norm_data, colors)$eigengenes
  MEs <- orderMEs(MEs)
  MEs$ID <- rownames(MEs)
  MEs <- left_join(MEs, metadata, by = "ID")

  mME <- MEs %>%
    pivot_longer(cols = starts_with("ME"), names_to = "module", values_to = "value") %>%
    mutate(module = gsub("ME", "", module)) %>%
    filter(module != "grey")  # Exclude grey module

  if(database == 'MoTrPAC'){
    # Linear and Quadratic Regression for numeric Covariable
    module_stats <- mME %>%
      group_by(module) %>%
      summarise(
        linear_p_value = tryCatch({
          summary(lm(value ~ as.numeric(Covariable)))$coefficients[2, 4]
        }, error = function(e) NA),

        linear_effect_size = tryCatch({
          as.numeric(coef(lm(value ~ as.numeric(Covariable)))[2])
        }, error = function(e) NA),

        quadratic_p_value = tryCatch({
          summary(lm(value ~ poly(as.numeric(Covariable), 2)))$coefficients[3, 4]
        }, error = function(e) NA),

        quadratic_effect_size = tryCatch({
          as.numeric(coef(lm(value ~ poly(as.numeric(Covariable), 2)))[3])
        }, error = function(e) NA)
      )

    # Adjust p-values for multiple testing
    module_stats$adj_linear_p_value <- p.adjust(module_stats$linear_p_value, method = "BH")
    module_stats$adj_quadratic_p_value <- p.adjust(module_stats$quadratic_p_value, method = "BH")

    # Identify significant modules (linear or quadratic)
    significant_modules <- module_stats %>%
      filter((!is.na(adj_linear_p_value) & adj_linear_p_value <= 0.05) |
              (!is.na(adj_quadratic_p_value) & adj_quadratic_p_value <= 0.05))
  }

  if(database == 'LINCS'){
    module_stats <- mME %>%
      group_by(module) %>%
      summarise(
        # Linear regression for dose-response trend
        linear_p_value = tryCatch({
          summary(lm(value ~ as.numeric(Covariable)))$coefficients[2, 4]
        }, error = function(e) NA),

        linear_effect_size = tryCatch({
          as.numeric(coef(lm(value ~ as.numeric(Covariable)))[2])
        }, error = function(e) NA),

        # Wilcoxon Test: Control (0) vs. All Drug Doses Combined
        wilcoxon_p_value = tryCatch({
          wilcox.test(value ~ (Covariable == 0))$p.value
        }, error = function(e) NA),

        # Pairwise Wilcoxon Tests: Control vs Each Dose
        min_pairwise_p_value = tryCatch({
          doses <- unique(Covariable[Covariable != 0])
          p_values <- sapply(doses, function(dose) {
            wilcox.test(value[Covariable == 0], value[Covariable == dose])$p.value
          })
          min(p_values, na.rm = TRUE)
        }, error = function(e) NA),

        # Median difference for effect size
        median_difference = tryCatch({
          abs(median(value[Covariable != 0]) - median(value[Covariable == 0]))
        }, error = function(e) NA)
      )

    # Adjust p-values for multiple testing
    module_stats$adj_linear_p_value <- p.adjust(module_stats$linear_p_value, method = "BH")
    module_stats$adj_wilcoxon_p_value <- p.adjust(module_stats$wilcoxon_p_value, method = "BH")
    module_stats$adj_min_pairwise_p_value <- p.adjust(module_stats$min_pairwise_p_value, method = "BH")

    # Identify significant modules
    significant_modules <- module_stats %>%
      filter((!is.na(adj_linear_p_value) & linear_p_value <= 0.05) |
            (!is.na(adj_wilcoxon_p_value) & wilcoxon_p_value <= 0.05) |
            (!is.na(adj_min_pairwise_p_value) & min_pairwise_p_value <= 0.05))

  }

  # Generate ggplot visualization
  module_plot_data <- mME %>% filter(module %in% significant_modules$module)
  module_plot_data <- module_plot_data[order(module_plot_data$Covariable),]
  color_plot <- unique(module_plot_data$module)
  names(color_plot) <- unique(module_plot_data$module)
  module_plot_data$Covariable <- factor(as.character(module_plot_data$Covariable), levels = as.character(sort(unique(module_plot_data$Covariable))))
  module_plot <- ggplot(module_plot_data,
                        aes(x = Covariable, y = value, fill = module)) +
    geom_boxplot() +
    facet_wrap(~ module, scales = "free_y") +
    scale_fill_manual(values = color_plot) +
    theme_minimal() +
    labs(title = "Significant modules associated with covariable",
         x = "Covariable", y = "Module Eigengene Value")


  # Count gene types per module if gene_metadata is provided
  if (!is.null(gene_metadata)) {
    gene_to_module <- data.frame(GeneID = colnames(norm_data), module = colors)
    gene_counts <- gene_to_module %>%
      left_join(gene_metadata, by = "GeneID") %>%
      group_by(module) %>%
      summarise(
        Motrpac_Genes = sum(Database == "MoTrPAC", na.rm = TRUE),
        LINCS_Genes = sum(Database == "LINCS", na.rm = TRUE),
        Both_Genes = sum(Database == "Both", na.rm = TRUE)
      )
  } else {
    gene_counts <- NULL
  }

  return(list(modules = module_stats, eigengenes = mME, plot = module_plot, gene_counts = gene_counts))
}

















# Function to compare modules between datasets using gene-gene correlation matrices and module preservation
compare_modules <- function(data1, data2, colors1, colors2, n_cores) {
  allowWGCNAThreads(nThreads = n_cores)

  modules1 <- unique(colors1)
  modules2 <- unique(colors2)

  results <- data.frame()

  # # Module Preservation Analysis
  # preservation <- modulePreservation(
  #   multiData = list(data1 = list(data = as.data.frame(data1)),
  #                    data2 = list(data = as.data.frame(data2))),
  #   multiColor = list(colors1, colors2),
  #   networkType = "signed",
  #   nPermutations = 200,
  #   referenceNetworks = 1,
  #   verbose = 3,
  #   parallelCalculation = TRUE
  # )

  # Z_summary <- preservation$preservation$Z$ref.data1$inColumnsAlsoPresentIn.data2

  # Adjusted Rand Index (ARI) for all common genes
  common_genes_all <- intersect(names(colors1), names(colors2))
  if (length(common_genes_all) >= 3) {
    ari_value_overall <- mclust::adjustedRandIndex(colors1[common_genes_all], colors2[common_genes_all])

  } else {
    ari_value_overall <- NA
  }

  for (mod1 in modules1) {
    genes1 <- names(colors1)[colors1 == mod1]

    for (mod2 in modules2) {
      genes2 <- names(colors2)[colors2 == mod2]
      common_genes <- intersect(genes1, genes2)
      common_genes_restricted <- intersect(common_genes, common_genes_all)

      ari_value_module_pair <- mclust::adjustedRandIndex(colors1[common_genes_restricted], colors2[common_genes_restricted])

      if (length(common_genes_restricted) >= 3) {  # Minimum number of genes for correlation
        cor_mat1_common <- cor(data1[, common_genes_restricted], method = "pearson")
        cor_mat2_common <- cor(data2[, common_genes_restricted], method = "pearson")

        # Compare correlation matrices
        cor_value <- cor(as.vector(cor_mat1_common), as.vector(cor_mat2_common), method = "pearson")
        p_value <- cor.test(as.vector(cor_mat1_common), as.vector(cor_mat2_common), method = "pearson")$p.value

        # Jaccard Index for module overlap (restricted to common genes)
        jaccard_index <- length(common_genes_restricted) / length(union(genes1[genes1 %in% common_genes_all], genes2[genes2 %in% common_genes_all]))

        # Fisher's Exact Test for overlap significance (restricted to common genes)
        contingency_table <- matrix(c(
          length(common_genes_restricted),                     # Overlap
          length(genes1) - length(common_genes_restricted),    # Unique to mod1
          length(genes2) - length(common_genes_restricted),    # Unique to mod2
          length(setdiff(common_genes_all, union(genes1, genes2))) # Neither
        ), nrow = 2)

        fisher_p <- fisher.test(contingency_table)$p.value

        # Gene Connectivity Preservation (kIN)
        if(ncol(data1[, common_genes_restricted]) >= 4 & ncol(data2[, common_genes_restricted]) >= 4){
          kIN1 <- softConnectivity(data1[, common_genes_restricted], type = 'signed')
          kIN2 <- softConnectivity(data2[, common_genes_restricted], type = 'signed')

          # kIN Correlation and p-value
          kIN_correlation <- cor(kIN1, kIN2, method = "pearson")
          kIN_p_value <- cor.test(kIN1, kIN2, method = "pearson")$p.value
        } else {
          kIN_correlation <- NA
          kIN_p_value <- NA
        }

        results <- rbind(results, data.frame(
          Module1 = mod1,
          Module2 = mod2,
          Correlation = cor_value,
          P_value = p_value,
          Jaccard_Index = jaccard_index,
          Fisher_P = fisher_p,
          Adjusted_Rand_Index_Overall = ari_value_overall,
          Adjusted_Rand_Index_Module = ari_value_module_pair,
          # Zsummary = ifelse(mod1 %in% rownames(Z_summary), Z_summary[mod1, "Zsummary.pres"], NA),
          # MedianRank = ifelse(mod1 %in% rownames(Z_summary), Z_summary[mod1, "medianRank.pres"], NA),
          Effect_type = ifelse(cor_value > 0, "Similar", "Opposite"),
          Connectivity_Correlation = kIN_correlation,
          Connectivity_P_value = kIN_p_value
        ))
      }
    }
  }

  return(results)
} 

