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

