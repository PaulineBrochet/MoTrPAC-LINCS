# Function to perform GSEA using Z-scores
perform_gsea_with_zscores <- function(motrpac_zscores, lincs_zscores, pvalue_cutoff = 0.05) {
  # Step 1: Perform GSEA for MoTrPAC
  motrpac_gsea_results <- list()
  for (motrpac_col in colnames(motrpac_zscores)) {
    # Use Z-scores directly as geneList
    gene_list <- motrpac_zscores[, motrpac_col]
    names(gene_list) <- rownames(motrpac_zscores)
    
    # Sort geneList in decreasing order of Z-scores
    gene_list <- sort(gene_list, decreasing = TRUE)
    
    # Run GSEA using Z-scores
    gsea_result <- suppressWarnings(fgsea(pathways=pathwaysH, stats = gene_list))

    motrpac_gsea_results[[motrpac_col]] <- gsea_result
  }
  
  # Step 2: Perform GSEA for LINCS
  lincs_gsea_results <- list()
  for (lincs_col in colnames(lincs_zscores)) {
    # Use Z-scores directly as geneList
    gene_list <- lincs_zscores[, lincs_col]
    names(gene_list) <- rownames(lincs_zscores)
    
    # Sort geneList in decreasing order of Z-scores
    gene_list <- sort(gene_list, decreasing = TRUE)
    
    # Run GSEA using Z-scores
    gsea_result <- suppressWarnings(fgsea(pathways=pathwaysH, stats = gene_list))

    lincs_gsea_results[[lincs_col]] <- gsea_result
  }
  
  return(list(MoTrPAC = motrpac_gsea_results, LINCS = lincs_gsea_results))
}


# Function to compare pathways between MoTrPAC and LINCS
# Function to compare pathways between MoTrPAC and LINCS (fgsea output)
compare_pathway_enrichment <- function(motrpac_results, lincs_results, n_top_pathways) {
  comparison_results <- data.frame()
  
  for (motrpac_timepoint in names(motrpac_results)) {
    motrpac_pathways <- data.frame(motrpac_results[[motrpac_timepoint]])
    # motrpac_pathways$DB <- sapply(strsplit(motrpac_pathways$pathway, '_'), `[`, 1)
    # motrpac_pathways$Process <- sapply(strsplit(motrpac_pathways$pathway, '_'), function(x) paste(x[-1], collapse = '_'))
    # motrpac_pathways <- motrpac_pathways[motrpac_pathways$DB %in% c('KEGG', 'REACTOME'),]
    # motrpac_pathways <- motrpac_pathways[order(motrpac_pathways$pval),]
    # motrpac_significant <- motrpac_pathways[1:min(n_top_pathways, nrow(motrpac_pathways)), ]
    # motrpac_significant <- motrpac_significant[motrpac_significant$pval <= 0.05,]
    motrpac_significant <- motrpac_pathways[motrpac_pathways$pval <= 0.05,]
    motrpac_significant <- motrpac_significant[order(motrpac_significant$pval),]
    motrpac_significant <- motrpac_significant[1:min(n_top_pathways, nrow(motrpac_significant)), ]

    for (lincs_dose in names(lincs_results)) {
      lincs_pathways <- data.frame(lincs_results[[lincs_dose]])
      # lincs_pathways$DB <- sapply(strsplit(lincs_pathways$pathway, '_'), `[`, 1)
      # lincs_pathways$Process <- sapply(strsplit(lincs_pathways$pathway, '_'), function(x) paste(x[-1], collapse = '_'))
      # lincs_pathways <- lincs_pathways[lincs_pathways$DB %in% c('KEGG', 'REACTOME'),]
      # lincs_pathways <- lincs_pathways[order(lincs_pathways$pval),]
      # lincs_significant <- lincs_pathways[1:min(n_top_pathways, nrow(lincs_pathways)), ]
      # lincs_significant <- lincs_significant[lincs_significant$pval <= 0.05,]
      lincs_significant <- lincs_pathways[lincs_pathways$pval <= 0.05,]
      lincs_significant <- lincs_significant[order(lincs_significant$pval),]
      lincs_significant <- lincs_significant[1:min(n_top_pathways, nrow(lincs_significant)), ]

      # Identify shared pathways
      shared_pathways <- intersect(motrpac_significant$pathway, lincs_significant$pathway)

      # Fisher's Exact Test for overlap significance
      fisher_pvalue <- NA
      if (length(shared_pathways) > 0) {
        total_pathways <- length(unique(c(motrpac_pathways$pathway, lincs_pathways$pathway)))
        contingency_table <- matrix(c(length(shared_pathways),
                                      nrow(motrpac_significant) - length(shared_pathways),
                                      nrow(lincs_significant) - length(shared_pathways),
                                      total_pathways - (nrow(motrpac_significant) + nrow(lincs_significant) - length(shared_pathways))),
                                    nrow = 2)

        # Ensure valid contingency table
        if (all(contingency_table >= 0) && sum(contingency_table) > 0) {
          fisher_pvalue <- fisher.test(contingency_table)$p.value
        }
      }

      # Correlation of NES scores (Normalized Enrichment Score)
      common_nes_motrpac <- motrpac_significant[motrpac_significant$pathway %in% shared_pathways, "NES"]
      common_nes_lincs <- lincs_significant[lincs_significant$pathway %in% shared_pathways, "NES"]

      if (length(common_nes_motrpac) > 1 && length(common_nes_lincs) > 1) {
        nes_correlation <- cor(common_nes_motrpac, common_nes_lincs, use = "complete.obs")
      } else {
        nes_correlation <- NA
      }

      # Append results
      comparison_results <- rbind(comparison_results, data.frame(
        MoTrPAC_Timepoint = motrpac_timepoint,
        LINCS_Dose = lincs_dose,
        Shared_Pathways = length(shared_pathways),
        Fisher_Pvalue = fisher_pvalue,
        NES_Correlation = nes_correlation
      ))
    }
  }
  
  # Adjust p-values only for valid Fisher tests
  comparison_results$Adjusted_Pvalue <- p.adjust(comparison_results$Fisher_Pvalue, method = "BH")
  
  return(comparison_results)
}
