# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)

perform_gsea <- function(zscore_data, gene_list, output_file) {
    # Load KEGG and Reactome gene sets
    kegg_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
        dplyr::select(gs_name, gene_symbol)
    
    reactome_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
        dplyr::select(gs_name, gene_symbol)

    # Convert gene sets into a list format for fgsea
    kegg_list <- split(kegg_gene_sets$gene_symbol, kegg_gene_sets$gs_name)
    reactome_list <- split(reactome_gene_sets$gene_symbol, reactome_gene_sets$gs_name)

    # Convert data to matrix (excluding Gene_ID)
    zscore_matrix <- as.matrix(zscore_data[,-1, with = FALSE])
    rownames(zscore_matrix) <- zscore_data$Gene_ID

    # Initialize results list
    results_list <- list()

    # Perform GSEA using fgsea for each condition (column)
    for (condition in colnames(zscore_matrix)) {
        print(paste("Running fgsea for:", condition))

        # Rank genes (signed z-score as ranking metric)
        ranked_genes <- sort(setNames(zscore_matrix[, condition], rownames(zscore_matrix)), decreasing = TRUE)
        ranked_genes <- ranked_genes[is.finite(ranked_genes)]

        # fgsea for KEGG
        kegg_res <- fgsea(pathways = kegg_list, stats = ranked_genes, minSize = 10)
        kegg_res <- kegg_res[kegg_res$padj <= 0.05,]
        if (nrow(kegg_res) > 0) {
            kegg_res <- kegg_res %>%
                mutate(Condition = condition, Pathway = "KEGG", Leading_Edge_Genes = sapply(leadingEdge, paste, collapse = ",")) %>%
                dplyr::select(pathway, NES, pval, padj, Condition, Pathway, Leading_Edge_Genes)
            results_list <- append(results_list, list(kegg_res))
        }

        # fgsea for Reactome
        reactome_res <- fgsea(pathways = reactome_list, stats = ranked_genes, minSize = 10)
        reactome_res <- reactome_res[reactome_res$padj <= 0.05,]
        if (nrow(reactome_res) > 0) {
            reactome_res <- reactome_res %>%
                mutate(Condition = condition, Pathway = "Reactome", Leading_Edge_Genes = sapply(leadingEdge, paste, collapse = ",")) %>%
                dplyr::select(pathway, NES, pval, padj, Condition, Pathway, Leading_Edge_Genes)
            results_list <- append(results_list, list(reactome_res))
        }
    }

    # Combine all results
    final_results <- bind_rows(results_list)

    # Save results to file
    fwrite(final_results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
zscore_data <- fread(snakemake@input[["zscore_data"]], header = TRUE)
gene_list <- fread(snakemake@input[["gene_list"]], header = FALSE)
zscore_data <- zscore_data[zscore_data$Gene_ID %in% gene_list$V1,]

perform_gsea(zscore_data, gene_list, snakemake@output[[1]])