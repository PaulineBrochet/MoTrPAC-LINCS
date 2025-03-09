# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(future.apply)  # For parallel processing
library(pbmcapply)

perform_gsea <- function(zscore_data, gene_list, output_file, parallel = TRUE) {
    # Load KEGG and Reactome gene sets **once**
    message("Loading KEGG and Reactome gene sets...")
    gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = c("CP:KEGG", "CP:REACTOME")) %>%
        dplyr::select(gs_name, gene_symbol)

    # Convert gene sets into a list format for fgsea
    pathway_list <- split(gene_sets$gene_symbol, gene_sets$gs_name)

    # Convert data to matrix (excluding Gene_ID)
    zscore_matrix <- as.matrix(zscore_data[, -1, with = FALSE])
    rownames(zscore_matrix) <- zscore_data$Gene_ID

    # Initialize results list
    results_list <- list()

    # Function to run fgsea for a condition
    run_fgsea <- function(condition) {
        message(paste("Running fgsea for:", condition))

        # Rank genes (signed z-score as ranking metric)
        ranked_genes <- sort(setNames(zscore_matrix[, condition], rownames(zscore_matrix)), decreasing = TRUE)
        ranked_genes <- ranked_genes[is.finite(ranked_genes)]  # Remove non-finite values

        # Run fgsea
        fgsea_res <- fgsea(pathways = pathway_list, stats = ranked_genes, minSize = 10)

        # Filter significant results
        fgsea_res <- fgsea_res[fgsea_res$padj <= 0.05,]
        if (nrow(fgsea_res) > 0) {
            fgsea_res <- fgsea_res %>%
                mutate(Condition = condition, Leading_Edge_Genes = sapply(leadingEdge, paste, collapse = ",")) %>%
                dplyr::select(pathway, NES, pval, padj, Condition, Leading_Edge_Genes)
        }
        return(fgsea_res)
    }

    # **Parallel Processing (Optional)**
    if (parallel) {
        plan(multisession)  # Enable parallel execution
        results_list <- future_lapply(colnames(zscore_matrix), run_fgsea)
    } else {
        results_list <- lapply(colnames(zscore_matrix), run_fgsea)
    }

    # Combine all results
    final_results <- bind_rows(results_list)

    # Save results to file
    fwrite(final_results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
zscore_data <- fread(snakemake@input[["zscore_data"]], header = TRUE)
gene_list <- fread(snakemake@input[["gene_list"]], header = FALSE)

# Filter for genes present in the list
zscore_data <- zscore_data[zscore_data$Gene_ID %in% gene_list$V1,]

# Get number of available threads from Snakemake
num_threads <- snakemake@threads[[1]]

# Enable parallel execution
plan(multisession, workers = num_threads)

# Run GSEA
perform_gsea(zscore_data, gene_list, snakemake@output[[1]], parallel = TRUE)