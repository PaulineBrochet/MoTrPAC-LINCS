# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(pbmcapply)  # For parallel processing with progress bar

perform_gsea <- function(zscore_data, gene_list, output_file, parallel = TRUE, n_threads = num_threads) {
    # Load KEGG and Reactome gene sets separately and combine
    message("Loading KEGG and Reactome gene sets...")
    gene_sets_kegg <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
        dplyr::select(gs_name, gene_symbol)
    gene_sets_reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
        dplyr::select(gs_name, gene_symbol)
    print(output_file)
    # Combine gene sets
    gene_sets <- bind_rows(gene_sets_kegg, gene_sets_reactome)

    # Convert gene sets into a list format for fgsea
    pathway_list <- split(gene_sets$gene_symbol, gene_sets$gs_name)
    print(head(zscore_data))
    # Convert data to matrix (excluding Gene_ID)
    zscore_matrix <- as.matrix(zscore_data[, -1, with = FALSE])
    rownames(zscore_matrix) <- zscore_data$Gene_ID
    print(head(zscore_matrix))
    # Function to run fgsea for a condition
    run_fgsea <- function(condition) {
        # message(paste("Running fgsea for:", condition))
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

    # Parallel or sequential execution
    if (parallel) {
        results_list <- pbmclapply(colnames(zscore_matrix), run_fgsea, mc.cores = n_threads)
    } else {
        results_list <- lapply(colnames(zscore_matrix), run_fgsea)
    }

    # Remove NULL elements from results_list
    results_list <- results_list[!sapply(results_list, is.null)]

    # Check if results_list is empty
    if (length(results_list) == 0) {
        message("No significant GSEA results found. Writing an empty file.")

        # Create an empty dataframe with column names to ensure fwrite() does not fail
        final_results <- data.frame(
            pathway = character(),
            NES = numeric(),
            pval = numeric(),
            padj = numeric(),
            Condition = character(),
            Leading_Edge_Genes = character()
        )
    } else {
    # Combine non-null results
    final_results <- bind_rows(results_list)
    print(head(final_results))

    # Ensure "Leading_Edge_Genes" is a character column
    if ("Leading_Edge_Genes" %in% colnames(final_results)) {
        final_results$Leading_Edge_Genes <- sapply(final_results$Leading_Edge_Genes, function(x) {
            if (is.null(x)) return("") # Handle NULL values
            if (is.character(x)) return(x) # Already character
            return(paste(x, collapse = ",")) # Convert list to comma-separated string
        })
    }
    }
    print(head(final_results))
    final_results <- final_results[,1:6]

    # Save results to file
    fwrite(final_results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
zscore_data <- fread(snakemake@input[["zscore_data"]], header = TRUE)
gene_list <- fread(snakemake@input[["gene_list"]], header = FALSE)
output_file <- snakemake@output[['results']]
# Filter for genes present in the list
zscore_data <- zscore_data[zscore_data$Gene_ID %in% gene_list$V1,]

# Get number of available threads from Snakemake
num_threads <- snakemake@threads[[1]]

# Run GSEA
perform_gsea(zscore_data, gene_list, snakemake@output[[1]], parallel = TRUE, n_threads = num_threads)
