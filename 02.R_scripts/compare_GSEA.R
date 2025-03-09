# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)

# Fisher’s Exact Test for Overlap Significance
test_overlap_significance <- function(total_items, list1_size, list2_size, overlap_size) {
    # Ensure overlap is not greater than list sizes
    if (overlap_size > min(list1_size, list2_size)) {
        overlap_size <- min(list1_size, list2_size)  # Cap overlap to max possible
    }

    # Ensure all values are non-negative
    background = max(0, total_items - list1_size - list2_size + overlap_size)

    # Ensure all values are nonzero (avoid Fisher test errors)
    overlap_size <- max(0, overlap_size)
    list1_size <- max(1, list1_size)  # Avoid 0-size lists
    list2_size <- max(1, list2_size)
    background <- max(1, background)  # Ensure at least 1 background gene

    # Construct contingency table
    contingency_table <- matrix(c(
        overlap_size,                # Genes in both lists
        list1_size - overlap_size,    # Genes in list1 but not in list2
        list2_size - overlap_size,    # Genes in list2 but not in list1
        background                    # Genes in neither list
    ), nrow = 2, byrow = TRUE)

    # Ensure all values in matrix are valid
    if (any(is.na(contingency_table) | contingency_table < 0 | !is.finite(contingency_table))) {
        return(NA)  # Return NA if invalid values
    }

    # Compute Fisher’s exact test
    fisher_test <- fisher.test(contingency_table)
    return(fisher_test$p.value)
}


# Function to Compare Two GSEA Results Across All Conditions
compare_gsea_results <- function(gsea_table_1, gsea_table_2, total_gene_count, total_pathway_count, output_file) {
    # Read in GSEA results
    gsea1 <- fread(gsea_table_1, header = TRUE)
    gsea2 <- fread(gsea_table_2, header = TRUE)

    # Ensure required columns exist
    required_columns <- c("pathway", "NES", "padj", "Leading_Edge_Genes", "Condition")
    if (!all(required_columns %in% colnames(gsea1)) || !all(required_columns %in% colnames(gsea2))) {
        stop("Missing required columns in GSEA results.")
    }

    # Filter for significantly enriched pathways (padj ≤ 0.05)
    gsea1 <- gsea1 %>% filter(padj <= 0.05)
    gsea2 <- gsea2 %>% filter(padj <= 0.05)

    # Identify shared pathways between both datasets
    common_pathways <- intersect(gsea1$pathway, gsea2$pathway)

    # **Test for significant pathway (term) overlap**
    pathway_fisher_pval <- test_overlap_significance(
        total_items = total_pathway_count,
        list1_size = nrow(gsea1),
        list2_size = nrow(gsea2),
        overlap_size = length(common_pathways)
    )

    # If no common pathways, exit early
    if (length(common_pathways) == 0) {
        print("⚠️ No shared enriched pathways found.")
        fwrite(data.table(Pathway_Fisher_Pval = pathway_fisher_pval), output_file, sep = "\t", quote = FALSE, row.names = FALSE)
        return()
    }

    # Create results list
    results_list <- list()

    for (pathway in common_pathways) {
        # Extract pathway data from both datasets
        pathway_data_1 <- gsea1 %>% filter(pathway == !!pathway)
        pathway_data_2 <- gsea2 %>% filter(pathway == !!pathway)

        # Compare all conditions in dataset 1 with all conditions in dataset 2
        for (condition1 in pathway_data_1$Condition) {
            for (condition2 in pathway_data_2$Condition) {
                row_1 <- pathway_data_1 %>% filter(Condition == condition1)
                row_2 <- pathway_data_2 %>% filter(Condition == condition2)

                # Compute Spearman correlation for enrichment scores (NES)
                cor_test <- cor.test(row_1$NES, row_2$NES, method = "spearman")
                spearman_pval <- cor_test$p.value
                spearman_rho <- cor_test$estimate  # Correlation coefficient

                # Extract leading-edge genes and compute overlap
                genes_1 <- unlist(strsplit(row_1$Leading_Edge_Genes, ","))
                genes_2 <- unlist(strsplit(row_2$Leading_Edge_Genes, ","))

                common_genes <- intersect(genes_1, genes_2)
                overlap_size <- length(common_genes)

                # Avoid passing NA or Inf
                if (is.na(overlap_size) || overlap_size < 0) {
                    overlap_size <- 0
}

                # Compute Fisher’s Exact Test for gene overlap
                fisher_pval <- test_overlap_significance(
                    total_items = total_gene_count,
                    list1_size = length(genes_1),
                    list2_size = length(genes_2),
                    overlap_size = overlap_size
                )

                # Store results
                results_list <- append(results_list, list(data.table(
                    Pathway = pathway,
                    Condition1 = condition1,
                    Condition2 = condition2,
                    NES_Correlation_Rho = spearman_rho,
                    NES_Correlation_Pval = spearman_pval,
                    Gene_Overlap_Pval = fisher_pval,
                    Nb_Common_Genes = length(common_genes),
                    Common_Genes = paste(common_genes, collapse = ",")
                )))
            }
        }
    }

    # Save results
    if (length(results_list) == 0) {
        print("⚠️ No significant shared pathway enrichment found.")
        results_df <- data.table(
            Pathway_Fisher_Pval = pathway_fisher_pval,
            Pathway=character(),
            Condition1=character(),
            Condition2=character(),
            NES_Correlation_Rho=numeric(),
            NES_Correlation_Pval=numeric(),
            Gene_Overlap_Pval=numeric(),
            Nb_Common_Genes=integer(),
            Common_Genes=character()
        )
    } else {
        results_df <- rbindlist(results_list, fill = TRUE)
        results_df[, Pathway_Fisher_Pval := pathway_fisher_pval]  # Add pathway overlap p-value
    }
    
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
gsea_table_1 <- snakemake@input[["lincs_data"]]
gsea_table_2 <- snakemake@input[["bulk_data"]]
total_gene_count <- snakemake@input[["total_gene_count"]]
total_gene_count <- fread(total_gene_count, header = FALSE)
total_gene_count <- length(unique(total_gene_count$V1))
output_file <- snakemake@output[[1]]

# Load KEGG and Reactome gene sets
kegg_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
        dplyr::select(gs_name, gene_symbol)
reactome_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
        dplyr::select(gs_name, gene_symbol)
total_pathway_count <- length(unique(c(kegg_gene_sets$gs_name, reactome_gene_sets$gs_name)))

# **Run the function with corrected arguments**
compare_gsea_results(gsea_table_1, gsea_table_2, total_gene_count, total_pathway_count, output_file)
