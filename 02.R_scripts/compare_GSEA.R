# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)

# Fisher’s Exact Test for Overlap Significance
test_overlap_significance <- function(total_items, list1_size, list2_size, overlap_size) {
    # Ensure valid overlap values
    overlap_size <- max(0, min(overlap_size, list1_size, list2_size))
    background = max(1, total_items - list1_size - list2_size + overlap_size)

    # Construct contingency table
    contingency_table <- matrix(c(
        overlap_size,                # Items in both lists
        list1_size - overlap_size,    # Items in list1 but not in list2
        list2_size - overlap_size,    # Items in list2 but not in list1
        background                    # Items in neither list
    ), nrow = 2, byrow = TRUE)

    # Compute Fisher’s exact test
    if (any(contingency_table < 0 | is.na(contingency_table) | !is.finite(contingency_table))) {
        return(NA)
    } else {
        fisher_test <- fisher.test(contingency_table)
        return(fisher_test$p.value)
    }
}

# Function to Compare Two GSEA Results Across All Conditions
compare_gsea_results <- function(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file) {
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

    # Initialize results list
    results_list <- list()

    # Compare all conditions in dataset 1 with all conditions in dataset 2
    for (condition1 in unique(gsea1$Condition)) {
        for (condition2 in unique(gsea2$Condition)) {
            # Extract pathway data for the specific Condition1-Condition2 pair
            pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
            pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

            # Identify shared pathways
            common_pathways <- intersect(pathway_data_1$pathway, pathway_data_2$pathway)

            # **Compute pathway overlap significance (Fisher’s exact test)**
            pathway_fisher_pval <- test_overlap_significance(
                total_items = total_pathway_count,
                list1_size = nrow(pathway_data_1),
                list2_size = nrow(pathway_data_2),
                overlap_size = length(common_pathways)
            )

            # **Compute NES correlation for the Condition1-Condition2 pair**
            if (length(common_pathways) > 0) {
                nes_1 <- pathway_data_1 %>% filter(pathway %in% common_pathways) %>% pull(NES)
                nes_2 <- pathway_data_2 %>% filter(pathway %in% common_pathways) %>% pull(NES)

                if (length(nes_1) > 1 && length(nes_2) > 1) {
                    cor_test <- cor.test(nes_1, nes_2, method = "spearman")
                    spearman_pval <- cor_test$p.value
                    spearman_rho <- cor_test$estimate  # Correlation coefficient
                } else {
                    spearman_pval <- NA
                    spearman_rho <- NA
                }
            } else {
                spearman_pval <- NA
                spearman_rho <- NA
            }

            # **Skip if no shared pathways**
            if (length(common_pathways) == 0) {
                next
            }

            # **Iterate through shared pathways to assess gene overlap**
            for (pathway in common_pathways) {
                row_1 <- pathway_data_1 %>% filter(pathway == !!pathway)
                row_2 <- pathway_data_2 %>% filter(pathway == !!pathway)

                # Extract leading-edge genes
                genes_1 <- if (!is.na(row_1$Leading_Edge_Genes)) unlist(strsplit(row_1$Leading_Edge_Genes, ",")) else character(0)
                genes_2 <- if (!is.na(row_2$Leading_Edge_Genes)) unlist(strsplit(row_2$Leading_Edge_Genes, ",")) else character(0)

                common_genes <- intersect(genes_1, genes_2)
                overlap_size <- length(common_genes)

                # **Get the total number of genes in the pathway from KEGG/Reactome**
                pathway_gene_universe <- pathway_gene_counts[[pathway]]

                # If pathway not found in the reference sets, use a default large number (to avoid Fisher test errors)
                if (is.null(pathway_gene_universe) || pathway_gene_universe < max(length(genes_1), length(genes_2))) {
                    pathway_gene_universe <- max(length(genes_1), length(genes_2))
                }

                # **Compute Fisher’s exact test for leading-edge gene overlap using the pathway-specific universe**
                fisher_pval <- test_overlap_significance(
                    total_items = pathway_gene_universe,
                    list1_size = length(genes_1),
                    list2_size = length(genes_2),
                    overlap_size = overlap_size
                )

                # **Store results per pathway within the Condition1-Condition2 pair**
                results_list <- append(results_list, list(data.table(
                    Condition1 = condition1,
                    Condition2 = condition2,
                    Pathway = pathway,
                    NES_Correlation_Rho = spearman_rho,
                    NES_Correlation_Pval = spearman_pval,
                    Pathway_Fisher_Pval = pathway_fisher_pval,  # Repeated per pathway
                    Gene_Overlap_Pval = fisher_pval,
                    Nb_Common_Genes = overlap_size,
                    Common_Genes = paste(common_genes, collapse = ",")
                )))
            }
        }
    }

    # **Save results**
    results_df <- if (length(results_list) == 0) {
        print("⚠️ No significant shared pathway enrichment found.")
        data.table(
            Condition1=character(),
            Condition2=character(),
            Pathway=character(),
            NES_Correlation_Rho=numeric(),
            NES_Correlation_Pval=numeric(),
            Pathway_Fisher_Pval=numeric(),
            Gene_Overlap_Pval=numeric(),
            Nb_Common_Genes=integer(),
            Common_Genes=character()
        )
    } else {
        rbindlist(results_list, fill = TRUE)
    }
    
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
gsea_table_1 <- snakemake@input[["lincs_data"]]
gsea_table_2 <- snakemake@input[["bulk_data"]]
output_file <- snakemake@output[[1]]

# Load KEGG and Reactome gene sets
kegg_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
        dplyr::select(gs_name, gene_symbol)
reactome_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
        dplyr::select(gs_name, gene_symbol)

# Compute total pathway count
total_pathway_count <- length(unique(c(kegg_gene_sets$gs_name, reactome_gene_sets$gs_name)))

# Create a dictionary of pathway sizes
pathway_gene_counts <- table(c(kegg_gene_sets$gs_name, reactome_gene_sets$gs_name))

# **Run the function with corrected arguments**
compare_gsea_results(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file)
