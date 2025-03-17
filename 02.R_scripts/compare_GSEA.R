# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(pbmcapply)  # For parallel processing

# Fisher’s Exact Test for Overlap Significance
test_overlap_significance <- function(total_items, list1_size, list2_size, overlap_size) {
    overlap_size <- max(0, min(overlap_size, list1_size, list2_size))
    background <- max(1, total_items - list1_size - list2_size + overlap_size)

    contingency_table <- matrix(c(
        overlap_size, 
        list1_size - overlap_size,
        list2_size - overlap_size,
        background
    ), nrow = 2, byrow = TRUE)

    if (any(contingency_table < 0 | is.na(contingency_table) | !is.finite(contingency_table))) {
        return(NA)
    } else {
        fisher_test <- fisher.test(contingency_table)
        return(fisher_test$p.value)
    }
}

# Function to Compare Two GSEA Results in Parallel
compare_gsea_results <- function(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file, num_threads) {
    # Read in GSEA results
    gsea1 <- fread(gsea_table_1, header = TRUE)
    gsea2 <- fread(gsea_table_2, header = TRUE)

    required_columns <- c("pathway", "NES", "padj", "Leading_Edge_Genes", "Condition")
    if (!all(required_columns %in% colnames(gsea1)) || !all(required_columns %in% colnames(gsea2))) {
        stop("Missing required columns in GSEA results.")
    }

    # Filter for significantly enriched pathways (padj ≤ 0.05)
    gsea1 <- gsea1 %>% filter(padj <= 0.05)
    gsea2 <- gsea2 %>% filter(padj <= 0.05)

    # **Parallelized Loop Over Condition Pairs**
    results_list <- pbmclapply(unique(gsea1$Condition), function(condition1) {
        lapply(unique(gsea2$Condition), function(condition2) {
            pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
            pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

            common_pathways <- intersect(pathway_data_1$pathway, pathway_data_2$pathway)

            pathway_fisher_pval <- test_overlap_significance(
                total_items = total_pathway_count,
                list1_size = nrow(pathway_data_1),
                list2_size = nrow(pathway_data_2),
                overlap_size = length(common_pathways)
            )

            if (length(common_pathways) > 0) {
                nes_1 <- pathway_data_1 %>% filter(pathway %in% common_pathways) %>% pull(NES)
                nes_2 <- pathway_data_2 %>% filter(pathway %in% common_pathways) %>% pull(NES)

                if (length(nes_1) > 1 && length(nes_2) > 1) {
                    cor_test <- cor.test(nes_1, nes_2, method = "spearman")
                    spearman_pval <- cor_test$p.value
                    spearman_rho <- cor_test$estimate
                } else {
                    spearman_pval <- NA
                    spearman_rho <- NA
                }
            } else {
                spearman_pval <- NA
                spearman_rho <- NA
            }

            if (length(common_pathways) == 0) {
                return(NULL)
            }

            lapply(common_pathways, function(pathway) {
                # Extract the row corresponding to the current pathway
                row_1 <- pathway_data_1 %>% filter(pathway == !!pathway) %>% slice(1)  # Ensure a single row
                row_2 <- pathway_data_2 %>% filter(pathway == !!pathway) %>% slice(1)  # Ensure a single row

                # Extract leading-edge genes **for the specific pathway**
                genes_1 <- if (nrow(row_1) > 0 && !is.na(row_1$Leading_Edge_Genes[1])) {
                    unlist(strsplit(row_1$Leading_Edge_Genes[1], ","))
                } else {
                    character(0)
                }

                genes_2 <- if (nrow(row_2) > 0 && !is.na(row_2$Leading_Edge_Genes[1])) {
                    unlist(strsplit(row_2$Leading_Edge_Genes[1], ","))
                } else {
                    character(0)
                }

                # Compute **gene overlap for this specific pathway**
                common_genes <- intersect(genes_1, genes_2)
                overlap_size <- length(common_genes)

                # **Ensure valid pathway gene universe size**
                pathway_gene_universe <- pathway_gene_counts[[pathway]]
                if (is.null(pathway_gene_universe) || pathway_gene_universe < max(length(genes_1), length(genes_2))) {
                    pathway_gene_universe <- max(length(genes_1), length(genes_2))
                }

                # **Compute Fisher's Exact Test for this pathway**
                fisher_pval <- test_overlap_significance(
                    total_items = pathway_gene_universe,
                    list1_size = length(genes_1),
                    list2_size = length(genes_2),
                    overlap_size = overlap_size
                )

                # **Return results for this pathway only**
                data.table(
                    Condition1 = condition1,
                    Condition2 = condition2,
                    Pathway = pathway,  # Ensure pathway-specific results
                    NES_Correlation_Rho = spearman_rho,
                    NES_Correlation_Pval = spearman_pval,
                    Pathway_Fisher_Pval = pathway_fisher_pval,
                    Gene_Overlap_Pval = fisher_pval,
                    Nb_Common_Genes = overlap_size,
                    Common_Genes = paste(common_genes, collapse = ",")
                )
            })

        })
    }, mc.cores = num_threads)  # Set the number of threads

    results_df <- rbindlist(unlist(results_list, recursive = FALSE), fill = TRUE)

    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
gsea_table_1 <- snakemake@input[["lincs_data"]]
gsea_table_2 <- snakemake@input[["bulk_data"]]
output_file <- snakemake@output[[1]]
num_threads <- as.integer(snakemake@threads[[1]])  # Ensure thread count is an integer

# Load KEGG and Reactome gene sets
kegg_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
        dplyr::select(gs_name, gene_symbol)
reactome_gene_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
        dplyr::select(gs_name, gene_symbol)

total_pathway_count <- length(unique(c(kegg_gene_sets$gs_name, reactome_gene_sets$gs_name)))
pathway_gene_counts <- table(c(kegg_gene_sets$gs_name, reactome_gene_sets$gs_name))

# **Run the function with parallelization**
compare_gsea_results(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file, num_threads)
