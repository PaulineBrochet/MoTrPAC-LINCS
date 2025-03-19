# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(pbmcapply)  # For parallel processing

# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(pbmcapply)  # For parallel processing

# Function to perform Fisher’s Exact Test for Overlap Significance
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
        tryCatch({
            condition_results <- lapply(unique(gsea2$Condition), function(condition2) {
                pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
                pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

                common_pathways <- intersect(pathway_data_1$pathway, pathway_data_2$pathway)

                if (length(common_pathways) == 0) {
                    return(NULL)  # Skip if no common pathways
                }

                # General pathway overlap
                pathway_fisher_pval <- test_overlap_significance(
                    total_items = total_pathway_count,
                    list1_size = nrow(pathway_data_1),
                    list2_size = nrow(pathway_data_2),
                    overlap_size = length(common_pathways)
                )

                # Split pathways based on NES sign similarity
                matched_pathways <- common_pathways[sapply(common_pathways, function(pathway) {
                    nes1 <- pathway_data_1$NES[pathway_data_1$pathway == pathway]
                    nes2 <- pathway_data_2$NES[pathway_data_2$pathway == pathway]
                    !is.na(nes1) && !is.na(nes2) && sign(nes1) == sign(nes2)
                })]

                opposite_pathways <- common_pathways[sapply(common_pathways, function(pathway) {
                    nes1 <- pathway_data_1$NES[pathway_data_1$pathway == pathway]
                    nes2 <- pathway_data_2$NES[pathway_data_2$pathway == pathway]
                    !is.na(nes1) && !is.na(nes2) && sign(nes1) != sign(nes2)
                })]

                # Pathways with same NES direction
                pathway_fisher_pval_similar <- test_overlap_significance(
                    total_items = total_pathway_count,
                    list1_size = nrow(pathway_data_1),
                    list2_size = nrow(pathway_data_2),
                    overlap_size = length(matched_pathways)
                )

                # Pathways with opposite NES direction
                pathway_fisher_pval_opposite <- test_overlap_significance(
                    total_items = total_pathway_count,
                    list1_size = nrow(pathway_data_1),
                    list2_size = nrow(pathway_data_2),
                    overlap_size = length(opposite_pathways)
                )

                # **Compute NES Correlation**
                pathway_data_1 <- pathway_data_1[pathway_data_1$pathway %in% common_pathways,]
                pathway_data_2 <- pathway_data_2[pathway_data_2$pathway %in% common_pathways,]

                pathway_data_1 <- pathway_data_1[order(pathway_data_1$pathway),]
                pathway_data_2 <- pathway_data_2[order(pathway_data_2$pathway),]

                if (length(common_pathways) > 1) {
                    test <- cor.test(pathway_data_1$NES, pathway_data_2$NES, method = 'spearman')
                    spearman_rho <- test$estimate
                    spearman_pval <- test$p.value
                } else {
                    spearman_rho <- 0
                    spearman_pval <- 1
                }

                # **Iterate per pathway to keep separate results**
                pathway_results <- lapply(common_pathways, function(pathway) {
                    genes_1 <- unlist(strsplit(pathway_data_1$Leading_Edge_Genes[pathway_data_1$pathway == pathway], ","))
                    genes_2 <- unlist(strsplit(pathway_data_2$Leading_Edge_Genes[pathway_data_2$pathway == pathway], ","))

                    common_genes <- intersect(genes_1, genes_2)
                    overlap_size <- length(common_genes)

                    # **Ensure valid pathway gene universe size**
                    pathway_gene_universe <- pathway_gene_counts[[pathway]]
                    if (is.null(pathway_gene_universe) || pathway_gene_universe < max(length(genes_1), length(genes_2))) {
                        pathway_gene_universe <- max(length(genes_1), length(genes_2))
                    }

                    fisher_pval <- test_overlap_significance(
                        total_items = pathway_gene_universe,
                        list1_size = length(genes_1),
                        list2_size = length(genes_2),
                        overlap_size = overlap_size
                    )

                    return(data.table(
                        Condition1 = condition1,
                        Condition2 = condition2,
                        Pathway = pathway,
                        NES_Correlation_Rho = spearman_rho,
                        NES_Correlation_Pval = spearman_pval,
                        Pathway_Fisher_Pval = pathway_fisher_pval,
                        Pathway_Fisher_Pval_Similar = pathway_fisher_pval_similar,
                        Pathway_Fisher_Pval_Opposite = pathway_fisher_pval_opposite,
                        Gene_Overlap_Pval = fisher_pval,
                        Nb_Common_Genes = overlap_size,
                        Common_Genes = paste(common_genes, collapse = ",")
                    ))
                })

                pathway_results <- Filter(Negate(is.null), pathway_results)  # Remove NULL values
                if (length(pathway_results) == 0) {
                    return(NULL)
                }
                return(rbindlist(pathway_results, fill = TRUE))
            })

            condition_results <- Filter(Negate(is.null), condition_results)  # Remove NULL values
            if (length(condition_results) == 0) {
                return(NULL)
            }
            return(rbindlist(condition_results, fill = TRUE))

        }, error = function(e) {
            message(sprintf("⚠️ Error encountered in Condition: %s -> Skipping!", condition1))
            return(NULL)
        })
    }, mc.cores = num_threads)

    results_list <- Filter(Negate(is.null), results_list)
    if (length(results_list) > 0) {
        results_df <- rbindlist(results_list, fill = TRUE)
    } else {
        results_df <- data.table()
    }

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
