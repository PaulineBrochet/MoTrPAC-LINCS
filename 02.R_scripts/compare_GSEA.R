# Load required libraries
library(data.table)
library(fgsea)
library(msigdbr)
library(dplyr)
library(pbmcapply)  # For parallel processing

# Define thresholds
common_pathway_threshold <- 0.50  # Remove pathways present in >50% of LINCS tests
NES_cutoff <- 1.8  # Only consider strongly enriched pathways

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

# Function to compute Jaccard Index
compute_jaccard_index <- function(set1, set2) {
    intersection_size <- length(intersect(set1, set2))
    union_size <- length(unique(c(set1, set2)))
    
    if (union_size == 0) {
        return(0)
    } else {
        return(intersection_size / union_size)
    }
}

# Function to identify and filter common pathways in LINCS
filter_common_pathways <- function(gsea_lincs, threshold) {
    pathway_counts <- gsea_lincs %>%
        group_by(pathway) %>%
        summarise(occurrences = n(), .groups = "drop")

    total_conditions <- length(unique(gsea_lincs$Condition))
    
    # Compute the percentage of conditions where each pathway is enriched
    pathway_counts <- pathway_counts %>%
        mutate(percent_conditions = occurrences / total_conditions)

    # Identify pathways enriched in more than `threshold`% of LINCS conditions
    common_pathways <- pathway_counts %>%
        filter(percent_conditions > threshold) %>%
        pull(pathway)

    # Filter out these pathways from the LINCS dataset
    gsea_lincs <- gsea_lincs %>% filter(!(pathway %in% common_pathways))

    return(list(filtered_data = gsea_lincs, removed_pathways = common_pathways))
}

# Function to Compare Two GSEA Results in Parallel (Fisher + Jaccard)
compare_gsea_results <- function(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file, num_threads) {
    # Read in GSEA results
    gsea1 <- fread(gsea_table_1, header = TRUE)
    gsea2 <- fread(gsea_table_2, header = TRUE)

    required_columns <- c("pathway", "NES", "padj", "Leading_Edge_Genes", "Condition")
    if (!all(required_columns %in% colnames(gsea1)) || !all(required_columns %in% colnames(gsea2))) {
        stop("Missing required columns in GSEA results.")
    }

    # Filter for significantly enriched pathways (padj ≤ 0.05) and apply NES cutoff
    gsea1 <- gsea1 %>% filter(padj <= 0.05 & abs(NES) >= NES_cutoff)
    gsea2 <- gsea2 %>% filter(padj <= 0.05 & abs(NES) >= NES_cutoff)

    # **Apply common pathway filtering to LINCS dataset**
    filtered_lincs <- filter_common_pathways(gsea1, common_pathway_threshold)
    gsea1 <- filtered_lincs$filtered_data

    # **Parallelized Loop Over Condition Pairs**
    results_list <- pbmclapply(unique(gsea1$Condition), function(condition1) {
        tryCatch({
            condition_results <- lapply(unique(gsea2$Condition), function(condition2) {
                pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
                pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

                pathways_lincs <- pathway_data_1$pathway
                pathways_motrpac <- pathway_data_2$pathway

                common_pathways <- intersect(pathways_lincs, pathways_motrpac)

                # Count total and shared pathways
                nb_pathways_lincs <- length(pathways_lincs)
                nb_pathways_motrpac <- length(pathways_motrpac)
                nb_shared_pathways <- length(common_pathways)

                if (nb_shared_pathways == 0) {
                    return(NULL)  # Skip if no common pathways
                }

                # Compute Fisher’s test for pathway overlap
                pathway_fisher_pval <- test_overlap_significance(
                    total_items = total_pathway_count,
                    list1_size = nb_pathways_lincs,
                    list2_size = nb_pathways_motrpac,
                    overlap_size = nb_shared_pathways
                )

                # Compute Jaccard Index for pathway overlap
                jaccard_score <- compute_jaccard_index(pathways_lincs, pathways_motrpac)

                return(data.table(
                    Condition1 = condition1,
                    Condition2 = condition2,
                    Pathway_Fisher_Pval = pathway_fisher_pval,
                    Nb_Pathways_LINCS = nb_pathways_lincs,
                    Nb_Pathways_MoTrPAC = nb_pathways_motrpac,
                    Nb_Shared_Pathways = nb_shared_pathways,
                    Jaccard_Index = jaccard_score
                ))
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

# **Run the function with parallelization (Fisher + Jaccard)**
compare_gsea_results(gsea_table_1, gsea_table_2, pathway_gene_counts, total_pathway_count, output_file, num_threads)
