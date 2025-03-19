# Load required libraries
library(data.table)
library(dplyr)
library(pbmcapply)

# Fisher Test for Gene Overlap
test_gene_overlap <- function(total_items, list1_size, list2_size, overlap_size) {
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

# Function to Perform Gene Overlap Enrichment
gene_overlap_analysis <- function(gsea_table_1, gsea_table_2, pathway_overlap_table, output_file, num_threads, jaccard_threshold = 0.2, background) {
    # Load data
    gsea1 <- fread(gsea_table_1, header = TRUE)
    gsea2 <- fread(gsea_table_2, header = TRUE)
    overlap_data <- fread(pathway_overlap_table, header = TRUE)
    
    # Filter for significant overlaps
    significant_pairs <- overlap_data %>%
        filter(Pathway_Fisher_Pval <= 0.05 & Jaccard_Index >= jaccard_threshold)
        
    # Parallelized computation
    results_list <- pbmclapply(1:nrow(significant_pairs), function(i) {
        row <- significant_pairs[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        
        # Get pathways in common
        pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
        pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

        if (nrow(pathway_data_1) == 0 | nrow(pathway_data_2) == 0) {
            return(NULL)  # Skip this comparison if no pathways remain
        }

        common_pathways <- intersect(pathway_data_1$pathway, pathway_data_2$pathway)
        
        if (length(common_pathways) == 0) {
            return(NULL)
        }
        
        # Collect common genes
        common_genes <- unique(unlist(sapply(common_pathways, function(pathway) {
            genes_1 <- unlist(strsplit(pathway_data_1$Leading_Edge_Genes[pathway_data_1$pathway == pathway], ","))
            genes_2 <- unlist(strsplit(pathway_data_2$Leading_Edge_Genes[pathway_data_2$pathway == pathway], ","))
            intersect(genes_1, genes_2)
        })))
        
        # Gene overlap significance test
        total_gene_count <- read.table(background, header = FALSE)
        total_gene_count <- length(unique(total_gene_count$V1))
        fisher_pval <- test_gene_overlap(
            total_items = total_gene_count,
            list1_size = length(unique(unlist(strsplit(paste(pathway_data_1$Leading_Edge_Genes, collapse=","), ",")))),
            list2_size = length(unique(unlist(strsplit(paste(pathway_data_2$Leading_Edge_Genes, collapse=","), ",")))),
            overlap_size = length(common_genes)
        )
        
        if (length(common_pathways) > 0) {
            return(data.table(
                Condition1 = condition1,
                Condition2 = condition2,
                Pathway_Fisher_Pval = fisher_pval,  # Pathway Fisher Test P-value
                Nb_Pathways_LINCS = length(unique(pathway_data_1$pathway)),  # Total pathways in LINCS
                Nb_Pathways_MoTrPAC = length(unique(pathway_data_2$pathway)),  # Total pathways in MoTrPAC
                Nb_Shared_Pathways = length(common_pathways),  # Number of shared pathways
                Jaccard_Index = compute_jaccard_index(pathway_data_1$pathway, pathway_data_2$pathway), # Jaccard Score
                Gene_Overlap_Pval = fisher_pval,  # Fisher test for gene overlap
                Nb_Common_Genes = length(common_genes),
                Common_Genes = ifelse(length(common_genes) > 0, paste(common_genes, collapse = ","), NA)  # Handle empty gene list
            ))
        } else {
            return(NULL)  # Prevents invalid entries from being added to results_list
        }

    }, mc.cores = num_threads)
    # Ensure results_list contains only valid data tables
    results_list <- Filter(Negate(is.null), results_list)

    # Remove any elements that are not data.tables
    results_list <- lapply(results_list, function(x) {
        if (is.data.frame(x) || is.data.table(x)) {
            return(as.data.table(x))  # Ensure it's a data.table
        } else {
            return(NULL)  # Remove invalid elements
        }
    })
    results_list <- Filter(Negate(is.null), results_list)  # Final clean-up

    # Now safely bind results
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
pathway_overlap_table <- snakemake@input[["comparison"]]
background <- snakemake@input[["background"]]
output_file <- snakemake@output[[1]]
num_threads <- as.integer(snakemake@threads[[1]])  # Ensure thread count is an integer

# **Run the function with parallelization**
gene_overlap_analysis(gsea_table_1, gsea_table_2, pathway_overlap_table, output_file, num_threads, background = background)
