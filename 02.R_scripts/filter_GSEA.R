# Load required libraries
library(data.table)
library(dplyr)
library(pbmcapply)

# Fisher Test for Gene Overlap (Per Pathway)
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

# Function to compute Jaccard Index for gene overlap
compute_jaccard_index <- function(set1, set2) {
    intersection_size <- length(intersect(set1, set2))
    union_size <- length(unique(c(set1, set2)))
    
    if (union_size == 0) {
        return(0)
    } else {
        return(intersection_size / union_size)
    }
}

# Function to Perform Gene Overlap Enrichment (Per Pathway)
gene_overlap_analysis <- function(gsea_table_1, gsea_table_2, pathway_overlap_table, output_file, num_threads, jaccard_threshold = 0.2, background) {
    # Load data
    gsea1 <- fread(gsea_table_1, header = TRUE)
    gsea2 <- fread(gsea_table_2, header = TRUE)
    overlap_data <- fread(pathway_overlap_table, header = TRUE)
    
    # Check if GSEA results are empty
    if (nrow(gsea1) == 0 | nrow(gsea2) == 0) {
        message("❌ GSEA data is empty. Exiting analysis.")
        fwrite(data.table(), output_file, sep = "\t", quote = FALSE, row.names = FALSE)
        return(NULL)
    }

    # Filter for significant overlaps
    significant_pairs <- overlap_data %>%
        filter(Pathway_Fisher_Pval <= 0.05 & Jaccard_Index >= jaccard_threshold)
    
    # Check if there are significant pairs left
    if (nrow(significant_pairs) == 0) {
        message("❌ No significant pathway overlaps found. Exiting.")
        fwrite(data.table(), output_file, sep = "\t", quote = FALSE, row.names = FALSE)
        return(NULL)
    }
    
    # Load total background genes
    total_gene_count <- read.table(background, header = FALSE)
    total_gene_count <- length(unique(total_gene_count$V1))
    
    # Parallelized computation per condition pair
    results_list <- pbmclapply(1:nrow(significant_pairs), function(i) {
        row <- significant_pairs[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        
        # Check if condition exists in GSEA datasets
        if (!(condition1 %in% gsea1$Condition) | !(condition2 %in% gsea2$Condition)) {
            return(NULL)  # Skip if condition not found
        }
        
        # Get pathways in common
        pathway_data_1 <- gsea1 %>% filter(Condition == condition1)
        pathway_data_2 <- gsea2 %>% filter(Condition == condition2)

        if (nrow(pathway_data_1) == 0 | nrow(pathway_data_2) == 0) {
            return(NULL)  # Skip if no pathways remain
        }

        common_pathways <- intersect(pathway_data_1$pathway, pathway_data_2$pathway)
        
        if (length(common_pathways) == 0) {
            return(NULL)
        }
        
        # Iterate over common pathways and compute per-pathway gene overlap
        pathway_results <- lapply(common_pathways, function(pathway) {
            genes_1 <- unlist(strsplit(pathway_data_1$Leading_Edge_Genes[pathway_data_1$pathway == pathway], ","))
            genes_2 <- unlist(strsplit(pathway_data_2$Leading_Edge_Genes[pathway_data_2$pathway == pathway], ","))
            common_genes <- intersect(genes_1, genes_2)
            
            # Compute Fisher test for gene overlap per pathway
            fisher_pval <- test_gene_overlap(
                total_items = total_gene_count,
                list1_size = length(genes_1),
                list2_size = length(genes_2),
                overlap_size = length(common_genes)
            )

            # Compute Jaccard Index for gene overlap per pathway
            jaccard_score <- compute_jaccard_index(genes_1, genes_2)
            
            return(data.table(
                Condition1 = condition1,
                Condition2 = condition2,
                Pathway = pathway,
                Nb_Common_Genes = length(common_genes),
                Gene_Overlap_Pval = fisher_pval,
                Jaccard_Index_Genes = jaccard_score,
                Common_Genes = paste(common_genes, collapse = ",")
            ))
        })
        
        # Clean results
        pathway_results <- Filter(Negate(is.null), pathway_results)
        if (length(pathway_results) > 0) {
            return(rbindlist(pathway_results, fill = TRUE))
        } else {
            return(NULL)
        }

    }, mc.cores = num_threads)

    # Ensure results_list contains only valid data tables
    results_list <- Filter(Negate(is.null), results_list)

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
