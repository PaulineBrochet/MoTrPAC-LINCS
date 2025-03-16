library(data.table)
library(parallel)

# Function to perform Fisher's Exact Test
test_overlap_significance <- function(total_genes, list1_size, list2_size, overlap_size) {
    # Ensure values are non-negative and valid
    if (total_genes <= 0 || list1_size < 0 || list2_size < 0 || overlap_size < 0) {
        return(NA)  # Return NA if values are invalid
    }
    
    # Ensure that overlap_size is not greater than either list
    # overlap_size <- min(overlap_size, list1_size, list2_size)

    # Construct contingency table
    contingency_table <- matrix(c(
        overlap_size,                
        list1_size - overlap_size,    
        list2_size - overlap_size,    
        total_genes - list1_size - list2_size + overlap_size
    ), nrow = 2, byrow = TRUE)
    
    # Ensure all values are non-negative and finite
    if (any(contingency_table < 0 | is.na(contingency_table) | is.infinite(contingency_table))) {
        return(NA)  # Avoid crashing due to invalid inputs
    }
    
    # Perform Fisher's exact test
    fisher_test <- fisher.test(contingency_table)
    return(fisher_test$p.value)
}


# Function to compute overlap significance for a given pair of conditions
compute_overlap_tests <- function(lincs_scores, bulk_scores, lincs_condition, bulk_condition) {
    # All genes (universe)
    common_genes <- intersect(names(lincs_scores), names(bulk_scores))
    lincs_scores <- lincs_scores[common_genes]
    bulk_scores <- bulk_scores[common_genes]

    # Identify DE genes (|score| > 1.3)
    # lincs_de <- names(lincs_scores[abs(lincs_scores) > 1.3])
    # bulk_de <- names(bulk_scores[abs(bulk_scores) > 1.3])

    zscore_threshold <- quantile(abs(c(lincs_scores, bulk_scores)), probs = 0.75)  # Use 75th percentile instead of fixed 1.3
    lincs_de <- names(lincs_scores[abs(lincs_scores) > zscore_threshold])
    bulk_de <- names(bulk_scores[abs(bulk_scores) > zscore_threshold])


    # Skip if no DE genes in either dataset
    if (length(lincs_de) == 0 || length(bulk_de) == 0) return(data.table(
    LINCS_Condition = character(),
    Bulk_Condition = character(),
    Pvalue_All = numeric(),
    Pvalue_Up = numeric(),
    Pvalue_Down = numeric(),
    Pvalue_Opposite_Up_Bulk =  numeric(),
    Pvalue_Opposite_Down_Bulk =  numeric(),
    Relationship = character(),
    Nb_LINCS_DE = integer(),
    Nb_Bulk_DE = integer(),
    Nb_Common_DE = integer()
    ))

    # Define gene sets
    lincs_up <- names(lincs_scores[lincs_scores > 1.3])
    bulk_up <- names(bulk_scores[bulk_scores > 1.3])
    lincs_down <- names(lincs_scores[lincs_scores < -1.3])
    bulk_down <- names(bulk_scores[bulk_scores < -1.3])
    
    overlap_all <- intersect(lincs_de, bulk_de)
    overlap_up <- intersect(lincs_up, bulk_up)
    overlap_down <- intersect(lincs_down, bulk_down)
    overlap_opposite_up_bulk <- intersect(lincs_down, bulk_up)
    overlap_opposite_down_bulk <- intersect(lincs_up, bulk_down)

    # Perform Fisher's exact tests
    total_genes <- length(common_genes)
    p_all <- test_overlap_significance(total_genes, length(lincs_de), length(bulk_de), length(overlap_all))
    p_up <- test_overlap_significance(total_genes, length(lincs_up), length(bulk_up), length(overlap_up))
    p_down <- test_overlap_significance(total_genes, length(lincs_down), length(bulk_down), length(overlap_down))
    p_opposite_up_bulk <- test_overlap_significance(total_genes, length(lincs_down), length(bulk_up), length(overlap_opposite_up_bulk))
    p_opposite_down_bulk <- test_overlap_significance(total_genes, length(lincs_up), length(bulk_down), length(overlap_opposite_down_bulk))

    # Determine relationship label
    relationship <- "No Significance"
    if ((!is.na(p_up) && p_up < 0.05) | (!is.na(p_down) && p_down < 0.05)) {
        relationship <- "Similar"
    }
    if ((!is.na(p_opposite_up_bulk) && p_opposite_up_bulk < 0.05) | 
        (!is.na(p_opposite_down_bulk) && p_opposite_down_bulk < 0.05)) {
        relationship <- "Opposite"
    }


    # Return result as a data.table
    return(data.table(
        LINCS_Condition = lincs_condition,
        Bulk_Condition = bulk_condition,
        Pvalue_All = p_all,
        Pvalue_Up = p_up,
        Pvalue_Down = p_down,
        Pvalue_Opposite_Up_Bulk = p_opposite_up_bulk,
        Pvalue_Opposite_Down_Bulk = p_opposite_down_bulk,
        Relationship = relationship,
        Nb_LINCS_DE = length(lincs_de),
        Nb_Bulk_DE = length(bulk_de),
        Nb_Common_DE = length(overlap_all)
    ))
}

# Main function to compare all condition pairs
compute_pairwise_tests <- function(lincs_data, bulk_data, output_file) {
    lincs_conditions <- colnames(lincs_data)[2:ncol(lincs_data)]
    bulk_conditions <- colnames(bulk_data)[2:ncol(bulk_data)]
    # Convert data tables into named lists of conditions (each condition as a named vector of gene scores)
    lincs_list <- lapply(lincs_conditions, function(cond) {
        setNames(lincs_data[[cond]], lincs_data$Gene_ID)
    })
    names(lincs_list) <- lincs_conditions

    bulk_list <- lapply(bulk_conditions, function(cond) {
        setNames(bulk_data[[cond]], bulk_data$Gene_ID)
    })
    names(bulk_list) <- bulk_conditions

    # Create all possible pairwise condition comparisons
    condition_pairs <- expand.grid(lincs_conditions, bulk_conditions, stringsAsFactors = FALSE)

    # Run tests in parallel for all condition pairs
    results <- mclapply(1:nrow(condition_pairs), function(idx) {
        lincs_condition <- condition_pairs[idx, 1]
        bulk_condition <- condition_pairs[idx, 2]

        # Extract score vectors for this condition pair
        lincs_scores <- setNames(lincs_data[[lincs_condition]], lincs_data$Gene_ID)
        bulk_scores <- setNames(bulk_data[[bulk_condition]], bulk_data$Gene_ID)

        compute_overlap_tests(lincs_scores, bulk_scores, lincs_condition, bulk_condition)
    }, mc.cores = threads)  # Use multiple CPU cores

    # Combine results into a single data.table
    results <- rbindlist(results, fill = TRUE)
    
    # Save output
    fwrite(results, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Load data
lincs_data <- fread(snakemake@input[["lincs"]], header = TRUE)
bulk_data <- fread(snakemake@input[["bulk"]], header = TRUE)

lincs_data <- na.omit(lincs_data)
bulk_data <- na.omit(bulk_data)

threads <- snakemake@threads[[1]]

# Run pairwise tests
if(nrow(bulk_data) > 2 & nrow(lincs_data) > 2){
    compute_pairwise_tests(lincs_data, bulk_data, snakemake@output[[1]])
}











# # Load required libraries
# library(data.table)
# library(dplyr)
# library(RRHO)

# # Fisher’s Exact Test for Overlap Significance
# test_overlap_significance <- function(total_genes, list1_size, list2_size, overlap_size) {
#     # Ensure values are valid and non-negative
#     if (overlap_size < 0) {
#         print("❌ Error: overlap_size is negative. Setting to 0.")
#         overlap_size <- 0
#     }
#     if (overlap_size > list1_size) {
#         print("⚠️ Warning: overlap_size > list1_size. Adjusting overlap_size.")
#         overlap_size <- list1_size
#     }
#     if (overlap_size > list2_size) {
#         print("⚠️ Warning: overlap_size > list2_size. Adjusting overlap_size.")
#         overlap_size <- list2_size
#     }

#     if (any(!is.finite(c(overlap_size, list1_size, list2_size, total_genes)))) {
#         print("❌ Error: Non-finite (NA, NaN, Inf) values detected in Fisher test.")
#         return(NA)
#     }

#     print(paste("Running Fisher test: overlap =", overlap_size, 
#                 "list1_size =", list1_size, 
#                 "list2_size =", list2_size, 
#                 "total_genes =", total_genes))

#     fisher_test <- fisher.test(matrix(c(
#         overlap_size,                 # Genes in both lists
#         list1_size - overlap_size,     # Genes in list1 but not in list2
#         list2_size - overlap_size,     # Genes in list2 but not in list1
#         total_genes - list1_size - list2_size + overlap_size  # Genes in neither list
#     ), nrow = 2, byrow = TRUE))

#     return(fisher_test$p.value)
# }

# compute_rrho_enrichment <- function(lincs_data, bulk_data, gene_metadata_file, test_to_do, output_file) {
#     # Select common genes
#     common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    
#     if (length(common_genes) < 100) {
#         print("⚠️ Not enough common genes, skipping RRHO analysis.")
#         return()
#     }
    
#     lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
#     bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]

#     # Handle landmark genes if required
#     # if (test == 'landmark') {
#     #     gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
#     #     common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
#     #     lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
#     #     bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
#     # }

#     # Convert data to matrices
#     lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
#     bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

#     rownames(lincs_matrix) <- lincs_data$Gene_ID
#     rownames(bulk_matrix) <- bulk_data$Gene_ID

#     # Define the percentage of genes to retain (e.g., 50%)
#     top_percent <- 0.50

#     # # Define threshold using quantiles
#     # zscore_threshold_lincs <- quantile(abs(lincs_rank_metric), probs = (1 - top_percent))
#     # zscore_threshold_bulk  <- quantile(abs(bulk_rank_metric), probs = (1 - top_percent))

#     # # Select genes that exceed the threshold in each dataset
#     # top_genes_lincs <- names(lincs_rank_metric[abs(lincs_rank_metric) >= zscore_threshold_lincs])
#     # top_genes_bulk  <- names(bulk_rank_metric[abs(bulk_rank_metric) >= zscore_threshold_bulk])

#     # # Combine unique top genes from both datasets
#     # top_genes <- unique(c(top_genes_lincs, top_genes_bulk))

#     # Create an empty list to store results
#     results_list <- list()

#     for (i in colnames(lincs_matrix)) {
#         for (j in colnames(bulk_matrix)) {

#             # Convert matrix columns to named numeric vectors
#             ranked_lincs <- setNames(as.numeric(lincs_matrix[, i]), rownames(lincs_matrix))
#             ranked_bulk <- setNames(as.numeric(bulk_matrix[, j]), rownames(bulk_matrix))

#             # Remove NA values before computing quantiles
#             ranked_lincs <- ranked_lincs[!is.na(ranked_lincs)]
#             ranked_bulk <- ranked_bulk[!is.na(ranked_bulk)]

#             # Ensure only common genes are present
#             inter <- intersect(names(ranked_lincs), names(ranked_bulk))
#             ranked_lincs <- ranked_lincs[inter]
#             ranked_bulk <- ranked_bulk[inter]

#             if (test_to_do == 'landmark') {
#                 gene_lincs <- names(ranked_lincs[abs(ranked_lincs) >= 1.3])
#                 gene_bulk <- names(ranked_bulk[abs(ranked_bulk) >= 1.3])
#                 all_genes <- c(gene_lincs, gene_bulk)
#                 ranked_lincs <- ranked_lincs[all_genes]
#                 ranked_bulk <- ranked_bulk[all_genes]
#             }

#             # ranked_lincs <- ranked_lincs[abs(ranked_lincs) >= 1.3]
#             # ranked_bulk <- ranked_bulk[abs(ranked_bulk) >= 1.3]

#             # print(ranked_lincs)
#             # print(ranked_bulk)



#             if (length(inter) == 0) {
#                 print("⚠️ No overlapping genes after filtering, skipping.")
#                 next
#             }

#             df_lincs <- data.frame(Gene_ID = names(ranked_lincs), Score = ranked_lincs)
#             df_bulk <- data.frame(Gene_ID = names(ranked_bulk), Score = ranked_bulk)

#             if (nrow(df_lincs) == 0 || nrow(df_bulk) == 0) {
#                 print("⚠️ No valid Z-score data after filtering, skipping.")
#                 next
#             }

#             df_lincs <- df_lincs[order(df_lincs$Score, decreasing = TRUE),]
#             df_bulk <- df_bulk[order(df_bulk$Score, decreasing = TRUE),]

#             test_variants <- list(
#                 list(df_lincs, df_bulk, "Similar"),
#                 list(df_lincs %>% mutate(Score = -Score), df_bulk %>% mutate(Score = -Score), "Similar"),
#                 list(df_lincs, df_bulk %>% mutate(Score = -Score), "Opposite"),
#                 list(df_lincs %>% mutate(Score = -Score), df_bulk, "Opposite")
#             )

#             actual_stepsize <- 50

#             for (test in test_variants) {
#                 df_test_lincs <- test[[1]]
#                 df_test_lincs <- df_test_lincs[order(df_test_lincs$Score, decreasing = TRUE),]
#                 df_test_bulk <- test[[2]]
#                 df_test_bulk <- df_test_bulk[order(df_test_bulk$Score, decreasing = TRUE),]
#                 trend_type <- test[[3]]

#                 rrho_result <- tryCatch({
#                     RRHO(
#                         list1 = df_test_lincs,
#                         list2 = df_test_bulk,
#                         alternative = "enrichment",
#                         stepsize = actual_stepsize,
#                         log10.ind = FALSE, 
#                         BY = TRUE
#                     )
#                 }, error = function(e) {
#                     print(paste("❌ RRHO failed for:", i, "vs", j, "- Error:", e$message))
#                     return(NULL)
#                 })

#                 if (is.null(rrho_result) || is.null(rrho_result$hypermat)) {
#                     print("⚠️ RRHO failed, skipping this pair.")
#                     next
#                 }

#                 significance_cutoff <- 0.05
#                 region <- exp(-rrho_result$hypermat)
#                 sig_thresholds <- which(region < significance_cutoff, arr.ind = TRUE)

#                 if (nrow(sig_thresholds) > 0) {
#                     for (z in 1:nrow(sig_thresholds)) {
#                         pval_threshold1 <- sig_thresholds[z, 1]
#                         pval_threshold2 <- sig_thresholds[z, 2]

#                         threshold1 <- sig_thresholds[z, 1] * actual_stepsize
#                         threshold2 <- sig_thresholds[z, 2] * actual_stepsize

#                         if (threshold1 > nrow(df_test_lincs)) {
#                             threshold1 <- nrow(df_test_lincs)
#                         }

#                         if (threshold2 > nrow(df_test_bulk)) {
#                             threshold2 <- nrow(df_test_bulk)
#                         }

#                         genes_lincs <- df_test_lincs$Gene_ID[1:threshold1]
#                         genes_bulk <- df_test_bulk$Gene_ID[1:threshold2]
#                         common_genes <- intersect(genes_lincs, genes_bulk)

#                         fisher_pval <- test_overlap_significance(
#                             total_genes = length(unique(c(df_lincs$Gene_ID, df_bulk$Gene_ID))),
#                             list1_size = length(genes_lincs),
#                             list2_size = length(genes_bulk),
#                             overlap_size = length(common_genes)
#                         )

#                         results_list <- append(results_list, list(data.table(
#                             LINCS_Condition = i,
#                             Bulk_Condition = j,
#                             Pvalue = region[pval_threshold1, pval_threshold2],
#                             Overlap_Pvalue = fisher_pval,
#                             Trend = trend_type,
#                             LINCS_nbGenes = threshold1,
#                             Bulk_nbGenes = threshold2,
#                             Nb_common_genes = length(common_genes),
#                             Common_genes = paste(common_genes, collapse = ',')
#                         )))
#                     }
#                 }
#             }
#         }
#     }

#     results_df <- if (length(results_list) == 0) data.table() else rbindlist(results_list, fill = TRUE)
#     fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
# }

# lincs_data <- fread(snakemake@input[["lincs_data"]], header = TRUE)
# bulk_data <- fread(snakemake@input[["bulk_data"]], header = TRUE)

# compute_rrho_enrichment(lincs_data, bulk_data, snakemake@input[["gene_metadata_file"]], snakemake@params[["test_to_do"]], snakemake@output[[1]])
