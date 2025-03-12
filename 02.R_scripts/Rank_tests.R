# Load required libraries
library(data.table)
library(dplyr)
library(RRHO)

# Fisher’s Exact Test for Overlap Significance
test_overlap_significance <- function(total_genes, list1_size, list2_size, overlap_size) {
    # Ensure values are valid and non-negative
    if (overlap_size < 0) {
        print("❌ Error: overlap_size is negative. Setting to 0.")
        overlap_size <- 0
    }
    if (overlap_size > list1_size) {
        print("⚠️ Warning: overlap_size > list1_size. Adjusting overlap_size.")
        overlap_size <- list1_size
    }
    if (overlap_size > list2_size) {
        print("⚠️ Warning: overlap_size > list2_size. Adjusting overlap_size.")
        overlap_size <- list2_size
    }

    if (any(!is.finite(c(overlap_size, list1_size, list2_size, total_genes)))) {
        print("❌ Error: Non-finite (NA, NaN, Inf) values detected in Fisher test.")
        return(NA)
    }

    print(paste("Running Fisher test: overlap =", overlap_size, 
                "list1_size =", list1_size, 
                "list2_size =", list2_size, 
                "total_genes =", total_genes))

    fisher_test <- fisher.test(matrix(c(
        overlap_size,                 # Genes in both lists
        list1_size - overlap_size,     # Genes in list1 but not in list2
        list2_size - overlap_size,     # Genes in list2 but not in list1
        total_genes - list1_size - list2_size + overlap_size  # Genes in neither list
    ), nrow = 2, byrow = TRUE))

    return(fisher_test$p.value)
}

compute_rrho_enrichment <- function(lincs_data, bulk_data, gene_metadata_file, test_to_do, output_file) {
    # Select common genes
    common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    
    if (length(common_genes) < 100) {
        print("⚠️ Not enough common genes, skipping RRHO analysis.")
        return()
    }
    
    lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
    bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]

    # Handle landmark genes if required
    # if (test == 'landmark') {
    #     gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
    #     common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
    #     lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
    #     bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    # }

    # Convert data to matrices
    lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
    bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Define the percentage of genes to retain (e.g., 50%)
    top_percent <- 0.50

    # # Define threshold using quantiles
    # zscore_threshold_lincs <- quantile(abs(lincs_rank_metric), probs = (1 - top_percent))
    # zscore_threshold_bulk  <- quantile(abs(bulk_rank_metric), probs = (1 - top_percent))

    # # Select genes that exceed the threshold in each dataset
    # top_genes_lincs <- names(lincs_rank_metric[abs(lincs_rank_metric) >= zscore_threshold_lincs])
    # top_genes_bulk  <- names(bulk_rank_metric[abs(bulk_rank_metric) >= zscore_threshold_bulk])

    # # Combine unique top genes from both datasets
    # top_genes <- unique(c(top_genes_lincs, top_genes_bulk))

    # Create an empty list to store results
    results_list <- list()

    for (i in colnames(lincs_matrix)) {
        for (j in colnames(bulk_matrix)) {

            # Convert matrix columns to named numeric vectors
            ranked_lincs <- setNames(as.numeric(lincs_matrix[, i]), rownames(lincs_matrix))
            ranked_bulk <- setNames(as.numeric(bulk_matrix[, j]), rownames(bulk_matrix))

            # Remove NA values before computing quantiles
            ranked_lincs <- ranked_lincs[!is.na(ranked_lincs)]
            ranked_bulk <- ranked_bulk[!is.na(ranked_bulk)]

            # Ensure only common genes are present
            inter <- intersect(names(ranked_lincs), names(ranked_bulk))
            ranked_lincs <- ranked_lincs[inter]
            ranked_bulk <- ranked_bulk[inter]

            if (test_to_do == 'landmark') {
                gene_lincs <- names(ranked_lincs[abs(ranked_lincs) >= 1.3])
                gene_bulk <- names(ranked_bulk[abs(ranked_bulk) >= 1.3])
                all_genes <- c(gene_lincs, gene_bulk)
                ranked_lincs <- ranked_lincs[all_genes]
                ranked_bulk <- ranked_bulk[all_genes]
            }

            # ranked_lincs <- ranked_lincs[abs(ranked_lincs) >= 1.3]
            # ranked_bulk <- ranked_bulk[abs(ranked_bulk) >= 1.3]

            # print(ranked_lincs)
            # print(ranked_bulk)



            if (length(inter) == 0) {
                print("⚠️ No overlapping genes after filtering, skipping.")
                next
            }

            df_lincs <- data.frame(Gene_ID = names(ranked_lincs), Score = ranked_lincs)
            df_bulk <- data.frame(Gene_ID = names(ranked_bulk), Score = ranked_bulk)

            if (nrow(df_lincs) == 0 || nrow(df_bulk) == 0) {
                print("⚠️ No valid Z-score data after filtering, skipping.")
                next
            }

            df_lincs <- df_lincs[order(df_lincs$Score, decreasing = TRUE),]
            df_bulk <- df_bulk[order(df_bulk$Score, decreasing = TRUE),]

            test_variants <- list(
                list(df_lincs, df_bulk, "Similar"),
                list(df_lincs %>% mutate(Score = -Score), df_bulk %>% mutate(Score = -Score), "Similar"),
                list(df_lincs, df_bulk %>% mutate(Score = -Score), "Opposite"),
                list(df_lincs %>% mutate(Score = -Score), df_bulk, "Opposite")
            )

            actual_stepsize <- 50

            for (test in test_variants) {
                df_test_lincs <- test[[1]]
                df_test_lincs <- df_test_lincs[order(df_test_lincs$Score, decreasing = TRUE),]
                df_test_bulk <- test[[2]]
                df_test_bulk <- df_test_bulk[order(df_test_bulk$Score, decreasing = TRUE),]
                trend_type <- test[[3]]

                rrho_result <- tryCatch({
                    RRHO(
                        list1 = df_test_lincs,
                        list2 = df_test_bulk,
                        alternative = "enrichment",
                        stepsize = actual_stepsize,
                        log10.ind = FALSE, 
                        BY = TRUE
                    )
                }, error = function(e) {
                    print(paste("❌ RRHO failed for:", i, "vs", j, "- Error:", e$message))
                    return(NULL)
                })

                if (is.null(rrho_result) || is.null(rrho_result$hypermat)) {
                    print("⚠️ RRHO failed, skipping this pair.")
                    next
                }

                significance_cutoff <- 0.05
                region <- exp(-rrho_result$hypermat)
                sig_thresholds <- which(region < significance_cutoff, arr.ind = TRUE)

                if (nrow(sig_thresholds) > 0) {
                    for (z in 1:nrow(sig_thresholds)) {
                        pval_threshold1 <- sig_thresholds[z, 1]
                        pval_threshold2 <- sig_thresholds[z, 2]

                        threshold1 <- sig_thresholds[z, 1] * actual_stepsize
                        threshold2 <- sig_thresholds[z, 2] * actual_stepsize

                        if (threshold1 > nrow(df_test_lincs)) {
                            threshold1 <- nrow(df_test_lincs)
                        }

                        if (threshold2 > nrow(df_test_bulk)) {
                            threshold2 <- nrow(df_test_bulk)
                        }

                        genes_lincs <- df_test_lincs$Gene_ID[1:threshold1]
                        genes_bulk <- df_test_bulk$Gene_ID[1:threshold2]
                        common_genes <- intersect(genes_lincs, genes_bulk)

                        fisher_pval <- test_overlap_significance(
                            total_genes = length(unique(c(df_lincs$Gene_ID, df_bulk$Gene_ID))),
                            list1_size = length(genes_lincs),
                            list2_size = length(genes_bulk),
                            overlap_size = length(common_genes)
                        )

                        results_list <- append(results_list, list(data.table(
                            LINCS_Condition = i,
                            Bulk_Condition = j,
                            Pvalue = region[pval_threshold1, pval_threshold2],
                            Overlap_Pvalue = fisher_pval,
                            Trend = trend_type,
                            LINCS_nbGenes = threshold1,
                            Bulk_nbGenes = threshold2,
                            Nb_common_genes = length(common_genes),
                            Common_genes = paste(common_genes, collapse = ',')
                        )))
                    }
                }
            }
        }
    }

    results_df <- if (length(results_list) == 0) data.table() else rbindlist(results_list, fill = TRUE)
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

lincs_data <- fread(snakemake@input[["lincs_data"]], header = TRUE)
bulk_data <- fread(snakemake@input[["bulk_data"]], header = TRUE)

compute_rrho_enrichment(lincs_data, bulk_data, snakemake@input[["gene_metadata_file"]], snakemake@params[["test_to_do"]], snakemake@output[[1]])
