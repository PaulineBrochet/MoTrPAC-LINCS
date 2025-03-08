# Load required libraries
library(data.table)
library(dplyr)
library(RRHO)

compute_rrho_enrichment <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file) {
    # Select common genes
    common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
    bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]

    # Handle landmark genes if required
    if (test == 'landmark') {
        gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
        common_genes <- common_genes[common_genes %in% gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']]
        lincs_data <- lincs_data[lincs_data$Gene_ID %in% common_genes, ]
        bulk_data <- bulk_data[bulk_data$Gene_ID %in% common_genes, ]
    }

    # Convert data to matrices
    lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
    bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Define a fixed Z-score cutoff for filtering (default: |Z| > 1.96)
    z_cutoff <- 1.96  

    # Create an empty list to store results
    results_list <- list()

    for (i in colnames(lincs_matrix)) {
        for (j in colnames(bulk_matrix)) {

            # Convert matrix columns to named numeric vectors
            ranked_lincs <- setNames(as.numeric(lincs_matrix[, i]), rownames(lincs_matrix))
            ranked_bulk <- setNames(as.numeric(bulk_matrix[, j]), rownames(bulk_matrix))

            # Remove Inf and NA values
            ranked_lincs <- ranked_lincs[is.finite(ranked_lincs) & !is.na(ranked_lincs)]
            ranked_bulk <- ranked_bulk[is.finite(ranked_bulk) & !is.na(ranked_bulk)]

            # Find common genes
            inter <- intersect(names(ranked_lincs), names(ranked_bulk))
            if (length(inter) < 100) {
                print(paste("⚠️ Skipping RRHO for:", i, "vs", j, "- Not enough common genes"))
                next
            }
            ranked_lincs <- ranked_lincs[inter]
            ranked_bulk <- ranked_bulk[inter]

            # Convert to data frames for RRHO
            df_lincs <- data.frame(Gene_ID = names(ranked_lincs), Score = ranked_lincs)
            df_bulk <- data.frame(Gene_ID = names(ranked_bulk), Score = ranked_bulk)

            # **Filter genes based on absolute Z-score threshold**
            df_lincs <- df_lincs %>% filter(abs(Score) > z_cutoff)
            df_bulk <- df_bulk %>% filter(abs(Score) > z_cutoff)

            # **Limit to max 2500 genes to control computational cost**
            df_lincs <- df_lincs %>% arrange(desc(abs(Score))) %>% head(2500)
            df_bulk <- df_bulk %>% arrange(desc(abs(Score))) %>% head(2500)

            # **Adjust stepsize dynamically**
            actual_stepsize <- max(1, min(50, floor(length(inter) / 10)))  # Ensure valid stepsize
            if (actual_stepsize < 1) {
                print("⚠️ Skipping RRHO - Stepsize too large for dataset")
                next
            }

            # Run RRHO analysis
            print(paste("Running RRHO for:", i, "vs", j, "with stepsize =", actual_stepsize))
            rrho_result <- RRHO(
                list1 = df_lincs,
                list2 = df_bulk,
                alternative = "enrichment",
                stepsize = actual_stepsize,
                log10.ind = FALSE, 
                BY = TRUE
            )

            # Check RRHO output before extracting p-values
            if (!is.null(rrho_result) && !is.null(rrho_result$hypermat)) {
                # Convert -log(p) to actual p-values
                pval_matrix <- exp(-rrho_result$hypermat)

                # Extract all significant p-values (p ≤ 0.05)
                significant_indices <- which(pval_matrix <= 0.05, arr.ind = TRUE)
                if (length(significant_indices) == 0) {
                    print("⚠️ No significant RRHO enrichment found, skipping this pair.")
                    next
                }

                # Store all p-values before correction
                raw_pvals <- c()
                enrichment_results <- list()

                for (k in 1:nrow(significant_indices)) {
                    row_idx <- significant_indices[k, 1]
                    col_idx <- significant_indices[k, 2]
                    enrichment_pval <- pval_matrix[row_idx, col_idx]

                    # Extract the true enriched genes
                    enriched_lincs_genes <- df_lincs[1:min(row_idx, nrow(df_lincs)), ]
                    enriched_bulk_genes <- df_bulk[1:min(col_idx, nrow(df_bulk)), ]

                    # Ensure only common genes are considered for effect direction
                    common_enriched_genes <- inner_join(enriched_lincs_genes, enriched_bulk_genes, by = "Gene_ID")

                    # Compute Spearman correlation of Z-scores (ranking trend)
                    if (nrow(common_enriched_genes) > 10) {  # Ensure we have enough genes for correlation
                        correlation_test <- cor.test(common_enriched_genes$Score.x, common_enriched_genes$Score.y, method = "spearman")
                        effect_direction <- ifelse(correlation_test$estimate > 0, "Similar", "Opposite")
                    } else {
                        effect_direction <- "Undetermined"
                    }

                    # Ensure at least one gene is reported
                    leading_edge_genes <- common_enriched_genes$Gene_ID
                    if (length(leading_edge_genes) == 0) {
                        leading_edge_genes <- "No significant genes"
                    }

                    # Store the p-value and result
                    raw_pvals <- c(raw_pvals, enrichment_pval)
                    enrichment_results[[k]] <- data.table(
                        LINCS_Condition = i,
                        Bulk_Condition = j,
                        Pvalue = enrichment_pval,  # Store uncorrected p-value
                        Effect_Direction = effect_direction,
                        Enriched_Genes = paste(leading_edge_genes, collapse=",")
                    )
                }
            } else {
                print("⚠️ RRHO failed, skipping this pair.")
                next
            }
        }
    }

    # **Check if results_list is empty before calling rbindlist**
    if (length(results_list) == 0) {
        print("⚠️ No significant RRHO results found. Writing an empty results file.")
        results_df <- data.table(
            LINCS_Condition = character(),
            Bulk_Condition = character(),
            Raw_Pvalue = numeric(),
            Adj_Pvalue = numeric(),
            Effect_Direction = character(),
            Enriched_Genes = character()
        )
    } else {
        results_df <- rbindlist(results_list, fill = TRUE)
    }

    # Save results to file
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}


# **Snakemake input parameters**
lincs_data_file <- snakemake@input[["lincs_data"]]
bulk_data_file <- snakemake@input[["bulk_data"]]
gene_metadata_file <- snakemake@input[["gene_metadata_file"]]
test_type <- snakemake@params[["test"]]
output_file <- snakemake@output[[1]]

# **Read input files efficiently**
lincs_data <- fread(lincs_data_file, header = TRUE)
bulk_data <- fread(bulk_data_file, header = TRUE)

# **Run the RRHO enrichment function**
compute_rrho_enrichment(lincs_data, bulk_data, gene_metadata_file, test_type, output_file)
