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

            # Compute the 75th percentile cutoff on absolute values
            cutoff_lincs <- quantile(abs(df_lincs$Score), 0.75)
            cutoff_bulk <- quantile(abs(df_bulk$Score), 0.75)

            # Filter genes based on absolute z-score, but keep original signs
            df_lincs <- df_lincs %>% filter(abs(Score) > cutoff_lincs)
            df_bulk <- df_bulk %>% filter(abs(Score) > cutoff_bulk)

            # Limit to a max of 2500 genes
            df_lincs <- df_lincs %>% arrange(desc(abs(Score))) %>% head(2500)
            df_bulk <- df_bulk %>% arrange(desc(abs(Score))) %>% head(2500)

            # Run RRHO analysis
            print(paste("Running RRHO for:", i, "vs", j))
            rrho_result <- RRHO(
                list1 = df_lincs,
                list2 = df_bulk,
                alternative = "enrichment",
                stepsize = 100
            )

            # Check RRHO output before extracting p-values
            if (!is.null(rrho_result) && !is.null(rrho_result$hypermat)) {
                # Extract all significant p-values
                significant_indices <- which(rrho_result$hypermat < 1e-5, arr.ind = TRUE)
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
                    enrichment_pval <- rrho_result$hypermat[row_idx, col_idx]

                    # Fix extreme p-values (replace near-zero values with 1e-100)
                    if (enrichment_pval < 1e-100) {
                        enrichment_pval <- 1e-100
                    }

                    # Define enrichment direction
                    effect_direction <- ifelse(row_idx > col_idx, "Opposite", "Similar")

                    # **Extract the true enriched genes**
                    enriched_lincs_genes <- df_lincs$Gene_ID[1:row_idx]
                    enriched_bulk_genes <- df_bulk$Gene_ID[1:col_idx]
                    leading_edge_genes <- intersect(enriched_lincs_genes, enriched_bulk_genes)

                    # **Filter genes that are actually driving the enrichment**
                    if (length(leading_edge_genes) == 0) {
                        leading_edge_genes <- "No significant genes"
                    }

                    # Store the p-value and result
                    raw_pvals <- c(raw_pvals, enrichment_pval)
                    enrichment_results[[k]] <- data.table(
                        LINCS_Condition = i,
                        Bulk_Condition = j,
                        Raw_Pvalue = enrichment_pval,  # Store uncorrected p-value
                        Effect_Direction = effect_direction,
                        Enriched_Genes = paste(leading_edge_genes, collapse=",")
                    )
                }

                # Apply Benjamini-Hochberg (BH) FDR correction
                adj_pvals <- p.adjust(raw_pvals, method = "BH")

                # Update results with corrected p-values
                for (k in seq_along(enrichment_results)) {
                    enrichment_results[[k]][, Adj_Pvalue := adj_pvals[k]]
                    results_list <- append(results_list, list(enrichment_results[[k]]))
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
