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

    # Define a Z-score cutoff (lowered from 1.96 to 1.5)
    z_cutoff <- 1.5  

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
                print(paste("⚠️ Skipping RRHO for:", i, "vs", j, "- Not enough common genes (", length(inter), ")"))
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

            # **Adjust stepsize dynamically to avoid seq() errors**
            actual_stepsize <- max(1, min(50, floor(nrow(df_lincs) / 10), floor(nrow(df_bulk) / 10)))
            if (actual_stepsize < 1) {
                print("⚠️ Skipping RRHO - Stepsize too large for dataset")
                next
            }

            print(paste("📊 Dataset Size | LINCS:", nrow(df_lincs), "| Bulk:", nrow(df_bulk), "| Stepsize:", actual_stepsize))

            # **Run RRHO with Error Handling**
            rrho_result <- tryCatch({
                RRHO(
                    list1 = df_lincs,
                    list2 = df_bulk,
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

            # Convert -log(p) to actual p-values
            pval_matrix <- exp(-rrho_result$hypermat)

            # Extract all significant p-values (p ≤ 0.05)
            significant_indices <- which(pval_matrix <= 0.05, arr.ind = TRUE)
            if (length(significant_indices) == 0) {
                print("⚠️ No significant RRHO enrichment found, skipping this pair.")
                next
            }

            # Store all results
            for (k in 1:nrow(significant_indices)) {
                row_idx <- significant_indices[k, 1]
                col_idx <- significant_indices[k, 2]
                enrichment_pval <- pval_matrix[row_idx, col_idx]

                # Store result
                results_list <- append(results_list, list(data.table(
                    LINCS_Condition = i,
                    Bulk_Condition = j,
                    Pvalue = enrichment_pval
                )))
            }
        }
    }

    # Combine results
    if (length(results_list) == 0) {
        print("⚠️ No significant RRHO results found. Writing an empty results file.")
        results_df <- data.table(
            LINCS_Condition = character(),
            Bulk_Condition = character(),
            Pvalue = numeric()
        )
    } else {
        results_df <- rbindlist(results_list, fill = TRUE)
    }

    # Save results
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
lincs_data <- fread(snakemake@input[["lincs_data"]], header = TRUE)
bulk_data <- fread(snakemake@input[["bulk_data"]], header = TRUE)

compute_rrho_enrichment(lincs_data, bulk_data, snakemake@input[["gene_metadata_file"]], snakemake@params[["test"]], snakemake@output[[1]])
