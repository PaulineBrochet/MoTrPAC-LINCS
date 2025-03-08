# Load required libraries
library(data.table)
library(dplyr)
library(RRHO)

compute_rrho_enrichment <- function(lincs_data, bulk_data, gene_metadata_file, test, output_file) {
    # Select common genes
    common_genes <- intersect(lincs_data$Gene_ID, bulk_data$Gene_ID)
    
    if (length(common_genes) < 100) {
        print("⚠️ Not enough common genes, skipping RRHO analysis.")
        return()
    }
    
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

    # Define the percentage of genes to retain (e.g., 10%)
    top_percent <- 0.25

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

            # Convert to data frames for RRHO
            df_lincs <- data.frame(Gene_ID = names(ranked_lincs), Score = ranked_lincs)
            df_bulk <- data.frame(Gene_ID = names(ranked_bulk), Score = ranked_bulk)

            # **Ensure no missing values before computing quantiles**
            if (nrow(df_lincs) == 0 || nrow(df_bulk) == 0) {
                print("⚠️ No valid Z-score data after filtering, skipping.")
                next
            }

            # **Select top 10% highest absolute Z-score genes from each dataset**
            top_lincs <- quantile(abs(df_lincs$Score), 1 - top_percent, na.rm = TRUE)
            top_bulk <- quantile(abs(df_bulk$Score), 1 - top_percent, na.rm = TRUE)

            df_lincs <- df_lincs %>% filter(abs(Score) >= top_lincs)
            df_bulk <- df_bulk %>% filter(abs(Score) >= top_bulk)

            # **Keep only genes present in at least one top set**
            # selected_genes <- unique(c(df_lincs_tmp$Gene_ID, df_bulk_tmp$Gene_ID))
            # df_lincs <- df_lincs %>% filter(Gene_ID %in% selected_genes)
            # df_bulk <- df_bulk %>% filter(Gene_ID %in% selected_genes)

            # **Ensure datasets are not empty after filtering**
            if (nrow(df_lincs) == 0 || nrow(df_bulk) == 0) {
                print("⚠️ No significant genes remaining after filtering, skipping.")
                next
            }

            df_lincs <- df_lincs[order(abs(df_lincs$Score), decreasing = TRUE),]
            df_bulk <- df_bulk[order(abs(df_bulk$Score), decreasing = TRUE),]

            ########## Similar trend
 
            # **Adjust stepsize dynamically**
            actual_stepsize <- 25

            # **Run RRHO with error handling**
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

            # Extract region pvalues
            significance_cutoff <- 0.05
            region <- exp(-rrho_result$hypermat)
            sig_thresholds <- which(region < significance_cutoff, arr.ind = TRUE)
            similar_cutoff_range <- 2
            if(nrow(sig_thresholds) > 0){
                for(z in 1:nrow(sig_thresholds)){
                    threshold1 <- sig_thresholds[z, 1]  # Threshold for lzst1
                    threshold2 <- sig_thresholds[z, 2]  # Threshold for list2
                    if (abs(threshold1 - threshold2) <= similar_cutoff_range) {
                        genes_lincs <- paste(df_lincs$Gene_ID[1:(threshold1*actual_stepsize)], collapse = ',')
                        genes_bulk <- paste(df_bulk$Gene_ID[1:(threshold2*actual_stepsize)], collapse = ',')

                        # Store results
                        results_list <- append(results_list, list(data.table(
                            LINCS_Condition = i,
                            Bulk_Condition = j,
                            Pvalue = region[threshold1, threshold2],
                            Trend = 'Similar',
                            LINCS_nbGenes = threshold1*actual_stepsize,
                            Bulk_nbGenes = threshold2*actual_stepsize,
                            LINCS_genes = genes_lincs,
                            Bulk_genes = genes_bulk
                        )))
                    }
                }
            }

            ############ Opposite trend
           df_bulk$Score <- -df_bulk$Score
            df_bulk <- df_bulk[order(abs(df_bulk$Score), decreasing = TRUE),]
           # **Run RRHO with error handling**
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

            # Extract region pvalues
            significance_cutoff <- 0.05
            region <- exp(-rrho_result$hypermat)
            sig_thresholds <- which(region < significance_cutoff, arr.ind = TRUE)
            similar_cutoff_range <- 2
            if(nrow(sig_thresholds) > 0){
                for(z in 1:nrow(sig_thresholds)){
                    threshold1 <- sig_thresholds[z, 1]  # Threshold for list1
                    threshold2 <- sig_thresholds[z, 2]  # Threshold for list2
                    if (abs(threshold1 - threshold2) <= similar_cutoff_range) {
                        genes_lincs <- paste(df_lincs$Gene_ID[1:(threshold1*actual_stepsize)], collapse = ',')
                        genes_bulk <- paste(df_bulk$Gene_ID[1:(threshold2*actual_stepsize)], collapse = ',')

                        # Store results
                        results_list <- append(results_list, list(data.table(
                            LINCS_Condition = i,
                            Bulk_Condition = j,
                            Pvalue = region[threshold1, threshold2],
                            Trend = 'Opposite',
                            LINCS_nbGenes = threshold1*actual_stepsize,
                            Bulk_nbGenes = threshold2*actual_stepsize,
                            LINCS_genes = genes_lincs,
                            Bulk_genes = genes_bulk
                        )))
                    }
                }
            }
        }
    }

    # Save results
    if (length(results_list) == 0) {
        results_df <- data.table(LINCS_Condition=character(), Bulk_Condition=character(), Min_Hyper_Pvalue=numeric(), FWER_Pvalue=numeric())
    } else {
        results_df <- rbindlist(results_list, fill = TRUE)
    }
    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# **Run Snakemake Input Parameters**
lincs_data <- fread(snakemake@input[["lincs_data"]], header = TRUE)
bulk_data <- fread(snakemake@input[["bulk_data"]], header = TRUE)

compute_rrho_enrichment(lincs_data, bulk_data, snakemake@input[["gene_metadata_file"]], snakemake@params[["test"]], snakemake@output[[1]])
