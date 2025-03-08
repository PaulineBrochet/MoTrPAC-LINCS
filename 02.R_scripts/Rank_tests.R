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

    # Ensure the column names match properly
    lincs_matrix <- as.matrix(lincs_data[,-1, with=FALSE])
    bulk_matrix <- as.matrix(bulk_data[,-1, with=FALSE])

    rownames(lincs_matrix) <- lincs_data$Gene_ID
    rownames(bulk_matrix) <- bulk_data$Gene_ID

    # Create an empty list to store results
    results_list <- list()

    # Compute pairwise RRHO
    for (i in colnames(lincs_matrix)) {
        for (j in colnames(bulk_matrix)) {
            
            # Rank genes by z-score or logFC (assuming values are already z-scores)
            ranked_lincs <- sort(setNames(lincs_matrix[, i], rownames(lincs_matrix)), decreasing = TRUE)
            ranked_bulk <- sort(setNames(bulk_matrix[, j], rownames(bulk_matrix)), decreasing = TRUE)
            ranked_lincs <- ranked_lincs[is.finite(ranked_lincs)]  # Remove Inf values
            ranked_lincs <- ranked_lincs[!is.na(ranked_lincs)]     # Remove NA values
            ranked_bulk <- ranked_bulk[is.finite(ranked_bulk)]
            ranked_bulk <- ranked_bulk[!is.na(ranked_bulk)]

            inter <- intersect(names(ranked_lincs), names(ranked_bulk))
            ranked_lincs <- ranked_lincs[names(ranked_lincs) %in% inter]
            ranked_bulk <- ranked_bulk[names(ranked_bulk) %in% inter]

            print('lincs')
            print(str(ranked_lincs))  # Check structure
            print('bulk')
            print(str(ranked_bulk))  # Check structure

            # Run RRHO analysis
            rrho_result <- RRHO(
                list1 = ranked_lincs,
                list2 = ranked_bulk,
                alternative = "enrichment"  # Looking for shared upregulated/downregulated genes
            )

            # Extract the most significant overlap p-value
            min_pval <- min(rrho_result$hypermat, na.rm = TRUE)  # Smallest (most significant) p-value
            max_enrichment <- -log10(min_pval)  # Log-transformed for interpretability
            
            # Store results
            results_list <- append(results_list, list(data.table(
                LINCS_Condition = i,
                Bulk_Condition = j,
                Min_Pvalue = min_pval,
                Max_Enrichment = max_enrichment
            )))
        }
    }

    # Combine results into a single dataframe
    results_df <- rbindlist(results_list)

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
