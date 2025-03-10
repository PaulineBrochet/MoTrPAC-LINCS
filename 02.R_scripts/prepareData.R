# Load required libraries
library(data.table)
library(dplyr)
library(tidyr)
library(tools)
library(purrr)
library(MotrpacRatTraining6moData)
library(MotrpacRatTraining6mo)
library(pbmcapply)

compute_zscore <- function(expression_data_file, metadata_file, gene_metadata_file, data_type, output_file, output_file_2, num_threads) {
    print(paste("Running compute_zscore with data_type:", data_type))

    if (is.null(data_type) || data_type == "") {
        stop("Error: data_type is missing or empty!")
    }

    # Read expression data
    if (data_type != 'MoTrPAC') {
        ext <- tools::file_ext(expression_data_file)
        sep_char <- ifelse(ext == 'csv', ',', '\t')
        data <- data.frame(fread(expression_data_file, sep = sep_char, header = TRUE, fill = TRUE, quote = "\"", check.names = FALSE), check.names = FALSE)

        if (data_type != 'LINCS') {
            colnames(data) <- gsub("-", ".", colnames(data))
        }
        rownames(data) <- data[[1]]
        data[[1]] <- NULL

        # Read metadata
        ext_meta <- tools::file_ext(metadata_file)
        sep_meta <- ifelse(ext_meta == 'csv', ',', '\t')
        metadata <- data.frame(fread(metadata_file, sep = sep_meta, header = TRUE, check.names = FALSE))

        if (data_type != 'LINCS') {
            metadata$Sample <- gsub("-", ".", metadata$Sample)
            metadata <- metadata[metadata$Study == data_type, ]
        } else {
            metadata <- metadata[metadata$Sample %in% colnames(data),]
        }

        if (!"Sample" %in% colnames(metadata) || !"Group" %in% colnames(metadata)) {
            stop("Error: Metadata file must contain 'Sample' and 'Group' columns")
        }
    } else {
        # **For MoTrPAC data, load dataset based on `bulk` wildcard**
        tissue_name <- paste0("TRNSCRPT_", snakemake@wildcards[["bulk"]], "_NORM_DATA")  
        print(paste("Loading MoTrPAC dataset:", tissue_name))

        data <- get(tissue_name)
        rownames(data) <- data$feature_ID
        data$feature_ID <- data$feature <- data$tissue <- data$assay <- NULL

        # Load metadata
        metadata <- MotrpacRatTraining6moData::PHENO
        metadata <- unique(metadata[metadata$viallabel %in% colnames(data), c('viallabel', 'group', 'sex')])
        colnames(metadata) <- c('Sample', 'Group', 'Sex')
        metadata$Covariables <- rep('None', nrow(metadata))
        metadata <- metadata[, c('Sample', 'Sex', 'Group', 'Covariables')]
    }

    # Extract control samples
    control_samples <- metadata$Sample[metadata$Group == "control"]
    control_samples <- control_samples[control_samples %in% colnames(data)]
    control_data <- data[, colnames(data) %in% control_samples]

    if (ncol(control_data) == 0) {
        stop("Error: No matching control samples found in expression data!")
    }
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # Initialize Z-score matrices
    z_scores_matrix <- data.table(Gene_ID = rownames(data))
    adj_pval_matrix <- data.table(Gene_ID = rownames(data))

    # Compute case means & z-scores for each group
    case_metadata <- metadata %>%
        filter(Group != "control") %>%
        group_by(Group, Covariables, Sex) %>%
        summarise(case_samples = list(Sample), .groups = "drop")

    z_scores_list <- list()
    adj_pval_list <- list()

    for (i in 1:nrow(case_metadata)) {
        case <- case_metadata[i, ]
        case_samples <- unlist(case$case_samples)
        sample_cols <- intersect(colnames(data), case_samples)

        if (length(sample_cols) > 1) {
            case_mean <- rowMeans(data[, sample_cols], na.rm = TRUE)
            z_scores <- (case_mean - control_mean) / control_sd

            # Parallel Wilcoxon test using future_mapply
            p_values <- unlist(pbmclapply(rownames(data), function(gene) {
                case_vals <- as.numeric(na.omit(data[gene, sample_cols]))
                control_vals <- as.numeric(na.omit(data[gene, control_samples]))

                if (length(case_vals) > 1 & length(control_vals) > 1) {
                    return(wilcox.test(case_vals, control_vals, exact = FALSE)$p.value)
                } else {
                    return(NA)
                }
            }, mc.cores = num_threads))


            # Adjust p-values using BH correction
            adj_pvals <- p.adjust(p_values, method = "BH")

            # Compute transformation scores
            transformed_scores <- z_scores * -log10(p_values)
            transformed_scores[is.na(transformed_scores)] <- 0
            print(min(p_values))
            # Compute sign(z) * adj p-value
            sign_adj_pvals <- sign(z_scores) * (1 - adj_pvals)
            sign_adj_pvals[is.na(sign_adj_pvals)] <- 0

            colname <- paste(case$Group, case$Sex, case$Covariables, sep = "_")
            z_scores_list[[colname]] <- transformed_scores
            adj_pval_list[[colname]] <- sign_adj_pvals
        }
    }

    # Convert to data tables
    z_scores_dt <- as.data.table(do.call(cbind, z_scores_list))
    adj_pval_dt <- as.data.table(do.call(cbind, adj_pval_list))

    # Merge with gene IDs
    z_scores_matrix <- cbind(z_scores_matrix, z_scores_dt)
    adj_pval_matrix <- cbind(adj_pval_matrix, adj_pval_dt)

    # Convert to human gene symbol
    if (data_type == 'LINCS') {
        gene_metadata <- fread(gene_metadata_file, sep = '\t', header = TRUE)
        gene_metadata$gene_id <- as.character(gene_metadata$gene_id)
        setnames(gene_metadata, 'gene_id', 'Gene_ID')
        z_scores_matrix <- merge(z_scores_matrix, gene_metadata[, .(Gene_ID, gene_symbol)], by = "Gene_ID", all.x = TRUE)
        adj_pval_matrix <- merge(adj_pval_matrix, gene_metadata[, .(Gene_ID, gene_symbol)], by = "Gene_ID", all.x = TRUE)

        z_scores_matrix[, Gene_ID := gene_symbol]
        adj_pval_matrix[, Gene_ID := gene_symbol]

        z_scores_matrix$gene_symbol <- NULL
        adj_pval_matrix$gene_symbol <- NULL

        z_scores_matrix[, gene_symbol := NULL]
        adj_pval_matrix[, gene_symbol := NULL]
    } else {
        gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
        setnames(gene_metadata, 'RAT_ENSEMBL_ID', 'Gene_ID')
        z_scores_matrix <- merge(z_scores_matrix, gene_metadata, by = "Gene_ID", all.x = TRUE)
        adj_pval_matrix <- merge(adj_pval_matrix, gene_metadata, by = "Gene_ID", all.x = TRUE)

        z_scores_matrix[, Gene_ID := HUMAN_ORTHOLOG_SYMBOL]
        adj_pval_matrix[, Gene_ID := HUMAN_ORTHOLOG_SYMBOL]

        z_scores_matrix$HUMAN_ORTHOLOG_SYMBOL <- NULL
        adj_pval_matrix$HUMAN_ORTHOLOG_SYMBOL <- NULL

        z_scores_matrix <- z_scores_matrix[!is.na(Gene_ID)]
        adj_pval_matrix <- adj_pval_matrix[!is.na(Gene_ID)]
    }

    # Write outputs
    fwrite(z_scores_matrix, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
    fwrite(adj_pval_matrix, output_file_2, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
}

# Determine function to run
function_to_run <- snakemake@params[["function_name"]]
data_type <- snakemake@params[["dataset_type"]]

# Get number of available threads from Snakemake
num_threads <- snakemake@threads[[1]]

# Enable parallel execution
# plan(multisession, workers = num_threads)

if (function_to_run == "compute_zscore") {
    compute_zscore(
        expression_data_file = snakemake@input[["expression_data_file"]],
        metadata_file = snakemake@input[["metadata_file"]],
        gene_metadata_file = snakemake@input[["gene_metadata_file"]],
        data_type = data_type,
        output_file = snakemake@output[["output_file"]],
        output_file_2 = snakemake@output[["output_file_2"]],
        num_threads = num_threads
    )
} else {
    stop(paste("Error: Function", function_to_run, "not recognized"))
}
