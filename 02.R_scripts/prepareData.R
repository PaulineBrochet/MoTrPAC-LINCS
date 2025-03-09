# Load required libraries
library(data.table)
library(dplyr)
library(tidyr)
library(tools)
library(purrr)
library(MotrpacRatTraining6moData)
library(MotrpacRatTraining6mo)

compute_zscore <- function(expression_data_file, metadata_file, gene_metadata_file, data_type, output_file) {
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
            rownames(data) <- data[[1]]
            data[[1]] <- NULL
        } else {
            rownames(data) <- data[[1]]
            data[[1]] <- NULL
        }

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
    }

    # **For MoTrPAC data, load dataset based on `bulk` wildcard**
    else {
        # Extract tissue name from Snakemake wildcards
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
    control_data <- data[, colnames(data) %in% control_samples]

    if (ncol(control_data) == 0) {
        stop("Error: No matching control samples found in expression data!")
    }
    control_mean <- rowMeans(control_data, na.rm = TRUE)
    control_sd <- apply(control_data, 1, sd, na.rm = TRUE)

    # Initialize adjusted score matrix
    adj_scores_matrix <- data.table(Gene_ID = rownames(data))

    # Compute case means & adjusted scores for each group
    case_metadata <- metadata %>%
        filter(Group != "control") %>%
        group_by(Group, Covariables, Sex) %>%
        summarise(case_samples = list(Sample), .groups = "drop")
    
    # **Compute z-scores and incorporate p-values efficiently**
    adj_scores_list <- list()  # Store transformed scores efficiently

    # Extract case sample lists
    case_sample_lists <- lapply(case_metadata$case_samples, function(samples) intersect(colnames(data), samples))

    # Compute case means (vectorized with sapply)
    case_means <- as.data.frame(sapply(case_sample_lists, function(sample_cols) {
    if (length(sample_cols) > 1) {
        rowMeans(data[, sample_cols, drop = FALSE], na.rm = TRUE)  # FIX: Use drop = FALSE instead of with = FALSE
    } else {
        rep(NA, nrow(data))  # Return NA if no valid samples
    }
    }), check.names = FALSE)  # Ensure column names are not altered

    # Compute Z-scores (vectorized)
    z_scores <- as.data.frame(sweep(case_means, 1, control_mean, "-") / control_sd, check.names = FALSE)

    # Compute Wilcoxon p-values (vectorized with mapply)
    p_values <- as.data.frame(mapply(function(sample_cols) {
    if (length(sample_cols) > 1) {
        mapply(function(case_vals, control_vals) {
        if (all(is.na(case_vals)) | all(is.na(control_vals))) {
            return(NA)
        } else {
            return(wilcox.test(case_vals, control_vals, exact = FALSE)$p.value)
        }
        }, as.data.frame(data[, sample_cols, drop = FALSE], check.names = FALSE), 
        as.data.frame(control_data, check.names = FALSE))  # FIX: Use drop = FALSE
    } else {
        rep(NA, nrow(data))  # Return NA if no valid samples
    }
    }, case_sample_lists), check.names = FALSE)  # Ensure column names are not altered

    # Transform scores: **Z × -log10(P)**
    transformed_scores <- as.data.frame(z_scores * -log10(p_values), check.names = FALSE)
    transformed_scores[is.na(transformed_scores)] <- 0  # Replace NA with 0

    # Store results
    colnames(transformed_scores) <- paste(case_metadata$Group, case_metadata$Sex, case_metadata$Covariables, sep = "_")
    adj_scores_matrix <- data.frame(Gene_ID = rownames(data), transformed_scores, check.names = FALSE)



    adj_scores_dt <- as.data.table(do.call(cbind, adj_scores_list))
    adj_scores_matrix <- cbind(adj_scores_matrix, adj_scores_dt)
    adj_scores_matrix <- data.frame(adj_scores_matrix, check.names=FALSE)

    # Convert to human gene symbol
    if(data_type == 'LINCS'){
        gene_metadata <- read.table(gene_metadata_file, sep = '\t', header = TRUE)
        colnames(gene_metadata)[colnames(gene_metadata) == 'gene_id'] <- 'Gene_ID'
        gene_metadata$Gene_ID <- as.character(gene_metadata$Gene_ID)
        adj_scores_matrix$Gene_ID <- as.character(adj_scores_matrix$Gene_ID)
        adj_scores_matrix <- left_join(adj_scores_matrix, gene_metadata[, c('Gene_ID', 'gene_symbol')])
        adj_scores_matrix$Gene_ID <- NULL
        colnames(adj_scores_matrix)[colnames(adj_scores_matrix) == 'gene_symbol'] <- 'Gene_ID'
        adj_scores_matrix <- adj_scores_matrix[, c("Gene_ID", setdiff(colnames(adj_scores_matrix), "Gene_ID"))]
        adj_scores_matrix$Gene_ID <- as.character(adj_scores_matrix$Gene_ID)

    }
    else{
        gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
        colnames(gene_metadata)[colnames(gene_metadata) == 'RAT_ENSEMBL_ID'] <- 'Gene_ID'
        adj_scores_matrix <- left_join(adj_scores_matrix, gene_metadata)
        adj_scores_matrix$Gene_ID <- NULL
        adj_scores_matrix <- adj_scores_matrix[!is.na(adj_scores_matrix$HUMAN_ORTHOLOG_SYMBOL),]
        colnames(adj_scores_matrix)[colnames(adj_scores_matrix) == 'HUMAN_ORTHOLOG_SYMBOL'] <- 'Gene_ID'
        adj_scores_matrix <- adj_scores_matrix[, c("Gene_ID", setdiff(colnames(adj_scores_matrix), "Gene_ID"))]
        adj_scores_matrix$Gene_ID <- as.character(adj_scores_matrix$Gene_ID)
    }

    # **Write the table correctly**
    fwrite(adj_scores_matrix, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
}

# Determine function to run
function_to_run <- snakemake@params[["function_name"]]
data_type <- snakemake@params[["dataset_type"]]

print(paste("Snakemake data_type received:", data_type))

if (function_to_run == "compute_zscore") {
    compute_zscore(
        expression_data_file = snakemake@input[["expression_data_file"]],
        metadata_file = snakemake@input[["metadata_file"]],
        gene_metadata_file = snakemake@input[["gene_metadata_file"]],
        data_type = data_type,
        output_file = snakemake@output[[1]]
    )
} else {
    stop(paste("Error: Function", function_to_run, "not recognized"))
}
