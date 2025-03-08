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

    # Initialize Z-score matrix
    z_scores_matrix <- data.table(Gene_ID = rownames(data))

    # Compute case means & z-scores for each group
    case_metadata <- metadata %>%
        filter(Group != "control") %>%
        group_by(Group, Covariables, Sex) %>%
        summarise(case_samples = list(Sample), .groups = "drop")
    
    # **Compute z-scores in a memory-efficient way**
    z_scores_list <- list()  # Store z-scores efficiently

    for (i in 1:nrow(case_metadata)) {
        case <- case_metadata[i, ]
        case_samples <- unlist(case$case_samples)
        sample_cols <- intersect(colnames(data), case_samples)

        if(length(sample_cols) == 0){
            print('No samples found for covariables!')
        }

        if (length(sample_cols) > 1) {
            case_mean <- rowMeans(data[, colnames(data) %in% sample_cols], na.rm = TRUE)
            z_scores <- (case_mean - control_mean) / control_sd
            colname <- paste(case$Group, case$Sex, case$Covariables, sep = "_")
            z_scores_list[[colname]] <- z_scores
        }
    }

    z_scores_dt <- as.data.table(do.call(cbind, z_scores_list))
    z_scores_matrix <- cbind(z_scores_matrix, z_scores_dt)
    z_scores_matrix <- data.frame(z_scores_matrix, check.names=FALSE)

    # Convert to human gene symbol
    if(data_type == 'LINCS'){
        gene_metadata <- read.table(gene_metadata_file, sep = '\t', header = TRUE)
        colnames(gene_metadata)[colnames(gene_metadata) == 'gene_id'] <- 'Gene_ID'
        gene_metadata$Gene_ID <- as.character(gene_metadata$Gene_ID)
        z_scores_matrix$Gene_ID <- as.character(z_scores_matrix$Gene_ID)
        z_scores_matrix <- left_join(z_scores_matrix, gene_metadata[, c('Gene_ID', 'gene_symbol')])
        z_scores_matrix$Gene_ID <- NULL
        colnames(z_scores_matrix)[colnames(z_scores_matrix) == 'gene_symbol'] <- 'Gene_ID'
        z_scores_matrix <- z_scores_matrix[, c("Gene_ID", setdiff(colnames(z_scores_matrix), "Gene_ID"))]
        z_scores_matrix$Gene_ID <- as.character(z_scores_matrix$Gene_ID)
        z_scores_matrix <- data.frame(z_scores_matrix %>%
            group_by(Gene_ID) %>%
            filter(rowSums(abs(select(., where(is.numeric)))) == max(rowSums(abs(select(., where(is.numeric)))))) %>%
            ungroup())

    }
    else{
        gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
        colnames(gene_metadata)[colnames(gene_metadata) == 'RAT_ENSEMBL_ID'] <- 'Gene_ID'
        z_scores_matrix <- left_join(z_scores_matrix, gene_metadata)
        z_scores_matrix$Gene_ID <- NULL
        z_scores_matrix <- z_scores_matrix[!is.na(z_scores_matrix$HUMAN_ORTHOLOG_SYMBOL),]
        colnames(z_scores_matrix)[colnames(z_scores_matrix) == 'HUMAN_ORTHOLOG_SYMBOL'] <- 'Gene_ID'
        z_scores_matrix <- z_scores_matrix[, c("Gene_ID", setdiff(colnames(z_scores_matrix), "Gene_ID"))]
        z_scores_matrix$Gene_ID <- as.character(z_scores_matrix$Gene_ID)
        z_scores_matrix <- data.frame(z_scores_matrix %>%
            group_by(Gene_ID) %>%
            filter(rowSums(abs(select(., where(is.numeric)))) == max(rowSums(abs(select(., where(is.numeric)))))) %>%
            ungroup())
    }

    # **Write the table correctly**
    fwrite(z_scores_matrix, output_file, sep = '\t', row.names = FALSE, quote = FALSE, na = "NA")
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
