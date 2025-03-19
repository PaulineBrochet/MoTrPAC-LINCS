# Load required libraries
library(data.table)
library(dplyr)
library(vegan)  # For Mantel test
library(pbmcapply)
library(MotrpacRatTraining6moData)
library(MotrpacRatTraining6mo)

# Function to check if a file is empty or missing
is_file_empty <- function(file_path) {
  if (!file.exists(file_path)) {
    return(TRUE)  # File does not exist
  } else if (file.info(file_path)$size == 0) {
    return(TRUE)  # File exists but is empty
  }
  return(FALSE)  # File exists and has content
}

process_lincs_metadata <- function(metadata_file, cell_line) {
  metadata <- fread(metadata_file, sep = '\t', header = TRUE)
  metadata <- metadata[metadata$pert_type %in% c('ctl_vehicle', 'trt_cp'),]
  metadata <- metadata[metadata$cell_mfc_name == cell_line,]
  metadata <- metadata[metadata$qc_pass == 1,]
  
  filter_drug <- table(metadata$pert_id)
  filter_drug <- names(filter_drug[filter_drug > 1])  # Keep drugs with > 1 sample
  metadata <- metadata[metadata$pert_id %in% filter_drug,]
  metadata$Test <- paste(metadata$pert_id, metadata$pert_dose, metadata$pert_itime, sep = '_')
  
  return(metadata)
}

process_lincs_expression_data <- function(lincs_expr_data, lincs_sample_metadata, lincs_genes_metadata, gsea_gene_enrichment){
    # Filter the samples
    expr_lincs <- data.frame(fread(lincs_expr_data, sep = ',', header = TRUE, check.names=FALSE), check.names=FALSE)
    print(head(expr_lincs[,1:5]))
    gene_metadata <- read.table(lincs_genes_metadata, sep = '\t', header = TRUE)
    print(head(gene_metadata))
    expr_lincs <- expr_lincs[, colnames(expr_lincs) %in% lincs_sample_metadata$sample_id]
    print(head(expr_lincs[,1:5]))
    # Convert the genes
    gene_metadata <- gene_metadata[, 1:2]  # Keep first two columns
    colnames(gene_metadata)[1] <- 'Gene_ID'
    print(head(gene_metadata))
    colnames(expr_lincs)[1] <- 'Gene_ID'
    print(head(expr_lincs[,1:5]))
    # Ensure Gene_ID is character type
    gene_metadata$Gene_ID <- as.character(gene_metadata$Gene_ID)
    print(head(expr_lincs[,1:5]))
    expr_lincs$Gene_ID <- as.character(expr_lincs$Gene_ID)

    # Join data
    expr_lincs <- left_join(expr_lincs, gene_metadata, by = "Gene_ID")
    print(head(expr_lincs[,1:5]))

    # Remove old column and rename new one
    expr_lincs$Gene_ID <- NULL
    colnames(expr_lincs)[colnames(expr_lincs) == 'gene_symbol'] <- 'Gene_ID'
    print(head(expr_lincs[,1:5]))
    print(unique(expr_lincs$Gene_ID))
    expr_lincs <- expr_lincs[!is.na(expr_lincs$Gene_ID),]

   if (any(duplicated(expr_lincs$Gene_ID))) {
        expr_lincs <- setDT(expr_lincs)
        duplicated_genes <- expr_lincs$Gene_ID[duplicated(expr_lincs$Gene_ID) | duplicated(expr_lincs$Gene_ID, fromLast = TRUE)]
        unique_data <- expr_lincs[!(expr_lincs$Gene_ID %in% duplicated_genes), ]
        aggregated_data <- expr_lincs[expr_lincs$Gene_ID %in% duplicated_genes, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID]
        expr_lincs <- rbindlist(list(unique_data, aggregated_data), use.names=TRUE)
        expr_lincs <- data.frame(expr_lincs, check.names=FALSE)
      }
    rownames(expr_lincs) <- expr_lincs$Gene_ID
    expr_lincs$Gene_ID <- NULL

    return(expr_lincs)
}


process_motrpac_datas <- function(tissue){
    # **For MoTrPAC data, load dataset based on `bulk` wildcard**
    tissue_name <- paste0("TRNSCRPT_", tissue, "_NORM_DATA")  

    data <- get(tissue_name)
    data$feature <- data$tissue <- data$assay <- NULL

    # Load metadata
    metadata <- MotrpacRatTraining6moData::PHENO
    metadata <- unique(metadata[metadata$viallabel %in% colnames(data), c('viallabel', 'group', 'sex')])
    colnames(metadata) <- c('Sample', 'Group', 'Sex')
    metadata$Group <- paste(metadata$Group, metadata$Sex, sep = '_')
    metadata <- metadata[, c('Sample', 'Group')]

    # Convert to human orthologous genes
    gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
    setnames(gene_metadata, 'RAT_ENSEMBL_ID', 'Gene_ID')
    colnames(data)[1] <- 'Gene_ID'

    # Join data
    data <- left_join(data, gene_metadata, by = "Gene_ID")

    # **Fix misplaced `data`**
    data$Gene_ID <- NULL
    colnames(data)[colnames(data) == 'HUMAN_ORTHOLOG_SYMBOL'] <- 'Gene_ID'
    data <- data[!is.na(data$Gene_ID),]

    # Remove duplicates
    if (any(duplicated(data$Gene_ID))) {
            data <- setDT(data)
            duplicated_genes <- data$Gene_ID[duplicated(data$Gene_ID) | duplicated(data$Gene_ID, fromLast = TRUE)]
            unique_data <- data[!(data$Gene_ID %in% duplicated_genes), ]
            aggregated_data <- data[data$Gene_ID %in% duplicated_genes, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID]
            data <- rbindlist(list(unique_data, aggregated_data), use.names=TRUE)
            data <- data.frame(data, check.names=FALSE)
        }
        rownames(data) <- data$Gene_ID
        data$Gene_ID <- NULL

    return(list(expr = data, metadata = metadata))
}

# Function to compute Spearman correlation matrix
compute_correlation_matrix <- function(expression_data) {
    cor_matrix <- cor(expression_data, method = "spearman", use = "pairwise.complete.obs")
    return(cor_matrix)
}

# Function to perform Mantel test between correlation matrices
compute_mantel_test <- function(matrix1, matrix2) {
    if (nrow(matrix1) < 2 || ncol(matrix1) < 2 || nrow(matrix2) < 2 || ncol(matrix2) < 2) {
        return(list(mantel_r = NA, mantel_p = NA))
    }
    
    test_result <- mantel(matrix1, matrix2, method = "spearman", permutations = 999)
    return(list(mantel_r = test_result$statistic, mantel_p = test_result$signif))
}

# Function to analyze gene-gene correlation preservation
gene_correlation_analysis <- function(lincs_total_expression, lincs_metadata, motrpac_total_expression, motrpac_metadata, gsea_gene_enrichment, output_file, num_threads) {
    # Perform Mantel test for each condition pair
    results_list <- pbmclapply(1:nrow(gsea_gene_enrichment), function(i) {
        row <- gsea_gene_enrichment[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        genes <- strsplit(row$Common_Genes, ',')[[1]]
        print(head(lincs_total_expression[,1:5]))
        lincs_expr <- lincs_total_expression[genes, colnames(lincs_total_expression) %in% lincs_metadata$sample_id[lincs_metadata$Test == condition1]]
        motrpac_expr <- motrpac_total_expression[genes, colnames(motrpac_total_expression) %in% motrpac_metadata$Sample[motrpac_metadata$Group == condition2]]
        
        print(head(lincs_expr))
        print(head(motrpac_expr))

        lincs_cor <- compute_correlation_matrix(lincs_expr)
        motrpac_cor <- compute_correlation_matrix(motrpac_expr)
        
        matrix1 <- lincs_cor
        matrix2 <- bulk_cor

        mantel_result <- compute_mantel_test(matrix1, matrix2)
        
        return(data.table(
            Condition1 = condition1,
            Condition2 = condition2,
            Mantel_R = mantel_result$mantel_r,
            Mantel_Pval = mantel_result$mantel_p
        ))
    }, mc.cores = num_threads)

    results_list <- Filter(Negate(is.null), results_list)
    if (length(results_list) > 0) {
        results_df <- rbindlist(results_list, fill = TRUE)
    } else {
        results_df <- data.table()
    }

    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}


### Prepare previous tests data
output_file <- snakemake@output[[1]]
gsea_gene_enrichment_file <- snakemake@input[["gsea_gene_enrichment"]]
if (is_file_empty(gsea_gene_enrichment_file)) {
  message("⚠️ Input file is missing or empty. Writing an empty output.")
  fwrite(data.table(), output_file, sep = "\t", quote = FALSE, row.names = FALSE)
  quit(save = "no")  # Exit the script safely
}

gsea_gene_enrichment <- read.table(gsea_gene_enrichment_file, sep = '\t', header = TRUE)
gsea_gene_enrichment$Gene_Overlap_Padj <- p.adjust(gsea_gene_enrichment$Gene_Overlap_Pval, method = 'BH')
gsea_gene_enrichment <- gsea_gene_enrichment[which(gsea_gene_enrichment$Gene_Overlap_Padj <= 0.05),]

### Prepare LINCS data
lincs_expr_data <- snakemake@input[["lincs_expression"]]
lincs_sample_metadata <- snakemake@input[["lincs_metadata"]]
lincs_genes_metadata <- snakemake@input[["lincs_gene_metadata"]]
cell_line <- snakemake@params[["cell_line"]]

### Prepare MoTrPAC data
tissue <- snakemake@params[["tissue"]]

### Parameters
num_threads <- as.integer(snakemake@threads[[1]])

# Load the files
lincs_metadata <- process_lincs_metadata(lincs_sample_metadata, cell_line)
lincs_metadata <- lincs_metadata[lincs_metadata$Test %in% gsea_gene_enrichment$Condition1, ]
lincs_total_expression <- process_lincs_expression_data(lincs_expr_data, lincs_metadata, lincs_genes_metadata, gsea_gene_enrichment)

motrpac_datas <- process_motrpac_datas(tissue)
motrpac_total_expression <- motrpac_datas$expr
motrpac_metadata <- motrpac_datas$metadata

print(dim(lincs_total_expression))

# **Run the function**
gene_correlation_analysis(lincs_total_expression, lincs_metadata, motrpac_total_expression, motrpac_metadata, gsea_gene_enrichment, output_file, num_threads)
