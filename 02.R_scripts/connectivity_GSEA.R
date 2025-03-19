# Load required libraries
library(data.table)
library(dplyr)
library(vegan)  # For Mantel test
library(pbmcapply)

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
gene_correlation_analysis <- function(lincs_data, bulk_data, comparison_table, output_file, num_threads) {
    # Load data
    lincs_exp <- fread(lincs_data, header = TRUE, row.names = 1)
    bulk_exp <- fread(bulk_data, header = TRUE, row.names = 1)
    comparison_pairs <- fread(comparison_table, header = TRUE)

    # Filter common genes
    common_genes <- intersect(rownames(lincs_exp), rownames(bulk_exp))
    if (length(common_genes) < 2) {
        stop("Not enough common genes for correlation analysis.")
    }
    
    lincs_exp <- lincs_exp[common_genes, ]
    bulk_exp <- bulk_exp[common_genes, ]

    # Compute correlation matrices
    lincs_cor <- compute_correlation_matrix(lincs_exp)
    bulk_cor <- compute_correlation_matrix(bulk_exp)

    # Perform Mantel test for each condition pair
    results_list <- pbmclapply(1:nrow(comparison_pairs), function(i) {
        row <- comparison_pairs[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        
        if (!(condition1 %in% colnames(lincs_exp)) | !(condition2 %in% colnames(bulk_exp))) {
            return(NULL)
        }
        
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
gsea_gene_enrichment <- snakemake@input[[]]

### Prepare LINCS data
lincs_expr_data <- snakemake@input[["lincs_expression"]]
lincs_sample_metadata <- snakemake@input[["lincs_metadata"]]
lincs_genes_metadata <- snakemake@input[["lincs_gene_metadata"]]
cell_line <- snamekame$params[["cell_line"]]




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

process_lincs_expression_data <- function(lincs_expr_data, lincs_sample_metadata, lincs_genes_metadata){
    expr_lincs <- data.frame(fread(lincs_expr_data, sep = ',', header = TRUE, check.names=FALSE), check.names=FALSE)
    gene_metadata <- read.table(lincs_genes_metadata, sep = '\t', header = TRUE)
    
}

lincs_metadata <- process_lincs_metadata(lincs_sample_metadata, cell_line)
lincs_total_expression <- process_lincs_expression_data(lincs_expr_data, lincs_metadata, lincs_genes_metadata)


# **Run Snakemake Input Parameters**
lincs_data <- snakemake@input[["lincs_expression"]]
bulk_data <- snakemake@input[["bulk_expression"]]
comparison_table <- snakemake@input[["comparison"]]
output_file <- snakemake@output[[1]]
num_threads <- as.integer(snakemake@threads[[1]])

# **Run the function**
gene_correlation_analysis(lincs_data, bulk_data, comparison_table, output_file, num_threads)

# **Run Snakemake Input Parameters**
gene_overlap_file <- snakemake@input[["gene_overlap"]]
expression_file1 <- snakemake@input[["expr_lincs"]]
expression_file2 <- snakemake@input[["expr_motrpac"]]
connectivity_file1 <- snakemake@input[["conn_lincs"]]
connectivity_file2 <- snakemake@input[["conn_motrpac"]]
output_file <- snakemake@output[[1]]
num_threads <- as.integer(snakemake@threads[[1]])  # Ensure thread count is an integer

# **Run Snakemake Input Parameters**
expression_data_file <- snakemake@input[["expression_data_file"]]
metadata_file <- snakemake@input[["metadata"]]
score_data_file <- snakemake@input[["score_data"]]
data_type <- snakemake@params[["dataset_type"]]
gene_metadata_file <- snakemake@input[["gene_metadata_file"]]


# Read expression data
if(data_type != 'MoTrPAC'){
  ext <- tools::file_ext(expression_data_file)
  sep_char <- ifelse(ext == 'csv', ',', '\t')
  data <- data.frame(fread(expression_data_file, sep = sep_char, header = TRUE, check.names=FALSE), check.names=FALSE)
  if (data_type != 'LINCS') {
      colnames(data) <- gsub("-", ".", colnames(data))
  }
  # rownames(data) <- data[[1]]
  # data[[1]] <- NULL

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
} else{
  # **For MoTrPAC data, load dataset based on `bulk` wildcard**
  tissue_name <- paste0("TRNSCRPT_", snakemake@params[["tissue"]], "_NORM_DATA")  

  data <- get(tissue_name)
  data$feature <- data$tissue <- data$assay <- NULL

  # Load metadata
  metadata <- MotrpacRatTraining6moData::PHENO
  metadata <- unique(metadata[metadata$viallabel %in% colnames(data), c('viallabel', 'group', 'sex')])
  colnames(metadata) <- c('Sample', 'Group', 'Sex')
  metadata$Covariables <- metadata$Group
  metadata$Group <- ifelse(metadata$Group == 'control', 'control', 'case')
  metadata$Group <- paste(metadata$Group, metadata$Sex, sep = '_')
  #metadata$Covariables <- rep('None', nrow(metadata))
  metadata <- metadata[, c('Sample', 'Sex', 'Group', 'Covariables')]
}

### Put human orthologous genes
if(data_type == 'LINCS'){
  gene_metadata <- data.frame(fread(gene_metadata_file, sep = '\t', header = TRUE))
  gene_metadata <- gene_metadata[, 1:2]  # Keep first two columns
  colnames(gene_metadata)[1] <- 'Gene_ID'
  colnames(data)[1] <- 'Gene_ID'
  
  # Ensure Gene_ID is character type
  gene_metadata$Gene_ID <- as.character(gene_metadata$Gene_ID)
  data$Gene_ID <- as.character(data$Gene_ID)

  # Join data
  data <- left_join(data, gene_metadata, by = "Gene_ID")

  # Remove old column and rename new one
  data$Gene_ID <- NULL
  colnames(data)[colnames(data) == 'gene_symbol'] <- 'Gene_ID'

} else {
  gene_metadata <- unique(RAT_TO_HUMAN_GENE[, c('RAT_ENSEMBL_ID', 'HUMAN_ORTHOLOG_SYMBOL')])
  setnames(gene_metadata, 'RAT_ENSEMBL_ID', 'Gene_ID')
  colnames(data)[1] <- 'Gene_ID'

  # Join data
  data <- left_join(data, gene_metadata, by = "Gene_ID")

  # **Fix misplaced `data`**
  data$Gene_ID <- NULL
  colnames(data)[colnames(data) == 'HUMAN_ORTHOLOG_SYMBOL'] <- 'Gene_ID'
}














# **Run the function**
structure_preservation_analysis(gene_overlap_file, expression_file1, expression_file2, connectivity_file1, connectivity_file2, output_file, num_threads)
