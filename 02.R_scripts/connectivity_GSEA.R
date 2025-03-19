# Load required libraries
library(data.table)
library(vegan)   # For Mantel Test
library(WGCNA)   # For connectivity
library(dplyr)
library(pbmcapply)

# Function to compute correlation matrix per condition
compute_correlation_matrix <- function(expression_data, common_genes) {
    filtered_data <- expression_data %>%
        filter(Gene %in% common_genes) %>%
        column_to_rownames("Gene")
    
    if (ncol(filtered_data) < 3) {
        return(NULL)  # Not enough samples for correlation
    }
    
    return(cor(t(filtered_data), method = "spearman", use = "pairwise.complete.obs"))
}

# Function to compute Mantel test for correlation structure similarity
compute_mantel_test <- function(matrix1, matrix2, permutations = 999) {
    if (is.null(matrix1) || is.null(matrix2)) {
        return(NA)
    }
    mantel_result <- mantel(matrix1, matrix2, method = "spearman", permutations = permutations)
    return(mantel_result$signif)
}

# Function to compute Spearman correlation for connectivity ranking
compute_spearman_connectivity <- function(conn1, conn2) {
    common_genes <- intersect(names(conn1), names(conn2))
    if (length(common_genes) < 3) {
        return(NA)  # Not enough genes for ranking correlation
    }
    
    conn1 <- conn1[common_genes]
    conn2 <- conn2[common_genes]
    
    return(cor.test(conn1, conn2, method = "spearman")$p.value)
}

# Function to compute KS test on degree distribution
compute_ks_test <- function(degree1, degree2) {
    return(ks.test(degree1, degree2)$p.value)
}

# Function to run structure preservation analysis
structure_preservation_analysis <- function(gene_overlap_file, expression_file1, expression_file2, connectivity_file1, connectivity_file2, output_file, num_threads) {
    # Load data
    gene_overlap_data <- fread(gene_overlap_file, header = TRUE)
    expr1 <- fread(expression_file1, header = TRUE)
    expr2 <- fread(expression_file2, header = TRUE)
    conn1 <- fread(connectivity_file1, header = TRUE)
    conn2 <- fread(connectivity_file2, header = TRUE)
    
    # Parallelized computation per condition pair
    results_list <- pbmclapply(1:nrow(gene_overlap_data), function(i) {
        row <- gene_overlap_data[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        common_genes <- unlist(strsplit(row$Common_Genes, ","))
        
        # Compute correlation matrices
        cor_matrix1 <- compute_correlation_matrix(expr1 %>% filter(Condition == condition1), common_genes)
        cor_matrix2 <- compute_correlation_matrix(expr2 %>% filter(Condition == condition2), common_genes)
        
        # Compute Mantel Test
        mantel_pval <- compute_mantel_test(cor_matrix1, cor_matrix2)
        
        # Compute Spearman connectivity correlation
        conn1_values <- conn1 %>% filter(Condition == condition1 & Gene %in% common_genes) %>% pull(Connectivity)
        conn2_values <- conn2 %>% filter(Condition == condition2 & Gene %in% common_genes) %>% pull(Connectivity)
        spearman_pval <- compute_spearman_connectivity(conn1_values, conn2_values)
        
        # Compute KS test for degree distribution
        ks_pval <- compute_ks_test(conn1_values, conn2_values)
        
        return(data.table(
            Condition1 = condition1,
            Condition2 = condition2,
            Mantel_Pval = mantel_pval,
            Spearman_Connectivity_Pval = spearman_pval,
            KS_Test_Pval = ks_pval
        ))
    }, mc.cores = num_threads)
    
    # Ensure results_list contains only valid data tables
    results_list <- Filter(Negate(is.null), results_list)

    # Bind results
    if (length(results_list) > 0) {
        results_df <- rbindlist(results_list, fill = TRUE)
    } else {
        results_df <- data.table()
    }

    fwrite(results_df, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
}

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
