# Load required libraries
library(data.table)
library(dplyr)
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
    gene_metadata <- read.table(lincs_genes_metadata, sep = '\t', header = TRUE)
    expr_lincs <- expr_lincs[, colnames(expr_lincs) %in% c('rid', lincs_sample_metadata$sample_id)]
    if(tissue == 'LUNG' & cell_line == 'H1563'){
    print(head(expr_lincs))
    }   
    # Convert the genes
    gene_metadata <- gene_metadata[, 1:2]  # Keep first two columns
    colnames(gene_metadata)[1] <- 'Gene_ID'
    colnames(expr_lincs)[1] <- 'Gene_ID'
    # Ensure Gene_ID is character type
    gene_metadata$Gene_ID <- as.character(gene_metadata$Gene_ID)
    expr_lincs$Gene_ID <- as.character(expr_lincs$Gene_ID)

    # Join data
    expr_lincs <- left_join(expr_lincs, gene_metadata, by = "Gene_ID")

    # Remove old column and rename new one
    expr_lincs$Gene_ID <- NULL
    colnames(expr_lincs)[colnames(expr_lincs) == 'gene_symbol'] <- 'Gene_ID'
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

# Function to compute Spearman correlation
compute_spearman_correlation <- function(expr1, expr2) {
    common_genes <- intersect(rownames(expr1), rownames(expr2))
    
    if (length(common_genes) < 3) {
        return(list(cor = NA, pval = NA))  # Not enough genes for correlation
    }
    
    expr1_filtered <- expr1[common_genes, , drop = FALSE]
    expr2_filtered <- expr2[common_genes, , drop = FALSE]
    
    mean_expr1 <- rowMeans(expr1_filtered, na.rm = TRUE)
    mean_expr2 <- rowMeans(expr2_filtered, na.rm = TRUE)

    cor_test <- cor.test(mean_expr1, mean_expr2, method = "spearman")
    
    return(list(cor = cor_test$estimate, pval = cor_test$p.value))
}

# Function to perform correlation analysis **per pathway**
gene_expression_correlation <- function(lincs_total_expression, lincs_metadata, motrpac_total_expression, motrpac_metadata, gsea_gene_enrichment, output_file, num_threads) {
    results_list <- pbmclapply(1:nrow(gsea_gene_enrichment), function(i) {
        row <- gsea_gene_enrichment[i, ]
        condition1 <- row$Condition1
        condition2 <- row$Condition2
        pathway <- row$Pathway  # Include pathway
        genes <- strsplit(row$Common_Genes, ',')[[1]]
        
        # Subset expression data
        lincs_filtered <- lincs_total_expression[genes, colnames(lincs_total_expression) %in% lincs_metadata$sample_id[lincs_metadata$Test == condition1]]
        motrpac_filtered <- motrpac_total_expression[genes, colnames(motrpac_total_expression) %in% motrpac_metadata$Sample[motrpac_metadata$Group == condition2]]

        if (nrow(lincs_filtered) == 0 | nrow(motrpac_filtered) == 0) {
            return(data.table(Condition1 = condition1, Condition2 = condition2, Pathway = pathway, Spearman_Cor = NA, Spearman_Pval = NA))
        }

        cor_result <- compute_spearman_correlation(lincs_filtered, motrpac_filtered)
        
        return(data.table(
            Condition1 = condition1,
            Condition2 = condition2,
            Pathway = pathway,  # Add pathway column
            Spearman_Cor = cor_result$cor,
            Spearman_Pval = cor_result$pval
        ))
    }, mc.cores = num_threads)

    results_list <- Filter(Negate(is.null), results_list)

    # Combine results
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
if(tissue == 'LUNG' & cell_line == 'H1563'){
    print(gsea_gene_enrichment$Condition1)
    print(head(lincs_metadata))
}
lincs_total_expression <- process_lincs_expression_data(lincs_expr_data, lincs_metadata, lincs_genes_metadata, gsea_gene_enrichment)
if(tissue == 'LUNG' & cell_line == 'H1563'){
    print(head(lincs_total_expression))
}

motrpac_datas <- process_motrpac_datas(tissue)
motrpac_total_expression <- motrpac_datas$expr
motrpac_metadata <- motrpac_datas$metadata

# **Run the function**
gene_expression_correlation(lincs_total_expression, lincs_metadata, motrpac_total_expression, motrpac_metadata, gsea_gene_enrichment, output_file, num_threads)
