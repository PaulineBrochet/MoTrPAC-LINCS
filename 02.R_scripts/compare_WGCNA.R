# Load necessary libraries
library(pbmcapply)
library(dplyr)
library(readr)

# Function to load WGCNA results
load_wgcna_results <- function(eigen_file, connectivity_file, significant_file) {
  eigen_values <- read_tsv(eigen_file)
  connectivity <- read_tsv(connectivity_file)
  significant_modules <- read_tsv(significant_file)
  
  return(list(eigen = eigen_values, conn = connectivity, sig = significant_modules))
}

# Function to filter significant modules
filter_significant_modules <- function(significant_modules, pval_threshold = 0.05) {
  significant_modules %>%
    filter(wilcoxon_p_value < pval_threshold)
}

# Function to compute hypergeometric/Fisher test for gene overlap
compute_gene_overlap <- function(genes1, genes2, background_size) {
  overlap_size <- length(intersect(genes1, genes2))
  if (overlap_size == 0){
    return(list(pval = NA, intersection = NA))
  } else{
      print(length(genes1))
  print(length(genes2))
  print(length(background_size))
    print(matrix(c(overlap_size, length(genes1) - overlap_size,
                                     length(genes2) - overlap_size, 
                                     background_size - length(genes1) - length(genes2) + overlap_size), 
                                 nrow = 2))
    test_res <- fisher.test(matrix(c(overlap_size, length(genes1) - overlap_size,
                                     length(genes2) - overlap_size, 
                                     background_size - length(genes1) - length(genes2) + overlap_size), 
                                 nrow = 2), alternative = "greater")
    
    return(list(pval = test_res$p.value, intersection = intersect(genes1, genes2)))
  }
}

# Function to compute Spearman correlation of gene connectivity
compute_spearman_corr <- function(conn1, conn2) {
  common_genes <- intersect(conn1$GeneID, conn2$GeneID)
  if (length(common_genes) < 2) return(list(cor = NA, pval = NA))
  
  conn1_filtered <- conn1 %>% filter(GeneID %in% common_genes) %>% arrange(GeneID)
  conn2_filtered <- conn2 %>% filter(GeneID %in% common_genes) %>% arrange(GeneID)
  
  cor_test <- cor.test(conn1_filtered$kIN, conn2_filtered$kIN, method = "spearman")
  
  return(list(cor = cor_test$estimate, pval = cor_test$p.value))
}

# Define parallelized function
compare_modules_parallel <- function(lincs_mod, bulk_mod, lincs_data, bulk_data, background_size) {
  lincs_sub <- lincs_data$sig %>% filter(Combinations == lincs_mod)
  lincs_genes <- unlist(strsplit(lincs_sub$Gene_List, ","))

  bulk_sub <- bulk_data$sig %>% filter(Combinations == bulk_mod)
  bulk_genes <- unlist(strsplit(bulk_sub$Gene_List, ","))

  # Define the total number of genes used for this analysis in LINCS
  total_genes_lincs <- lincs_data$sig
  drug <- strsplit(lincs_mod, '_')[[1]][2]
  total_genes_lincs <- total_genes_lincs[total_genes_lincs$Group == drug,]
  total_genes_lincs <- unique(unlist(strsplit(total_genes_lincs$Gene_List, ",")))

  # Same for bulk
  total_genes_bulk <- bulk_data$sig
  group <- paste(strsplit(bulk_mod, '_')[[1]][2:3], collapse = '_')
  total_genes_bulk <- total_genes_bulk[total_genes_bulk$Group == group,]
  total_genes_bulk <- unique(unlist(strsplit(total_genes_bulk$Gene_List, ",")))

  background_size <- intersect(total_genes_lincs, total_genes_bulk)
  lincs_genes <- lincs_genes[lincs_genes %in% background_size]
  bulk_genes <- bulk_genes[bulk_genes %in% background_size]
  background_size <- length(background_size)

  # Compute overlap
  overlap_result <- compute_gene_overlap(lincs_genes, bulk_genes, background_size)
  
  connect_lincs <- strsplit(lincs_mod, '_')[[1]]
  connect_bulk <- strsplit(bulk_mod, '_')[[1]]

  # Compute connectivity correlation
  lincs_conn <- lincs_data$conn %>% filter(Module == connect_lincs[1] & Group == connect_lincs[2])
  bulk_conn <- bulk_data$conn %>% filter(Module == connect_bulk[1] & Group == paste(connect_bulk[2:3], collapse = '_'))
  cor_result <- compute_spearman_corr(lincs_conn, bulk_conn)

  # Return result as dataframe row
  return(data.frame(
    module_lincs = lincs_mod,
    group_cov_lincs = paste(lincs_sub$Group, lincs_sub$Covariables, sep = "_"),
    module_bulk = bulk_mod,
    group_cov_bulk = paste(bulk_sub$Group, bulk_sub$Covariables, sep = "_"),
    nb_genes_lincs = length(lincs_genes),
    nb_genes_bulk = length(bulk_genes),
    nb_genes_intersection = length(overlap_result$intersection),
    pval_intersection = overlap_result$pval,
    cor_connectivity = cor_result$cor,
    pval_corr_connectivity = cor_result$pval,
    genes_in_common = paste(overlap_result$intersection, collapse = ","),
    stringsAsFactors = FALSE
  ))
}


# Load data
lincs_files <- list(
  eigen = snakemake@input[["lincs_data_eigengen"]],
  connectivity = snakemake@input[["lincs_data_connectivity"]],
  significant = snakemake@input[["lincs_data_wilcoxon"]]
)

bulk_files <- list(
  eigen = snakemake@input[["bulk_data_eigengen"]],
  connectivity = snakemake@input[["bulk_data_connectivity"]],
  significant = snakemake@input[["bulk_data_wilcoxon"]]
)

lincs_data <- load_wgcna_results(lincs_files$eigen, lincs_files$connectivity, lincs_files$significant)
bulk_data <- load_wgcna_results(bulk_files$eigen, bulk_files$connectivity, bulk_files$significant)

# Filter significant modules
lincs_data$sig <- filter_significant_modules(lincs_data$sig)
bulk_data$sig <- filter_significant_modules(bulk_data$sig)

if(nrow(lincs_data$sig) == 0 | nrow(bulk_data$sig) == 0){
    comparison_results <- data.frame(
    module_lincs = character(),
    group_cov_lincs = character(),
    module_bulk = character(),
    group_cov_bulk = character(),
    nb_genes_lincs = integer(),
    nb_genes_bulk = integer(),
    nb_genes_intersection = integer(),
    pval_intersection = numeric(),
    cor_connectivity = numeric(),
    pval_corr_connectivity = numeric(),
    genes_in_common = character(),
    stringsAsFactors = FALSE
  )
 fwrite(comparison_results, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
} else{
  lincs_data$sig$Combinations <- paste(lincs_data$sig$module, lincs_data$sig$Group, lincs_data$sig$Covariables, sep = '_')
  bulk_data$sig$Combinations <- paste(bulk_data$sig$module, bulk_data$sig$Group, bulk_data$sig$Covariables, sep = '_')


  # Generate all combinations of LINCS and Bulk modules
  lincs_modules <- unique(lincs_data$sig$Combinations)
  bulk_modules <- unique(bulk_data$sig$Combinations)
  module_combinations <- expand.grid(lincs_modules, bulk_modules, stringsAsFactors = FALSE)

  n_cores = as.integer(snakemake@threads[[1]])

  # Run in parallel using pbmclapply
  results_list <- pbmclapply(
    1:nrow(module_combinations),
    function(i) compare_modules_parallel(
      module_combinations[i, 1], 
      module_combinations[i, 2], 
      lincs_data, 
      bulk_data, 
      20000  # Default background size
    ),
    mc.cores = n_cores  # Use available cores minus 1
  )

  # Combine results into a dataframe
  comparison_results <- bind_rows(results_list)
  fwrite(comparison_results, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
}


