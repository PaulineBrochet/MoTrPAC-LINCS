# Load required libraries
library(WGCNA)
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(MotrpacRatTraining6moData)
library(MotrpacRatTraining6mo)

num_threads <- snakemake@threads[[1]]

# Enable multi-threading in WGCNA
allowWGCNAThreads(nThreads = num_threads)

# Function to select soft-thresholding power
select_power <- function(data, threshold = 0.85, powers = 1:20) {
    sft <- pickSoftThreshold(data, powerVector = powers, verbose = 0)
    fit_indices <- sft$fitIndices
    valid_powers <- fit_indices$Power[fit_indices[, "SFT.R.sq"] > threshold]

    if (length(valid_powers) > 0) {
        selected_power <- min(valid_powers)  # Take the smallest valid power
    } else {
        selected_power <- fit_indices$Power[which.max(fit_indices[, "SFT.R.sq"])]
        message("⚠️ No power reached the threshold (", threshold, "). Using best available power: ", selected_power)
    }

    # Ensure power is reasonable (avoid too low values)
    if (selected_power < 3) {
        selected_power <- 3
        message("⚠️ Selected power was too low. Using fallback power = 3")
    }

    return(selected_power)
}

# Function to compute WGCNA network
compute_wgcna <- function(data, power, n_cores = num_threads, mergeCutHeight = 0.25) {
    net <- blockwiseModules(
        data,
        power = power,
        TOMType = "signed",
        minModuleSize = 10,
        mergeCutHeight = mergeCutHeight,
        numericLabels = FALSE,  # Use color names instead of numbers
        pamRespectsDendro = TRUE,
        verbose = 3,
        nThreads = n_cores
    )
    return(net)
}

library(dplyr)
library(tidyr)

# Function to compute module-trait associations with Wilcoxon and ANOVA
test_modules <- function(norm_data, metadata, module_colors) {
    MEs <- moduleEigengenes(norm_data, module_colors)$eigengenes
    MEs <- orderMEs(MEs)
    MEs$Sample <- as.character(rownames(MEs))

    # Merge with metadata
    MEs <- left_join(MEs, metadata, by = "Sample")

    # Convert to long format
    mME <- MEs %>%
        pivot_longer(cols = starts_with("ME"), names_to = "module", values_to = "eigengene_value") %>%
        mutate(module = gsub("ME", "", module)) %>%
        filter(module != "grey")

     # **New: Perform Wilcoxon tests by comparing Control vs Each Unique (Group, Sex, Covariables) Combination**
    module_stats <- mME %>%
        group_by(module, Group, Sex, Covariables) %>%
        summarise(
            sample_counts = n(),  # Count samples per group

            wilcoxon_p_value = tryCatch({
                # Ensure enough samples exist in both groups
                control_values <- mME$eigengene_value[mME$Group %in% c('control', 'control_male', 'control_female')]
                test_values <- mME$eigengene_value[mME$Group == Group[1] & mME$Sex == Sex[1] & mME$Covariables == Covariables[1]]

                if (length(control_values) > 1 && length(test_values) > 1) {
                    # print(paste("Running Wilcoxon for:", unique(module), "| Compared to Control"))  # Debugging
                    test <- wilcox.test(control_values, test_values)
                    test$p.value
                } else {
                    NA
                }
            }, error = function(e) NA),

            median_diff = tryCatch({
                if (length(control_values) > 1 && length(test_values) > 1) {
                    abs(median(test_values) - median(control_values))
                } else {
                    NA
                }
            }, error = function(e) NA),
            .groups = "drop"
        )

    # Adjust p-values for multiple comparisons
    module_stats$adj_p_value <- p.adjust(module_stats$wilcoxon_p_value, method = "BH")


    # Compute ANOVA p-value across all conditions for each module
    anova_results <- mME %>%
        group_by(module) %>%
        summarise(
            anova_p_value = tryCatch({
                aov_fit <- aov(eigengene_value ~ Group, data = .)
                summary(aov_fit)[[1]][["Pr(>F)"]][1]  # Extract p-value
            }, error = function(e) NA),
            .groups = "drop"
        )

    # Adjust ANOVA p-values for multiple comparisons
    anova_results$adj_anova_p_value <- p.adjust(anova_results$anova_p_value, method = "BH")

    # Assign genes to modules
    gene_to_module <- data.frame(
        GeneID = colnames(norm_data), 
        module = module_colors[colnames(norm_data)]
    )

    gene_lists <- gene_to_module %>%
        group_by(module) %>%
        summarise(Gene_List = paste(GeneID, collapse = ","), .groups = "drop")

    # Merge module statistics with gene lists and ANOVA results
    final_results <- left_join(module_stats, gene_lists, by = "module") %>%
        left_join(anova_results, by = "module")

    return(final_results)
}




# Function to compute gene connectivity scores (kIN)
compute_connectivity <- function(norm_data, module_colors, power) {
    adj_matrix <- adjacency(norm_data, power = power, type = "signed")
    TOM <- TOMsimilarity(adj_matrix, TOMType = "signed")  # Explicitly set TOMType
    connectivity <- intramodularConnectivity(TOM, module_colors)

    connectivity_df <- data.frame(
        GeneID = colnames(norm_data),
        Module = module_colors[colnames(norm_data)],
        kIN = connectivity$kWithin
    ) %>%
    arrange(Module, desc(kIN))

    return(connectivity_df)
}


# Function to extract eigengene values for each sample
extract_eigengene_values <- function(norm_data, metadata, module_colors) {
    MEs <- moduleEigengenes(norm_data, module_colors)$eigengenes
    MEs <- orderMEs(MEs)

    # Ensure Sample column is character
    MEs$Sample <- as.character(rownames(MEs))

    MEs <- left_join(MEs, metadata, by = "Sample")

    eigengene_long <- MEs %>%
        pivot_longer(cols = starts_with("ME"), names_to = "module", values_to = "eigengene_value") %>%
        mutate(module = gsub("ME", "", module)) %>%
        filter(module != "grey") %>%
        select(Sample, module, Covariables, eigengene_value)

    return(eigengene_long)
}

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



# Read score data
score_data <- data.frame(fread(score_data_file, header = TRUE, sep = "\t", check.names = FALSE), check.names=FALSE)

# Extract top genes based on quantile cutoff
score_data_drug <- data.frame(
    col_names = colnames(score_data),
    drug = sapply(strsplit(colnames(score_data), "_"), `[`, 1),
    check.names=FALSE
)

if(data_type == 'LINCS'){
    metadata <- metadata[metadata$Group %in% c('control', score_data_drug$drug),]
    data <- data[, colnames(data) %in% c('Gene_ID', metadata$Sample)]
}

if(data_type == 'GSE144219'){
    drug_control <- snakemake@params[['drug_control']]
    metadata <- metadata[metadata$Study == data_type,]
    metadata <- metadata[metadata$Group %in% c('control', drug_control),]
}

# expression_data_file <- "/home/rstudio/00.Data/02.LINCS/03.Cell_lines_compounds/HFL1.csv"
# metadata_file <- "/home/rstudio/00.Data/02.LINCS/02.Metadata/LINCS_metadata.txt"
# score_data_file <- "/home/rstudio/02.Results/01.Rank_matrix/04.Pvalue_matrix_no_duplicates/LINCS_HFL1_zscore.txt"

#/home/rstudio/00.Data/02.LINCS/02.Metadata/geneinfo_beta.txt

# **Filter and process each drug separately**
list_results <- list()
for (i in unique(metadata$Group[!metadata$Group %in% c('control', 'control_male', 'control_female')])) {
    print(paste("GSEA running for ", i, sep = ''))
    if(data_type == 'LINCS'){
        samples <- c('Gene_ID', intersect(colnames(data), metadata$Sample[metadata$Group %in% c('control', i)]))

        # Sample controls if over represented
        case <- samples[samples %in% metadata$Sample[metadata$Group == i]]

        metadata$Time <- sapply(strsplit(metadata$Covariables, "_"), tail, 1)

        case_time <- unique(metadata$Time[metadata$Sample %in% case])
        control <- samples[samples %in% metadata$Sample[metadata$Group %in% c('control', 'control_male', 'control_female') & metadata$Time %in% case_time]]

        metadata$Time <- NULL
        if(length(control) > length(case) + 5){
            control <- sample(control, length(case))
        }
    }

    if(data_type == 'MoTrPAC'){
        samples <- c('Gene_ID', intersect(colnames(data), metadata$Sample))
        case <- samples[samples %in% metadata$Sample[metadata$Group == i]]
        sex <- unique(metadata$Sex[metadata$Group == i])
        control <- samples[samples %in% metadata$Sample[metadata$Group == paste('control', sex, sep = '_')]]
        #control <- samples[samples %in% metadata$Sample[metadata$Group == 'control']]

    }

    if(data_type == 'GSE144219'){
        samples <- c('Gene_ID', intersect(colnames(data), metadata$Sample))
        case <- samples[samples %in% metadata$Sample[metadata$Group == i]]
        control <- samples[samples %in% metadata$Sample[metadata$Group == 'control']]
        if(length(control) > length(case) + 5){
            control <- sample(control, length(case))
        }
    }
    samples <- c('Gene_ID', control, case)

    norm_data <- data[, colnames(data) %in% c('Gene_ID', samples)]

    metadata_filter <- metadata[metadata$Sample %in% colnames(norm_data), ]
    # Select top genes based on quantile threshold
    if(data_type == 'LINCS'){
        my_samples <- score_data_drug$col_names[which(score_data_drug$drug == i)]
    }
    else if(data_type == 'MoTrPAC'){
        filt <- paste(metadata$Covariables, metadata$Sex, sep = '_')
        #filt <- paste(metadata$Covariables, metadata$Sex, sep = '_')
        print(head(filt))
        print(head(colnames(score_data)))
        my_samples <- colnames(score_data)[colnames(score_data) %in% filt]
        print(my_samples)
    }
    else{
        my_samples <- colnames(score_data)[!colnames(score_data) %in% 'Gene_ID']
    }
        if(length(my_samples) > 0){
        significant_genes <- score_data[, colnames(score_data) %in% c('Gene_ID', my_samples)]
        gene_list <- c()
        for (y in 2:ncol(significant_genes)) {
            # print(head(significant_genes[,y]))
            # if(nrow(significant_genes[abs(significant_genes[,y]) >= 1.3,] > 1000)){
            #     genes <- significant_genes$Gene_ID[abs(significant_genes[, y]) >= 1.3]
            # }
            # else{
            #     significant_genes <- significant_genes[order(abs(significant_genes[,y]), decreasing = TRUE),]
            #     genes <- significant_genes$Gene_ID[1:1000,]
            # }
            significant_genes <- significant_genes[order(abs(significant_genes[,y]), decreasing = TRUE),]
            gene_list <- unique(c(gene_list, significant_genes$Gene_ID[1:100]))
        }
        print(length(gene_list))
        gene_metadata <- data.frame(fread(gene_metadata_file, sep = '\t', header = TRUE))
        gene_list <- unique(c(gene_list, gene_metadata$gene_symbol[gene_metadata$feature_space == 'landmark']))
        print(length(gene_list))
        norm_data <- norm_data[norm_data$Gene_ID %in% gene_list,]
        norm_data <- norm_data[!is.na(norm_data$Gene_ID),]
      # Handle duplicated genes
      if (any(duplicated(norm_data$Gene_ID))) {
        norm_data <- setDT(norm_data)
        duplicated_genes <- norm_data$Gene_ID[duplicated(norm_data$Gene_ID) | duplicated(norm_data$Gene_ID, fromLast = TRUE)]
        unique_data <- norm_data[!(norm_data$Gene_ID %in% duplicated_genes), ]
        aggregated_data <- norm_data[norm_data$Gene_ID %in% duplicated_genes, lapply(.SD, mean, na.rm = TRUE), by = Gene_ID]
        norm_data <- rbindlist(list(unique_data, aggregated_data), use.names=TRUE)
        norm_data <- data.frame(norm_data, check.names=FALSE)
      }
      rownames(norm_data) <- norm_data$Gene_ID
      norm_data$Gene_ID <- NULL

      power <- select_power(norm_data)
      num_threads <- snakemake@threads[[1]]

      norm_data <- data.frame(t(norm_data), check.names=FALSE)

      wgcna_result <- compute_wgcna(norm_data, power, num_threads)

      module_colors <- wgcna_result$colors
      names(module_colors) <- colnames(norm_data)

      list_results[['module_results']][[i]] <- test_modules(norm_data, metadata, module_colors)

      data_result <- compute_connectivity(norm_data, module_colors, power)
      data_result$Group <- rep(i, nrow(data_result))     
      list_results[['connectivity_results']][[i]] <- data_result

      data_result <- extract_eigengene_values(norm_data, metadata, module_colors)
      data_result$Group <- rep(i, nrow(data_result))          
      list_results[['eigengene_results']][[i]] <- data_result
  }
}

# Save results
# Save results with column headers
fwrite(rbindlist(list_results[['module_results']]), snakemake@output[["module_wilcoxon_results"]], 
       sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

fwrite(rbindlist(list_results[['connectivity_results']]), snakemake@output[["module_connectivity"]], 
       sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

fwrite(rbindlist(list_results[['eigengene_results']]), snakemake@output[["eigengene_values"]], 
       sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

