#' Read the original tissue-cell association results.
#' @param config Project configuration.
#' @return Male, female, and curated final association tables.
read_tissue_associations <- function(config) {
  cached <- file.path(config$analysis$tissue_cell_mapping, "Tables/associations.rds")
  if (file.exists(cached)) {
    result <- readRDS(cached)
    stopifnot(all(c("male", "female", "final") %in% names(result)))
    return(result)
  }
  root <- file.path(config$data, "02.LINCS", "03.Metadata")
  list(male = read_table(file.path(root, "All_LINCS_MoTrPAC_associations_male.txt")),
       female = read_table(file.path(root, "All_LINCS_MoTrPAC_associations_female.txt")),
       final = read_table(file.path(root, "MoTrPAC_LINCS_associations.txt")))
}

#' Prepare landmark-gene control expression from the rat training data package.
#' @param tissues Tissue abbreviations.
#' @param landmark_ids Human NCBI landmark gene identifiers.
#' @param package Source data package.
#' @return Tissue lists containing male and female control expression matrices.
prepare_rat_controls <- function(tissues, landmark_ids,
                                 package = "MotrpacRatTraining6moData") {
  env <- new.env()
  objects <- c("PHENO", "RAT_TO_HUMAN_GENE", paste0("TRNSCRPT_", tissues, "_NORM_DATA"))
  utils::data(list = objects, package = package, envir = env)
  mapping <- env$RAT_TO_HUMAN_GENE[, c("RAT_ENSEMBL_ID", "HUMAN_ORTHOLOG_NCBI_GENE_ID")]
  pheno <- env$PHENO
  result <- setNames(vector("list", length(tissues)), tissues)
  for (tissue in tissues) {
    d <- get(paste0("TRNSCRPT_", tissue, "_NORM_DATA"), envir = env)
    names(d)[names(d) == "feature_ID"] <- "RAT_ENSEMBL_ID"
    d <- merge(d, mapping, by = "RAT_ENSEMBL_ID")
    d <- d[!is.na(d$HUMAN_ORTHOLOG_NCBI_GENE_ID), , drop = FALSE]
    samples <- intersect(names(d), pheno$viallabel)
    d <- aggregate(d[samples], list(gene = d$HUMAN_ORTHOLOG_NCBI_GENE_ID), mean)
    rownames(d) <- as.character(d$gene)
    d <- d[rownames(d) %in% as.character(landmark_ids), samples, drop = FALSE]
    result[[tissue]] <- lapply(setNames(c("male", "female"), c("male", "female")), function(sex) {
      ids <- pheno$viallabel[pheno$group == "control" & pheno$sex == sex]
      as.matrix(d[, intersect(names(d), ids), drop = FALSE])
    })
  }
  result
}

#' Average QC-passing LINCS vehicle controls by cell model.
#' @param config Project configuration.
#' @param annotations Curated cell annotations with cell_mfc_name.
#' @return Named list of gene expression vectors.
prepare_lincs_controls <- function(config, annotations) {
  meta <- as.data.frame(data.table::fread(file.path(config$data, "02.LINCS/03.Metadata/instinfo_beta.txt")))
  meta <- meta[meta$pert_type == "ctl_vehicle" & meta$qc_pass == 1 &
                 meta$cell_mfc_name %in% annotations$cell_mfc_name, ]
  result <- list()
  for (base in unique(meta$cell_iname)) {
    path <- file.path(config$data, "02.LINCS/09.Cell_lines_level_3_controls", paste0(base, "_control.csv"))
    if (!file.exists(path)) stop("Missing control matrix: ", path)
    d <- as.data.frame(data.table::fread(path, check.names = FALSE))
    rownames(d) <- as.character(d[[1]]); d <- d[-1]
    for (cell in unique(meta$cell_mfc_name[meta$cell_iname == base])) {
      samples <- intersect(names(d), meta$sample_id[meta$cell_mfc_name == cell])
      if (length(samples) > 1L) result[[cell]] <- rowMeans(d[samples])
    }
  }
  result
}

#' Select the original high-expression, low-variance tissue markers.
#' @param rat_controls Tissue/sex expression lists from prepare_rat_controls().
#' @param sex Male or female.
#' @param anova_p Unadjusted ANOVA cutoff used in the original notebook.
#' @param expression_quantile Minimum within-tissue expression quantile.
#' @param variance_quantile Maximum variance quantile among high-expression genes.
#' @return Data frame of selected genes and their tissue statistics.
select_tissue_markers <- function(rat_controls, sex, anova_p = 0.01,
                                  expression_quantile = 0.75, variance_quantile = 0.25) {
  tables <- lapply(names(rat_controls), function(tissue) {
    m <- rat_controls[[tissue]][[sex]]
    if (!ncol(m)) return(NULL)
    data.frame(Gene = rep(rownames(m), ncol(m)), Tissue = tissue,
                Expression = as.vector(m), stringsAsFactors = FALSE)
  })
  long <- na.omit(do.call(rbind, tables))
  tests <- lapply(split(long, long$Gene), function(d) {
    if (length(unique(d$Tissue)) < 2L || min(table(d$Tissue)) < 2L) return(NULL)
    p <- summary(aov(Expression ~ Tissue, data = d))[[1]][["Pr(>F)"]][1]
    if (is.finite(p) && p < anova_p) data.frame(Gene = d$Gene[1], ANOVA_p = p)
  })
  tests <- do.call(rbind, tests)
  if (is.null(tests)) return(data.frame())
  means <- aggregate(Expression ~ Gene + Tissue, long, mean)
  variances <- aggregate(Expression ~ Gene + Tissue, long, var)
  names(means)[3] <- "Mean_Expression"; names(variances)[3] <- "Variance"
  d <- merge(merge(means, variances), tests, by = "Gene")
  do.call(rbind, lapply(split(d, d$Tissue), function(x) {
    x <- x[x$Mean_Expression >= quantile(x$Mean_Expression, expression_quantile), ]
    x[x$Variance <= quantile(x$Variance, variance_quantile), , drop = FALSE]
  }))
}

#' Compare tissue controls and LINCS controls using the original three criteria.
#' @param rat_controls Tissue/sex expression lists.
#' @param lincs_controls Named list of cell expression vectors.
#' @param markers Gene/Tissue marker table.
#' @param annotations Cell annotations including MoTrPAC_tissues and Tissue_resume.
#' @param sex Male or female.
#' @param landmark_ids Human NCBI landmark gene identifiers.
#' @return Pairwise correlations, marker tests, and association scores.
compare_tissues_cells <- function(rat_controls, lincs_controls, markers, annotations,
                                  sex, landmark_ids) {
  rows <- list()
  for (tissue in names(rat_controls)) {
    m <- rat_controls[[tissue]][[sex]]
    if (ncol(m) <= 1L) next
    query <- rowMeans(m, na.rm = TRUE)
    for (cell in names(lincs_controls)) {
      target <- lincs_controls[[cell]]
      ids <- Reduce(intersect, list(names(query), names(target), as.character(landmark_ids)))
      test <- suppressWarnings(cor.test(query[ids], target[ids], method = "spearman"))
      target <- target[names(target) %in% as.character(landmark_ids)]
      member <- names(target) %in% markers$Gene[markers$Tissue == tissue]
      marker_p <- if (any(member) && any(!member)) suppressWarnings(
        wilcox.test(target[member], target[!member], alternative = "greater")$p.value) else NA_real_
      rows[[length(rows) + 1L]] <- data.frame(cell_mfc_name = cell, Tissue = tissue,
        Correlation = unname(test$estimate), Pvalue = test$p.value, Marker_gene = marker_p)
    }
  }
  d <- do.call(rbind, rows)
  d$Padj <- p.adjust(d$Pvalue, "BH")
  d$Marker_gene_padj <- p.adjust(d$Marker_gene, "BH")
  annotation <- unique(annotations[c("cell_mfc_name", "Tissue_resume", "MoTrPAC_tissues")])
  d <- merge(d, annotation, by = "cell_mfc_name", all.x = TRUE)
  d$Tissue_match <- vapply(seq_len(nrow(d)), function(i) {
    match <- d$Tissue[i] %in% strsplit(d$MoTrPAC_tissues[i], ",", fixed = TRUE)[[1]]
    if (match) "Yes" else "No"
  }, character(1))
  score_tissue_associations(d)
}

#' Apply the original association score from correlation, markers, and annotation.
#' @param data Pairwise table containing Tissue, Correlation, Marker_gene_padj, Tissue_match.
#' @return Table with the original score categories 1 through 4.
score_tissue_associations <- function(data) {
  thresholds <- tapply(data$Correlation, data$Tissue, quantile, probs = 0.90, na.rm = TRUE)
  data$Correlation_Threshold <- unname(thresholds[data$Tissue])
  top <- data$Correlation >= data$Correlation_Threshold
  marker <- data$Marker_gene_padj <= 0.05
  annotated <- data$Tissue_match == "Yes"
  data$Correlation_Top10 <- ifelse(top, "Top10%", "Not_Top10%")
  data$Marker_Significance <- ifelse(marker, "Significant", "Not_Significant")
  data$Association_Score <- 1L
  data$Association_Score[which(!annotated & top & marker)] <- 2L
  data$Association_Score[which(annotated & (top | marker))] <- 3L
  data$Association_Score[which(annotated & top & marker)] <- 4L
  data
}

#' Plot association scores for one sex.
#' @param data Pairwise tissue-cell association table.
#' @return ggplot object.
plot_tissue_associations <- function(data) {
  ggplot2::ggplot(data, ggplot2::aes(Tissue, cell_mfc_name, fill = factor(Association_Score))) +
    ggplot2::geom_tile() + ggplot2::theme_minimal() +
    ggplot2::scale_fill_manual(values = c("1" = "#BFBFBF", "2" = "#F5C6C6", "3" = "#D73027", "4" = "#500000"), name = "Score") +
    ggplot2::labs(x = NULL, y = "LINCS cell model") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
}

 #' Apply the original sex-specific tissue-cell curation rules.
#' @param male Male association table.
#' @param female Female association table.
#' @return Curated final association table.
curate_tissue_associations <- function(male, female) {
  cell_tissue_similarity_male <- male
  cell_tissue_similarity_female <- female
  score4 <- c('BAT', 'WATSC', 'SMLINT', 'COLON', 'HIPPOC', 'HYPOTH', 'CORTEX', 'LIVER', 'SKMGN', 'SKMVL', 'SPLEEN', 'BLOOD', 'LUNG', 'HEART')
final_associations_male <- cell_tissue_similarity_male[cell_tissue_similarity_male$Tissue %in% score4 & cell_tissue_similarity_male$Association_Score == 4, c('cell_mfc_name', 'Tissue_resume', 'Tissue')]
final_associations_male$Confidence_male <- rep('High confidence', nrow(final_associations_male))

# Specify for heart
final_associations_male$Confidence_male[final_associations_male$Tissue == 'HEART'] <- 'Moderate confidence'

# Add testis
tmp <- cell_tissue_similarity_male[cell_tissue_similarity_male$Tissue %in% 'TESTES' & cell_tissue_similarity_male$cell_mfc_name %in% c('NPC-6', 'NPC-4', 'NPC-3', 'NPC-8', 'NPC-5', 'NPC-2', 'SAD2_1_NPC_2', 'NPC', '15_2_NPC_2', '22_1_NPC_1', 'SB1_NPC_3', '', 'NPC.CAS9', 'NEU', 'NPC.TAK', 'APP1_1_NPC_1'), c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_male <- 'Low confidence'
final_associations_male <- rbind(final_associations_male, tmp)

# Add venacv
tmp <- cell_tissue_similarity_male[cell_tissue_similarity_male$Tissue %in% 'VENACV' & cell_tissue_similarity_male$cell_mfc_name == 'IMR90', c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_male <- 'Low confidence'
final_associations_male <- rbind(final_associations_male, tmp)

# Add adrnl
tmp <- cell_tissue_similarity_male[cell_tissue_similarity_male$Tissue %in% 'ADRNL' & cell_tissue_similarity_male$cell_mfc_name == 'MICROGLIA-PSEN1', c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_male <- 'Low confidence'
final_associations_male <- rbind(final_associations_male, tmp)

# Add KIDNEY
tmp <- cell_tissue_similarity_male[cell_tissue_similarity_male$Tissue %in% 'KIDNEY' & cell_tissue_similarity_male$cell_mfc_name %in% c('RCC10RGB', 'NKDBA', 'HA1E', 'HEK293T', 'G401'), c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_male <- rep('Moderate confidence', nrow(tmp))
final_associations_male <- rbind(final_associations_male, tmp)

## Female

# Top score
score4 <- c('BAT', 'WATSC', 'SMLINT', 'COLON', 'HIPPOC', 'HYPOTH', 'CORTEX', 'LIVER', 'SKMGN', 'SKMVL', 'SPLEEN', 'BLOOD', 'HEART', 'OVARY')
final_associations_female <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% score4 & cell_tissue_similarity_female$Association_Score == 4, c('cell_mfc_name', 'Tissue_resume', 'Tissue')]
final_associations_female$Confidence_female <- rep('High confidence', nrow(final_associations_female))

final_associations_female$Confidence_female[final_associations_female$Tissue == 'HEART'] <- 'Moderate confidence'

# Add venacv
tmp <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% 'VENACV' & cell_tissue_similarity_female$cell_mfc_name == 'IMR90', c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_female <- 'Low confidence'
final_associations_female <- rbind(final_associations_female, tmp)

# Add adrnl
tmp <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% 'ADRNL' & cell_tissue_similarity_female$cell_mfc_name == 'MICROGLIA-PSEN1', c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_female <- 'Low confidence'
final_associations_female <- rbind(final_associations_female, tmp)

# Add KIDNEY
tmp <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% 'KIDNEY' & cell_tissue_similarity_female$cell_mfc_name %in% c('HEK293T'), c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_female <- rep('Moderate confidence', nrow(tmp))
final_associations_female <- rbind(final_associations_female, tmp)
tmp <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% 'KIDNEY' & cell_tissue_similarity_female$cell_mfc_name %in% c('RCC10RGB', 'NKDBA', 'HA1E', 'G401'), c('cell_mfc_name', 'Tissue_resume', 'Tissue'),]
tmp$Confidence_female <- rep('Low confidence', nrow(tmp))
final_associations_female <- rbind(final_associations_female, tmp)

# Add ovary
tmp <- cell_tissue_similarity_female[cell_tissue_similarity_female$Tissue %in% 'OVARY' & cell_tissue_similarity_female$Association_Score == 3, c('cell_mfc_name', 'Tissue_resume', 'Tissue')]
tmp$Confidence_female <- 'Moderate confidence'
final_associations_female <- rbind(final_associations_female, tmp)

### Merge
suppressWarnings(final_associations <- dplyr::full_join(final_associations_male, final_associations_female))

for(i in 1:nrow(final_associations)){
  # Male
  if(is.na(final_associations$Confidence_male[i]) == TRUE & final_associations$Tissue[i] != 'OVARY' & final_associations$Confidence_female[i] == 'High confidence'){
    cell_line <- final_associations$cell_mfc_name[i]
    tissue <- final_associations$Tissue[i]
    if(cell_tissue_similarity_male$Association_Score[cell_tissue_similarity_male$Tissue == tissue & cell_tissue_similarity_male$cell_mfc_name == cell_line] == 3){
      final_associations$Confidence_male[i] <- 'Moderate confidence'
    }
  }
  # Female
  if(is.na(final_associations$Confidence_female[i]) == TRUE & final_associations$Tissue[i] != 'TESTES' & final_associations$Confidence_male[i] == 'High confidence'){
    cell_line <- final_associations$cell_mfc_name[i]
    tissue <- final_associations$Tissue[i]
    if(cell_tissue_similarity_female$Association_Score[cell_tissue_similarity_female$Tissue == tissue & cell_tissue_similarity_female$cell_mfc_name == cell_line] == 3){
      final_associations$Confidence_female[i] <- 'Moderate confidence'
    }
  }
}
  final_associations
}
