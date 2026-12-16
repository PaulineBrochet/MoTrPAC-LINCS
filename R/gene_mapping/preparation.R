#' Remove Ensembl version suffixes.
#' @param ids Gene identifiers.
#' @return Character vector.
strip_gene_version <- function(ids) sub("\\.[0-9]+$", "", as.character(ids))

#' Convert two-sided p-values to signed normal scores.
#' @param effect Signed effect size or test statistic.
#' @param p Two-sided p-values in [0, 1].
#' @return Numeric vector, preserving missing values.
signed_z <- function(effect, p) {
  if (length(effect) != length(p) || any(p < 0 | p > 1, na.rm = TRUE))
    stop("Effects and valid p-values must have equal lengths.")
  sign(effect) * qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)
}

#' Rank positive and negative responses separately on [-1, 1].
#' @param x Signed gene scores.
#' @return Signed ranks using the original notebook's within-direction scaling.
rank_signed_pm1 <- function(x) {
  out <- rep(NA_real_, length(x))
  out[!is.na(x) & x == 0] <- 0
  for (direction in c(-1, 1)) {
    keep <- which(is.finite(x) & sign(x) == direction)
    if (length(keep)) {
      ranks <- rank(abs(x[keep]), ties.method = "average")
      out[keep] <- direction * ranks / max(ranks)
    }
  }
  out
}

#' Retrieve rat-to-human Ensembl ortholog annotations.
#' @param ids Rat Ensembl gene identifiers.
#' @param version Optional archived Ensembl release.
#' @return BioMart mapping table; save this table to reuse the same annotation.
fetch_rat_orthologs <- function(ids, version = NULL) {
  mart <- biomaRt::useEnsembl(biomart = "ensembl",
                              dataset = "rnorvegicus_gene_ensembl", version = version)
  biomaRt::getBM(
    attributes = c("ensembl_gene_id", "hsapiens_homolog_ensembl_gene",
                   "hsapiens_homolog_associated_gene_name",
                   "hsapiens_homolog_orthology_type", "hsapiens_homolog_perc_id"),
    filters = "ensembl_gene_id", values = unique(strip_gene_version(ids)), mart = mart)
}

#' Select one human ortholog per rat gene.
#' @param mapping BioMart ortholog table returned by fetch_rat_orthologs().
#' @return Rat/human identifiers, symbol, orthology type, and identity percentage.
select_rat_orthologs <- function(mapping) {
  required <- c("ensembl_gene_id", "hsapiens_homolog_ensembl_gene",
                "hsapiens_homolog_associated_gene_name",
                "hsapiens_homolog_orthology_type", "hsapiens_homolog_perc_id")
  stopifnot(all(required %in% names(mapping)))
  mapping <- mapping[!is.na(mapping[[required[2]]]) & nzchar(mapping[[required[2]]]), required]
  priority <- c(ortholog_one2one = 1, apparent_ortholog_one2one = 1,
                ortholog_one2many = 2, ortholog_many2many = 3)
  type <- unname(priority[mapping[[required[4]]]])
  type[is.na(type)] <- 4
  identity <- mapping[[required[5]]]
  identity[is.na(identity)] <- -Inf
  mapping <- mapping[order(mapping[[1]], type, -identity, mapping[[2]]), ]
  mapping <- mapping[!duplicated(mapping[[1]]), , drop = FALSE]
  names(mapping) <- c("feature_id", "HUMAN_ENSEMBL_ID", "HUMAN_SYMBOL",
                      "ORTHOLOGY_TYPE", "ORTHO_PERC_ID")
  rownames(mapping) <- NULL
  mapping
}

#' Add a selected human ortholog to rat differential expression results.
#' @param data Rat differential expression table.
#' @param mapping BioMart ortholog table or selected mapping table.
#' @param id_col Rat gene identifier column.
#' @return Input rows in their original order with human annotation columns.
map_rat_to_human <- function(data, mapping, id_col = "feature_id") {
  stopifnot(id_col %in% names(data))
  if ("ensembl_gene_id" %in% names(mapping)) mapping <- select_rat_orthologs(mapping)
  stopifnot(all(c("feature_id", "HUMAN_ENSEMBL_ID") %in% names(mapping)))
  if (anyDuplicated(mapping$feature_id)) stop("Mapping must have one row per rat gene.")
  data[[id_col]] <- strip_gene_version(data[[id_col]])
  annotation <- mapping[match(data[[id_col]], mapping$feature_id), setdiff(names(mapping), "feature_id"), drop = FALSE]
  data[names(annotation)] <- annotation
  data
}

#' Annotate human Ensembl identifiers with an explicit symbol mapping.
#' @param data Human differential expression table.
#' @param mapping Optional data frame with HUMAN_ENSEMBL_ID and HUMAN_SYMBOL.
#' @param id_col Human Ensembl identifier column.
#' @return Input table with unversioned HUMAN_ENSEMBL_ID and optional symbols.
map_human_genes <- function(data, mapping = NULL, id_col = "feature_id") {
  data$HUMAN_ENSEMBL_ID <- strip_gene_version(data[[id_col]])
  if (!is.null(mapping)) {
    stopifnot(all(c("HUMAN_ENSEMBL_ID", "HUMAN_SYMBOL") %in% names(mapping)))
    if (anyDuplicated(mapping$HUMAN_ENSEMBL_ID)) stop("Human mapping must be unique by gene.")
    data$HUMAN_SYMBOL <- mapping$HUMAN_SYMBOL[match(data$HUMAN_ENSEMBL_ID, mapping$HUMAN_ENSEMBL_ID)]
  }
  data
}

#' Locate saved MoTrPAC signatures, preferring cleaned preparation outputs.
#' @param config Project configuration.
#' @param zscore Read encoder-input scores instead of signed ranking scores.
#' @return Named input paths; no preparation is performed.
motrpac_signature_paths <- function(config, zscore = FALSE) {
  cohorts <- c(PRECAWG = "Human", PASS1AC = "PASS1AC", PASS1B = "PASS1B")
  filename <- if (zscore) "Zscore_DA_files.RDS" else "DA_files.RDS"
  setNames(vapply(names(cohorts), function(cohort) {
    cached <- file.path(config$prepared, "01.Signatures", paste0(cohort, ".rds"))
    if (!zscore && file.exists(cached)) return(cached)
    file.path(config$data, "01.MoTrPAC", cohorts[[cohort]], filename)
  }, character(1)), names(cohorts))
}

#' Read saved MoTrPAC signatures without rebuilding missing inputs.
#' @param config Project configuration.
#' @param zscore Read encoder-input scores instead of signed ranking scores.
#' @return Named list of PRECAWG, PASS1AC, and PASS1B tissue lists.
read_motrpac_signatures <- function(config, zscore = FALSE) {
  lapply(motrpac_signature_paths(config, zscore), function(path) {
    if (!file.exists(path)) stop("Missing prepared signatures: ", path)
    readRDS(path)
  })
}

#' Export the selected crosswalks already used in the saved rat signatures.
#' @param config Project configuration.
#' @return Invisibly returns paths to two cohort-specific crosswalk tables.
export_saved_orthologs <- function(config) {
  signatures <- read_motrpac_signatures(config)
  columns <- c("feature_id", "HUMAN_ENSEMBL_ID", "HUMAN_SYMBOL", "ORTHOLOGY_TYPE", "ORTHO_PERC_ID")
  paths <- vapply(c("PASS1AC", "PASS1B"), function(cohort) {
    mapping <- unique(do.call(rbind, lapply(signatures[[cohort]], function(d) d[columns])))
    if (anyDuplicated(mapping$feature_id)) stop("Conflicting saved ortholog annotations in ", cohort)
    path <- file.path(result_dir(config, "gene_mapping", "Tables"), paste0(cohort, "_orthologs.tsv"))
    write.table(mapping, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }, character(1))
  invisible(paths)
}

#' Define the gene intersection using each cohort's own tissue tables.
#' @param cohorts Named cohort lists containing tissue data frames.
#' @param lincs_genes LINCS human Ensembl identifiers.
#' @return Unique nonempty human identifiers present in every cohort and LINCS.
shared_gene_universe <- function(cohorts, lincs_genes) {
  sets <- lapply(cohorts, function(tissues) unique(unlist(lapply(
    tissues, function(x) x$HUMAN_ENSEMBL_ID), use.names = FALSE)))
  ids <- Reduce(intersect, c(sets, list(as.character(lincs_genes))))
  sort(ids[!is.na(ids) & nzchar(ids)])
}

#' Cast one tissue's responses to a gene-by-condition matrix.
#' @param data Annotated differential expression table.
#' @param group_cols Columns identifying a contrast, usually comparison_group and sex.
#' @param score_col Numeric response column.
#' @param id_col Human gene identifier column.
#' @return Matrix; duplicate gene/condition observations are collapsed by median.
signature_matrix <- function(data, group_cols = "comparison_group",
                             score_col = "rank_signed", id_col = "HUMAN_ENSEMBL_ID") {
  stopifnot(all(c(group_cols, score_col, id_col) %in% names(data)))
  d <- data.frame(gene = data[[id_col]],
                  condition = do.call(paste, c(data[group_cols], sep = "_")),
                  score = data[[score_col]])
  d <- d[!is.na(d$gene) & nzchar(d$gene), ]
  d <- aggregate(score ~ gene + condition, d, median)
  genes <- unique(d$gene); conditions <- unique(d$condition)
  result <- matrix(NA_real_, length(genes), length(conditions), dimnames = list(genes, conditions))
  result[cbind(match(d$gene, genes), match(d$condition, conditions))] <- d$score
  result
}

#' Read selected LINCS profiles and aggregate duplicate human gene mappings.
#' @param path Per-cell-line Zscore TSV.
#' @param gene_metadata LINCS gene table containing gene_id and ensembl_id.
#' @param ids Optional human gene universe.
#' @param columns Optional profile identifiers to read.
#' @return Numeric matrix indexed by human Ensembl genes.
read_lincs_signatures <- function(path, gene_metadata, ids = NULL, columns = NULL) {
  header <- names(data.table::fread(path, nrows = 0L))
  values <- if (is.null(columns)) header[-1] else intersect(columns, header[-1])
  if (!length(values)) stop("No matching LINCS profiles.")
  d <- as.data.frame(data.table::fread(path, select = c(header[1], values), check.names = FALSE))
  d$ensembl_id <- gene_metadata$ensembl_id[match(as.character(d[[1]]), as.character(gene_metadata$gene_id))]
  d <- d[!is.na(d$ensembl_id) & nzchar(d$ensembl_id), c("ensembl_id", values), drop = FALSE]
  if (!is.null(ids)) d <- d[d$ensembl_id %in% ids, , drop = FALSE]
  d <- aggregate(d[values], list(ensembl_id = d$ensembl_id), median, na.rm = TRUE)
  matrix(as.numeric(as.matrix(d[values])), nrow(d), dimnames = list(d$ensembl_id, values))
}

#' Prepare one MoTrPAC cohort from its original differential expression files.
#' @param config Project configuration.
#' @param cohort PRECAWG, PASS1AC, or PASS1B.
#' @param orthologs Explicit rat-to-human mapping, required for rat cohorts.
#' @param human_symbols Optional unique human symbol mapping.
#' @param statistic Signed ranking scores or encoder z-scores.
#' @return Tissue lists with the original notebook's contrasts and identifiers.
prepare_motrpac_cohort <- function(config, cohort = c("PRECAWG", "PASS1AC", "PASS1B"),
                                   orthologs = NULL, human_symbols = NULL,
                                   statistic = c("rank", "zscore")) {
  cohort <- match.arg(cohort); statistic <- match.arg(statistic)
  if (cohort != "PRECAWG" && is.null(orthologs)) stop("Supply the versioned ortholog mapping.")
  rat_codes <- c(BLOOD = "t30-blood-rna", HIPPOC = "t52-hippocampus", CORTEX = "t53-cortex",
    HYPOTH = "t54-hypothalamus", SKMGN = "t55-gastrocnemius", SKMVL = "t56-vastus-lateralis",
    HEART = "t58-heart", KIDNEY = "t59-kidney", ADRNL = "t60-adrenal", COLON = "t61-colon",
    SPLEEN = "t62-spleen", TESTES = "t63-testes", OVARY = "t64-ovaries", LUNG = "t66-lung",
    SMLINT = "t67-small-intestine", LIVER = "t68-liver", BAT = "t69-brown-adipose",
    WATSC = "t70-white-adipose", VENACV = "t99-vena-cava")
  codes <- if (cohort == "PRECAWG") c(BLOOD = "t04-blood-rna", SKMGN = "t06-muscle", WATSC = "t11-adipose") else rat_codes
  result <- list()
  for (tissue in names(codes)) {
    path <- switch(cohort,
      PRECAWG = file.path(config$data, "01.MoTrPAC/transcriptomics/da", paste0("human-precovid-sed-adu_", codes[[tissue]], "_transcript-rna-seq_da_dream_v1.0.txt")),
      PASS1AC = file.path(config$data, "01.MoTrPAC/PASS1AC/da", paste0("rat-acute-06_", codes[[tissue]], "_transcript-rna-seq_da_timewise-limma-bc-t2f-exercise_v1.0.txt")),
      PASS1B = file.path(config$data, "01.MoTrPAC/PASS1B/da", paste0("pass1b-06_", codes[[tissue]], "_transcript-rna-seq_timewise-dea_20250805.txt")))
    if (!file.exists(path)) next
    d <- read_table(path)
    if (cohort == "PRECAWG") {
      times <- c("during_20_min", "during_40_min", "post_10_min", "post_30_min", "post_4_hr", "post_24_hr")
      d <- d[d$contrast1_randomGroupCode == "ADUEndur" &
               d$contrast1_timepoint == d$contrast2_timepoint & d$contrast1_timepoint %in% times, ]
      d$comparison_group <- d$contrast1_timepoint
      d <- map_human_genes(d, human_symbols)
    } else {
      if ("feature_ID" %in% names(d)) names(d)[names(d) == "feature_ID"] <- "feature_id"
      d <- map_rat_to_human(d, orthologs)
      if (cohort == "PASS1AC") {
        parsed <- stringr::str_match(d$contrast, "acute_([0-9.]+h(?:_IPE)?)\\-control_([0-9.]+h(?:_IPE)?)\\.([a-z]+)")
        post <- parsed[, 2]; ctrl <- parsed[, 3]
        post_hours <- suppressWarnings(as.numeric(sub("h.*$", "", post)))
        ctrl_hours <- suppressWarnings(as.numeric(sub("h.*$", "", ctrl)))
        ipe <- grepl("_IPE$", post)
        d$comparison_group <- ifelse(ipe, "IPE", sprintf("%.1fh", post_hours))
        d$Same_timepoint_control <- post == ctrl |
          (!ipe & !grepl("_IPE$", ctrl) & is.finite(post_hours) & is.finite(ctrl_hours) & abs(post_hours - ctrl_hours) < 1e-6)
      }
    }
    d$score_signed_z <- signed_z(d$logFC, d$p_value)
    d$rank_signed <- if (statistic == "rank") rank_signed_pm1(d$score_signed_z) else switch(cohort,
      PRECAWG = d$z.std, PASS1AC = signed_z(d$t_stat, d$p_value), PASS1B = d$zscore)
    keep <- intersect(c("feature_id", "HUMAN_ENSEMBL_ID", "HUMAN_SYMBOL", "comparison_group",
                        "sex", "logFC", "p_value", "adj_p_value", "Same_timepoint_control",
                        "score_signed_z", "rank_signed"), names(d))
    result[[tissue]] <- unique(d[keep])
  }
  if (!length(result)) stop("No differential expression files found for ", cohort)
  result
}
