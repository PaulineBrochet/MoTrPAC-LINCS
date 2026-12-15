#' Compare signed responses directly on common gene identifiers.
#' @param query Named gene score vector.
#' @param reference Numeric matrix with named genes in rows and profiles in columns.
#' @return Spearman, cosine, and signed KS comparisons with BH-adjusted p-values.
compare_signatures <- function(query, reference) {
  ids <- intersect(names(query), rownames(reference))
  if (length(ids) < 3L) stop("At least three common genes are required.")
  rows <- lapply(seq_len(ncol(reference)), function(i) {
    x <- query[ids]; y <- reference[ids, i]
    keep <- is.finite(x) & is.finite(y); x <- x[keep]; y <- y[keep]
    if (length(x) < 3L || sd(x) == 0 || sd(y) == 0)
      return(data.frame(Profile = colnames(reference)[i], Spearman = NA_real_,
        Pvalue = NA_real_, Cosine = NA_real_, Signed_KS = NA_real_, KS_pvalue = NA_real_))
    cor <- suppressWarnings(cor.test(x, y, method = "spearman"))
    ks <- suppressWarnings(ks.test(x, y))
    data.frame(Profile = colnames(reference)[i], Spearman = unname(cor$estimate),
      Pvalue = cor$p.value, Cosine = sum(x * y) / sqrt(sum(x^2) * sum(y^2)),
      Signed_KS = sign(median(x) - median(y)) * unname(ks$statistic), KS_pvalue = ks$p.value)
  })
  d <- do.call(rbind, rows)
  d$Padj <- p.adjust(d$Pvalue, "BH")
  d$KS_padj <- p.adjust(d$KS_pvalue, "BH")
  d
}

#' Load the original gene or pathway connectivity implementation.
#' @param method Gene, pathway, or transcription factor module name.
#' @return Isolated module environment; importing does not run any analyses.
connectivity_module <- function(method = c("genes", "gene_benchmarks", "pathways", "pathway_benchmarks", "tf_benchmarks")) {
  method <- match.arg(method)
  load_module(file.path("R/connectivity", paste0(method, ".R")),
              c("data.table", "dplyr", "tidyr", "tibble", "purrr", "matrixStats", "future", "future.apply"))
}

#' Read saved external benchmark evaluations.
#' @param config Project configuration.
#' @return Named list of original benchmark objects, indexed by relative filename.
read_benchmarks <- function(config) {
  root <- file.path(config$results, "06.Control_drugs")
  paths <- list.files(root, pattern = "\\.[Rr][Dd][Ss]$", full.names = TRUE, recursive = TRUE)
  setNames(lapply(paths, readRDS), substring(paths, nchar(root) + 2L))
}

#' Combine the metric tables without changing benchmark settings.
#' @param benchmarks List returned by read_benchmarks().
#' @return Data frame of metric rows, retaining file and parameter identifiers.
benchmark_metrics <- function(benchmarks) {
  rows <- lapply(names(benchmarks), function(name) {
    object <- benchmarks[[name]]
    d <- if (is.data.frame(object)) as.data.frame(object) else object$metrics
    if (is.null(d) || !nrow(d)) return(NULL)
    d$File <- name
    d
  })
  as.data.frame(dplyr::bind_rows(rows))
}

#' Prepare external Perturb-seq response signatures.
#' @param directory Folder containing Tissue_drug.csv differential results.
#' @param ids Human Ensembl gene universe.
#' @return Named tissue lists of signed differential response tables.
prepare_perturbseq <- function(directory, ids) {
  result <- list()
  for (path in list.files(directory, pattern = "\\.csv$", full.names = TRUE)) {
    key <- strsplit(tools::file_path_sans_ext(basename(path)), "_", fixed = TRUE)[[1]]
    if (length(key) < 2L) stop("Expected Tissue_drug.csv: ", path)
    d <- read_table(path, sep = ",")
    d$score_signed_z <- signed_z(d$log2FoldChange, d$p.value)
    d$rank_signed <- rank_signed_pm1(d$score_signed_z)
    d <- d[d$ensembl_id %in% ids, , drop = FALSE]
    result[[key[1]]][[paste(key[-1], collapse = "_")]] <- d
  }
  result
}

#' Run the original external-control connectivity benchmarks.
#' @param config Project configuration.
#' @param dataset External bulk liver or Perturb-seq queries.
#' @param representation Gene, pathway, or transcription factor comparison.
#' @param tissue Required Perturb-seq tissue name: Fat, Liver, or Muscle.
#' @param ... Overrides passed to the original benchmark implementation.
#' @return Original pairwise, per-query, and metric tables.
run_control_benchmarks <- function(config, dataset = c("bulk", "perturbseq"),
                                    representation = c("gene", "pathway", "tf"),
                                    tissue = NULL, ...) {
  dataset <- match.arg(dataset); representation <- match.arg(representation)
  if (!requireNamespace("PRROC", quietly = TRUE)) stop("Install PRROC to recompute benchmark metrics.")
  if (dataset == "bulk") {
    mapping <- read_table(file.path(config$data, "03.Controls_data/GSE144219/Match_LINCS_bulk.txt"))
    query_path <- file.path(config$data, "03.Controls_data/GSE144219/Zscore_list.RDS")
    query_results <- file.path(config$results, "07.Bulk")
  } else {
    if (is.null(tissue) || !tissue %in% c("Fat", "Liver", "Muscle")) stop("Specify Fat, Liver, or Muscle.")
    mapping <- read_table(file.path(config$data, "Perturbation_data_Knowles/Match_LINCS_Knowles.txt"))
    mapping <- mapping[mapping$Tissue == tissue, ]
    query_path <- file.path(config$data, "Perturbation_data_Knowles", paste0(tissue, ".RDS"))
    query_results <- file.path(config$results, "03.Knowles")
  }
  if (representation == "gene") {
    module <- connectivity_module("gene_benchmarks")
    queries <- readRDS(query_path)
    queries <- lapply(queries, function(d) {
      if (!"HUMAN_ENSEMBL_ID" %in% names(d)) {
        if (!"ensembl_id" %in% names(d)) stop("Query lacks human Ensembl identifiers.")
        d$HUMAN_ENSEMBL_ID <- d$ensembl_id
      }
      d
    })
    args <- list(match_tab = mapping, bulk_controls_zscore = queries,
      gene_metadata = read_table(file.path(config$data, "02.LINCS/03.Metadata/geneinfo_beta.txt")),
      all_ids = read_table(file.path(config$results, "Common_genes.txt"))[[1]],
      zscore_dir_lincs = file.path(config$data, "02.LINCS/07.Zscore"),
      p_grid = 2, mass_keep_grid = c(0.1, 0.25, 0.5), n_cores = 1)
    runner <- module$run_tau_pipeline_soft_bulk_list
  } else {
    is_pathway <- representation == "pathway"
    module <- connectivity_module(if (is_pathway) "pathway_benchmarks" else "tf_benchmarks")
    folder <- if (is_pathway) "01.Reactome_enrichment" else "02.TF_enrichment"
    args <- list(lincs_folder = file.path(config$results, "04.LINCS", folder),
                  knowles_folder = file.path(query_results, folder), match_tab = mapping)
    if (is_pathway) {
      args$score_type <- "NES_logp"
      args$mass_keep_grid <- if (dataset == "bulk") c(0.25, 0.5, 0.75) else c(0.05, 0.1, 0.15, 0.25, 0.5)
      runner <- module$run_gsea_match_pipeline_cosine
    } else {
      args$negative_columns <- read_table(file.path(config$results, "06.Control_drugs/Control_columns.txt"))[[1]]
      runner <- module$run_tf_match_pipeline_soft
    }
  }
  do.call(runner, utils::modifyList(args, list(...)))
}

#' Prepare a bulk drug query with the original control-based z-score method.
#' @param ... Arguments to build_bulk_signature(): expression path, metadata,
#'   drug label, human gene universe, and optional rat-to-human mapping.
#' @return Data frame with HUMAN_ENSEMBL_ID and rank_signed.
prepare_bulk_signature <- function(...) {
  module <- load_module("R/bulk_preparation.R", c("data.table", "dplyr", "tibble"))
  module$build_bulk_signature(...)
}
