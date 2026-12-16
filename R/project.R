#' Resolve project paths.
#' @param workspace Parent directory containing 00.Data and 02.Results.
#' @return Named paths and analysis settings.
project_config <- function(workspace = Sys.getenv("MOTRPAC_WORKSPACE", "..")) {
  workspace <- normalizePath(workspace, mustWork = TRUE)
  list(
    workspace = workspace,
    scripts = file.path(workspace, "01.Scripts"),
    data = file.path(workspace, "00.Data"),
    results = file.path(workspace, "02.Results"),
    prepared = file.path(workspace, "00.Data", "05.Prepared"),
    report = file.path(workspace, "report.html"),
    analysis = list(
      gene_mapping = file.path(workspace, "02.Results/01.Gene_mapping"),
      tissue_cell_mapping = file.path(workspace, "02.Results/02.Tissue_cell_mapping"),
      conventional = file.path(workspace, "02.Results/03.Conventional_approaches"),
      encoder = file.path(workspace, "02.Results/04.Encoder"),
      benchmark = file.path(workspace, "02.Results/05.Benchmark"),
      case_studies = file.path(workspace, "02.Results/06.Case_studies")
    ),
    archive = file.path(workspace, "99.Archive", "2026-12-15"),
    encoder = list(
      expression = file.path(workspace, "00.Data/02.LINCS/10.Zscore_ML/Merge_landscape.tsv"),
      metadata = file.path(workspace, "00.Data/02.LINCS/01.Raw_data/Column_name_cmap_name_selection.txt"),
      inputs = file.path(workspace, "00.Data/05.Prepared/04.Encoder"),
      models = file.path(workspace, "02.Results/04.Encoder/01.Models"),
      predictions = file.path(workspace, "02.Results/04.Encoder/02.Predictions"),
      diagnostics = file.path(workspace, "02.Results/04.Encoder/03.Diagnostics"),
      response = file.path(workspace, "02.Results/04.Encoder/04.Exercise_response")
    ),
    tissues = c("ADRNL", "BAT", "BLOOD", "COLON", "CORTEX", "HEART",
                "HIPPOC", "HYPOTH", "KIDNEY", "LIVER", "LUNG", "OVARY",
                "SKMGN", "SKMVL", "SMLINT", "SPLEEN", "TESTES", "VENACV", "WATSC")
  )
}

#' Resolve and create an output directory within one analysis.
#' @param config Project configuration.
#' @param section One of the named entries in config$analysis.
#' @param ... Subdirectories within the analysis.
#' @return Directory path.
result_dir <- function(config, section, ...) {
  if (!section %in% names(config$analysis)) stop("Unknown analysis: ", section)
  path <- file.path(config$analysis[[section]], ...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

#' Save report figures in their analysis folder using a portable relative path.
#' @param config Project configuration.
#' @param section Analysis name.
#' @param ... Subdirectories, ending in the figure folder.
#' @return Relative figure path for Quarto's project execution directory.
figure_dir <- function(config, section, ...) {
  path <- result_dir(config, section, ...)
  paste0("../", substring(path, nchar(config$workspace) + 2L), "/")
}

#' Locate conventional results by representation, dataset and result type.
#' @param config Project configuration.
#' @param representation gene, pathway or tf.
#' @param dataset PRECAWG, PASS1AC, PASS1B, LINCS, Knowles or Bulk.
#' @param kind Enrichment, Connectivity, Evaluation or Tables.
#' @param create Create the directory for an explicit rerun.
#' @return Directory path without reading or recomputing data.
conventional_dir <- function(config, representation, dataset, kind = "Enrichment", create = FALSE) {
  levels <- c(gene = "01.Gene_level", pathway = "02.Pathway_level", tf = "03.TF_level")
  if (!representation %in% names(levels)) stop("Unknown representation: ", representation)
  if (!dataset %in% c("PRECAWG", "PASS1AC", "PASS1B", "LINCS", "Knowles", "Bulk"))
    stop("Unknown dataset: ", dataset)
  path <- file.path(config$analysis$conventional, levels[[representation]], dataset, kind)
  if (create) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

#' Read a tabular input without changing identifiers or column names.
#' @param path Input TSV or CSV path.
#' @param sep Field separator.
#' @return Data frame; R write.table row names are detected automatically.
read_table <- function(path, sep = "\t") {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  read.table(path, header = TRUE, sep = sep, check.names = FALSE,
             stringsAsFactors = FALSE, comment.char = "")
}

#' Load an analysis module in an isolated environment.
#' @param file R source path.
#' @param packages Packages whose exported functions the module uses.
#' @return Environment containing the module functions.
load_module <- function(file, packages = character()) {
  env <- new.env(parent = globalenv())
  for (package in packages) {
    if (!requireNamespace(package, quietly = TRUE))
      stop("Required package: ", package, call. = FALSE)
    for (name in getNamespaceExports(package))
      assign(name, getExportedValue(package, name), envir = env)
  }
  sys.source(file, envir = env)
  env
}

#' Load all local shared functions.
#' @return Invisibly returns NULL.
load_project <- function() {
  for (file in c("gene_mapping/preparation.R", "tissue_cell_mapping/associations.R",
                 "conventional/connectivity.R", "benchmark/metrics.R", "encoder/model.R",
                 "encoder/results.R", "case_studies/candidates.R")) sys.source(file.path("R", file), envir = globalenv())
  invisible(NULL)
}

#' Embed existing figures in a rendered notebook.
#' @param paths Image paths.
#' @param captions Optional captions, one per image.
#' @return HTML output with embedded image data.
include_figures <- function(paths, captions = NULL) {
  if (any(!file.exists(paths))) stop("Missing figures: ", paste(paths[!file.exists(paths)], collapse = ", "))
  if (!is.null(captions) && length(captions) != length(paths)) stop("Provide one caption per image.")
  uris <- vapply(paths, knitr::image_uri, character(1))
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
  }
  labels <- if (is.null(captions)) gsub("_", " ", tools::file_path_sans_ext(basename(paths))) else captions
  caption_html <- if (is.null(captions)) rep("", length(paths)) else paste0("<figcaption>", escape(captions), "</figcaption>")
  knitr::asis_output(paste(sprintf('<figure class="report-figure"><img src="%s" alt="%s" />%s</figure>',
    uris, escape(labels), caption_html), collapse = "\n"))
}

#' Include a QMD section in the combined report.
#' @param path Child QMD path.
#' @param rerun Explicit permission to execute its expensive analysis steps.
#' @return Rendered Markdown with the child YAML header removed.
knit_section <- function(path, rerun = FALSE) {
  lines <- readLines(path, warn = FALSE)
  defaults <- rmarkdown::yaml_front_matter(path)$params
  if (length(lines) && identical(lines[1], "---")) {
    end <- which(lines[-1] == "---")[1] + 1L
    if (is.na(end)) stop("Unclosed YAML header: ", path)
    lines <- lines[-seq_len(end)]
  }
  env <- new.env(parent = globalenv())
  env$params <- utils::modifyList(if (is.null(defaults)) list() else defaults,
                                  list(rerun = isTRUE(rerun)))
  knitr::knit_child(text = lines, envir = env, quiet = TRUE)
}
