#' Resolve project paths.
#' @param workspace Parent directory containing 00.Data and 02.Results.
#' @return Named paths and analysis settings.
project_config <- function(workspace = Sys.getenv("MOTRPAC_WORKSPACE", "..")) {
  workspace <- normalizePath(workspace, mustWork = TRUE)
  list(
    data = file.path(workspace, "00.Data"),
    results = file.path(workspace, "02.Results"),
    prepared = file.path(workspace, "00.Data", "05.Prepared"),
    output = file.path(workspace, "02.Results", "10.Report"),
    presentations = Sys.getenv("MOTRPAC_PRESENTATIONS", file.path(workspace, "..", "..", "Presentations")),
    archive = file.path(workspace, "99.Archive", "2026-12-15"),
    tissues = c("ADRNL", "BAT", "BLOOD", "COLON", "CORTEX", "HEART",
                "HIPPOC", "HYPOTH", "KIDNEY", "LIVER", "LUNG", "OVARY",
                "SKMGN", "SKMVL", "SMLINT", "SPLEEN", "TESTES", "VENACV", "WATSC")
  )
}

#' Create an analysis output directory.
#' @param config Project configuration.
#' @param section Analysis section name.
#' @return Directory path.
result_dir <- function(config, section) {
  path <- file.path(config$output, section)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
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
  for (file in c("preparation.R", "tissue_cell_mapping.R", "benchmarks.R",
                 "poster_results.R")) sys.source(file.path("R", file), envir = globalenv())
  invisible(NULL)
}

#' Embed existing figures in a rendered notebook.
#' @param paths Image paths.
#' @return HTML output with embedded image data.
include_figures <- function(paths) {
  if (any(!file.exists(paths))) stop("Missing figures: ", paste(paths[!file.exists(paths)], collapse = ", "))
  uris <- vapply(paths, knitr::image_uri, character(1))
  knitr::asis_output(paste(sprintf('<img src="%s" style="max-width:100%%;height:auto;" />', uris), collapse = "\n"))
}
