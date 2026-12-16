#' Read saved external benchmark evaluations.
#' @param config Project configuration.
#' @return Named list of original benchmark objects, indexed by relative filename.
read_benchmarks <- function(config) {
  root <- config$analysis$conventional
  paths <- list.files(root, pattern = "\\.[Rr][Dd][Ss]$", full.names = TRUE, recursive = TRUE)
  paths <- paths[grepl("/Evaluation/", paths, fixed = TRUE)]
  result <- setNames(lapply(paths, readRDS), substring(paths, nchar(root) + 2L))
  if (!length(result)) stop("No saved benchmark results found; recomputation is not automatic.")
  result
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

