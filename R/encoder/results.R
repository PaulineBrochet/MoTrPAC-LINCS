#' Read the existing encoder output tables.
#' @param config Project configuration.
#' @param directions Prediction directions to read.
#' @return Tables indexed by cohort and direction, retaining original scores.
read_drug_predictions <- function(config, directions = c("mimetic", "antagonistic")) {
  result <- list()
  for (cohort in c("PRECAWG", "PASS1AC", "PASS1B")) for (direction in directions) {
    path <- file.path(encoder_prediction_dir(config, cohort, direction),
                       "control_scores_long__global.tsv")
    d <- read_table(path)
    stopifnot(all(c("Column_name", "Drug", "Score") %in% names(d)))
    if (anyDuplicated(d[c("Column_name", "Drug")])) stop("Duplicate drug/query scores: ", path)
    result[[paste(cohort, direction, sep = "_")]] <- d
  }
  result
}

#' Load shared exercise-condition parsing and ranking functions.
#' @return Isolated module retaining the saved display harmonization.
response_context_module <- function() {
  load_module("R/encoder/response_context.R", c("dplyr", "tidyr", "tibble", "purrr", "stringr",
                                              "ggplot2", "pheatmap", "ggalluvial"))
}

#' Prepare heart/muscle tables from saved predictions.
#' @param predictions Tables returned by read_drug_predictions().
#' @param module Exercise-condition plotting module.
#' @return List of processed prediction tables.
prepare_response_tables <- function(predictions, module = response_context_module()) {
  purrr::imap(predictions, module$process_table)
}

#' Parse exercise conditions and calculate within-condition drug percentiles.
#' @param scores Drug score table with Column_name, Drug, Score.
#' @param human Whether the conditions lack a sex suffix.
#' @return Score table with Tissue, Timepoint, Sex, Percentile.
rank_drug_predictions <- function(scores, human = FALSE) {
  d <- scores
  d$Tissue <- sub("_.*$", "", d$Column_name)
  rest <- sub("^[^_]+_", "", d$Column_name)
  d$Sex <- if (human) "both" else sub("^.*_", "", rest)
  d$Timepoint <- if (human) rest else sub("_(female|male)$", "", rest)
  key <- interaction(d$Tissue, d$Timepoint, d$Sex, drop = TRUE)
  d$Percentile <- ave(d$Score, key, FUN = function(x) {
    if (length(x) < 2L) return(rep(0, length(x)))
    100 * (rank(-x, ties.method = "min") - 1) / (length(x) - 1)
  })
  d
}

#' Identify drugs in the top fraction at every requested training week.
#' @param scores Rat training prediction table.
#' @param weeks Required training weeks.
#' @param fraction Fraction retained within each tissue, sex, and week.
#' @return Persistent drug/tissue/sex combinations.
persistent_training_drugs <- function(scores, weeks = c(1L, 2L, 4L, 8L), fraction = 0.10) {
  d <- rank_drug_predictions(scores)
  d$Week <- suppressWarnings(as.integer(sub("w$", "", d$Timepoint)))
  d <- d[d$Week %in% weeks, ]
  groups <- split(d, interaction(d$Tissue, d$Sex, d$Week, drop = TRUE))
  top <- lapply(groups, function(x) x[order(-x$Score)[seq_len(max(1L, ceiling(fraction * nrow(x))))], ])
  top <- do.call(rbind, top)
  counts <- aggregate(Week ~ Tissue + Sex + Drug, unique(top[c("Tissue", "Sex", "Drug", "Week")]), function(x) length(unique(x)))
  names(counts)[4] <- "n_weeks"
  counts[counts$n_weeks == length(weeks), , drop = FALSE]
}

