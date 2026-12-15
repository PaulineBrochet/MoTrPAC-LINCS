#' Read the existing encoder output tables.
#' @param config Project configuration.
#' @param directions Prediction directions to read.
#' @return Tables indexed by cohort and direction, retaining original scores.
read_drug_predictions <- function(config, directions = c("mimetic", "antagonistic")) {
  result <- list()
  for (cohort in c("PRECAWG", "PASS1AC", "PASS1B")) for (direction in directions) {
    folder <- if (direction == "mimetic") "Mimetic" else if (direction == "antagonistic") "Antagonistic" else stop("Unknown direction")
    path <- file.path(config$results, "09.ML_analysis", paste0("MoTrPAC_", cohort),
                       folder, "control_scores_long__global.tsv")
    d <- read_table(path)
    stopifnot(all(c("Column_name", "Drug", "Score") %in% names(d)))
    if (anyDuplicated(d[c("Column_name", "Drug")])) stop("Duplicate drug/query scores: ", path)
    result[[paste(cohort, direction, sep = "_")]] <- d
  }
  result
}

#' Load the extracted AHA functions with their original constants.
#' @return Isolated plotting module.
aha_module <- function() {
  load_module("R/poster/aha.R", c("dplyr", "tidyr", "tibble", "purrr", "stringr",
                                 "ggplot2", "pheatmap", "ggalluvial"))
}

#' Prepare the original AHA heart/muscle tables from saved predictions.
#' @param predictions Tables returned by read_drug_predictions().
#' @param module AHA plotting module.
#' @return List of processed prediction tables.
prepare_aha_tables <- function(predictions, module = aha_module()) {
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

#' Plot a candidate's original percentage-rank trajectories.
#' @param predictions Named original mimetic/antagonistic prediction tables.
#' @param drug Candidate drug name.
#' @param acute_hours Acute sampling times retained in the plot.
#' @param weeks Training weeks retained in the plot.
#' @return ggplot object spanning acute and training conditions.
plot_candidate_ranks <- function(predictions, drug = "losartan",
                                 acute_hours = c(0.5, 4, 24), weeks = c(1, 2, 4, 8)) {
  rows <- lapply(c("PRECAWG", "PASS1AC", "PASS1B"), function(cohort) {
    d <- rank_drug_predictions(predictions[[paste0(cohort, "_mimetic")]], human = cohort == "PRECAWG")
    d <- d[tolower(d$Drug) == tolower(drug), ]
    if (cohort == "PRECAWG") {
      post <- grepl("^post_", d$Timepoint)
      hours <- suppressWarnings(as.numeric(sub("_(min|hr)$", "", sub("^post_", "", d$Timepoint))))
      hours[grepl("_min$", d$Timepoint)] <- hours[grepl("_min$", d$Timepoint)] / 60
      # Preserve the notebook's human-muscle time and tissue correspondence.
      hours[d$Tissue == "SKMGN" & d$Timepoint == "post_10_min"] <- 0.5
      d$Tissue[d$Tissue %in% c("SKMGN", "SKMVL", "HEART")] <- "SKMVL"
      d$Sex <- "human"
      d$Timepoint <- ifelse(post & hours %in% acute_hours, paste0(hours, "h"), NA_character_)
    } else if (cohort == "PASS1AC") {
      hours <- suppressWarnings(as.numeric(sub("h$", "", d$Timepoint)))
      d$Timepoint <- ifelse(hours %in% acute_hours, paste0(hours, "h"), NA_character_)
    } else d$Timepoint[!d$Timepoint %in% paste0(weeks, "w")] <- NA_character_
    d <- d[!is.na(d$Timepoint), ]
    d$Dataset <- cohort
    d
  })
  d <- do.call(rbind, rows)
  if (!nrow(d)) stop("Candidate absent from saved predictions: ", drug)
  hits <- unique(d$Tissue[d$Percentile <= 10])
  d <- d[d$Tissue %in% hits, ]
  levels <- c(paste0(acute_hours, "h"), paste0(weeks, "w"))
  d$Timepoint <- factor(d$Timepoint, levels = levels)
  ggplot2::ggplot(d, ggplot2::aes(Timepoint, Percentile, color = Sex,
                                  group = interaction(Tissue, Sex))) +
    ggplot2::geom_hline(yintercept = 10, linetype = 2, color = "grey50") +
    ggplot2::geom_vline(xintercept = length(acute_hours) + 0.5, linetype = 2, color = "grey50") +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(~Tissue) + ggplot2::theme_bw() +
    ggplot2::scale_color_manual(values = c(female = "#E377C2", male = "#1F78B4", human = "#2ca02c")) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(title = drug, x = NULL, y = "Percentile (lower = better)") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
}
