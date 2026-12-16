#' Load the cardiac and individual-compound plotting functions.
#' @return Isolated plotting module with the shared response-condition helpers.
case_study_module <- function() {
  env <- response_context_module()
  sys.source("R/case_studies/plots.R", envir = env)
  env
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
